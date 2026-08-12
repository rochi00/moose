//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "ComputeLinearFVLimitedGradientThread.h"

#include "GradientLimiterType.h"
#include "SystemBase.h"
#include "PetscVectorReader.h"
#include "FEProblemBase.h"
#include "FVUtils.h"

#include "libmesh/dense_matrix.h"
#include "libmesh/dense_vector.h"
#include "libmesh/dof_object.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace
{
// Smoothness constant K in Venkatakrishnan's epsilon regularization eps^2 = (K h)^3
// (Venkatakrishnan, "On the accuracy of limiters and convergence to steady state
// solutions", AIAA 93-0880). K = 5 is the customary default.
constexpr Real venkatakrishnan_smoothness_constant = 5.0;

// Michalak & Ollivier-Gooch accuracy-preserving limiter constants (JCP 228 (2009) 8693,
// following the formulation summarized in Tsoutsanis, JCP 362 (2018) 69, Eqs. 22-28).
//
// Threshold above which the limiter function is identically one. yt = 1.5 yields the
// cubic P(y) = y - (4/27) y^3 satisfying P(0)=0, P'(0)=1, P(yt)=1, P'(yt)=0.
constexpr Real mog_plateau_threshold = 1.5;
// Smoothness constant kappa of the smooth-extremum deactivation switch, which disables
// limiting when the squared stencil variation is below (kappa h)^3.
constexpr Real mog_smoothness_constant = 5.0;

// The piecewise limiter function replacing min(1, y): the Hermite cubic below the
// plateau threshold and exactly one above it.
Real
mogLimiterFunction(const Real y)
{
  if (y >= mog_plateau_threshold)
    return 1.0;
  return y - 4.0 / 27.0 * y * y * y;
}
}

ComputeLinearFVLimitedGradientThread::ComputeLinearFVLimitedGradientThread(
    FEProblemBase & fe_problem,
    SystemBase & system,
    const std::vector<std::unique_ptr<NumericVector<Number>>> & raw_gradient,
    std::vector<std::unique_ptr<NumericVector<Number>>> & temporary_limited_gradient,
    const Moose::FV::GradientLimiterType limiter_type,
    const std::unordered_set<unsigned int> & requested_variables)
  : _fe_problem(fe_problem),
    _dim(_fe_problem.mesh().dimension()),
    _system(system),
    _libmesh_system(system.system()),
    _system_number(_libmesh_system.number()),
    _raw_gradient(raw_gradient),
    _limiter_type(limiter_type),
    _requested_variables(requested_variables),
    _temporary_limited_gradient(temporary_limited_gradient),
    // Fetched on the main thread: the getter lazily builds the map, which must not
    // happen concurrently inside the worker threads.
    _node_to_elem_map(fe_problem.mesh().nodeToActiveSemilocalElemMap())
{
}

ComputeLinearFVLimitedGradientThread::ComputeLinearFVLimitedGradientThread(
    ComputeLinearFVLimitedGradientThread & x, Threads::split /*split*/)
  : _fe_problem(x._fe_problem),
    _dim(x._dim),
    _system(x._system),
    _libmesh_system(x._libmesh_system),
    _system_number(x._system_number),
    _raw_gradient(x._raw_gradient),
    _limiter_type(x._limiter_type),
    _requested_variables(x._requested_variables),
    _temporary_limited_gradient(x._temporary_limited_gradient),
    _node_to_elem_map(x._node_to_elem_map)
{
}

void
ComputeLinearFVLimitedGradientThread::operator()(const ElemInfoRange & range)
{
  ParallelUniqueId puid;
  _tid = puid.id;

  const auto & raw_grad_container = _raw_gradient;

  if (_limiter_type != Moose::FV::GradientLimiterType::Venkatakrishnan &&
      _limiter_type != Moose::FV::GradientLimiterType::MichalakOllivierGooch)
    mooseError("ComputeLinearFVLimitedGradientThread currently supports only the Venkatakrishnan "
               "and Michalak-Ollivier-Gooch limiters.");

  unsigned int size = 0;

  for (const auto & variable : _system.getVariables(_tid))
  {
    _current_var = dynamic_cast<MooseLinearVariableFV<Real> *>(variable);
    if (!_current_var)
      continue;

    if (!_current_var->needsGradientVectorStorage())
      continue;

    if (!_requested_variables.count(_current_var->number()))
      continue;

    if (!size)
      size = range.size();

    std::vector<std::vector<Real>> temporary_values(_temporary_limited_gradient.size(),
                                                    std::vector<Real>(size, 0.0));
    std::vector<dof_id_type> dof_indices(size, 0);

    PetscVectorReader solution_reader(*_libmesh_system.current_local_solution);
    std::vector<PetscVectorReader> grad_reader;
    grad_reader.reserve(raw_grad_container.size());
    for (const auto dim_index : index_range(raw_grad_container))
      grad_reader.emplace_back(*raw_grad_container[dim_index]);

    mooseAssert(raw_grad_container.size() >= _dim,
                "Raw gradient container has fewer components than mesh dimension.");
    mooseAssert(_temporary_limited_gradient.size() >= _dim,
                "Limited gradient container has fewer components than mesh dimension.");

    auto elem_iterator = range.begin();
    for (const auto elem_i : make_range(size))
    {
      const auto & elem_info = *elem_iterator;
      elem_iterator++;

      if (!_current_var->hasBlocks(elem_info->subdomain_id()))
        continue;

      const dof_id_type dof = elem_info->dofIndices()[_system_number][_current_var->number()];
      if (dof == libMesh::DofObject::invalid_id)
        continue;

      dof_indices[elem_i] = dof;

      const Elem * const elem = elem_info->elem();
      const Real phi_elem = solution_reader(dof);
      const Real scale = elem->hmin();
      Real max_value = phi_elem;
      Real min_value = phi_elem;
      DenseMatrix<Real> normal_matrix(_dim, _dim);
      DenseVector<Real> right_hand_side(_dim);
      std::vector<std::pair<Point, Real>> neighbor_samples;
      std::vector<Point> internal_face_points;

      auto gather_neighbor = [this,
                              &solution_reader,
                              &elem_info,
                              phi_elem,
                              scale,
                              &max_value,
                              &min_value,
                              &normal_matrix,
                              &right_hand_side,
                              &neighbor_samples,
                              &internal_face_points](const Elem &,
                                                     const Elem * const neighbor,
                                                     const FaceInfo * const face_info,
                                                     const Point & surface_vector,
                                                     const Real,
                                                     const bool)
      {
        if (!neighbor || !_current_var->hasBlocks(neighbor->subdomain_id()))
          return;

        const auto & neighbor_info = _fe_problem.mesh().elemInfo(neighbor->id());
        const dof_id_type neighbor_dof =
            neighbor_info.dofIndices()[_system_number][_current_var->number()];
        if (neighbor_dof == libMesh::DofObject::invalid_id)
          return;

        const Real phi_neighbor = solution_reader(neighbor_dof);
        max_value = std::max(max_value, phi_neighbor);
        min_value = std::min(min_value, phi_neighbor);

        const Point normalized_offset = (neighbor_info.centroid() - elem_info->centroid()) / scale;
        const Real offset_norm_sq = normalized_offset.norm_sq();
        if (offset_norm_sq <= std::numeric_limits<Real>::epsilon())
          return;

        // Face measure prevents the multiple fine children on one split coarse face from
        // receiving more aggregate influence merely because that face has been subdivided.
        const Real weight = surface_vector.norm() / offset_norm_sq;
        const Real value_delta = phi_neighbor - phi_elem;
        for (const auto row : make_range(_dim))
        {
          right_hand_side(row) += weight * normalized_offset(row) * value_delta;
          for (const auto column : make_range(_dim))
            normal_matrix(row, column) +=
                weight * normalized_offset(row) * normalized_offset(column);
        }

        neighbor_samples.emplace_back(normalized_offset, value_delta);
        internal_face_points.push_back(face_info->faceCentroid());
      };

      const auto coordinate_system = _fe_problem.mesh().getCoordSystem(elem_info->subdomain_id());
      Moose::FV::loopOverElemFaceInfo(*elem,
                                      _fe_problem.mesh(),
                                      gather_neighbor,
                                      coordinate_system,
                                      _fe_problem.mesh().getAxisymmetricRadialCoord());

      // Keep the preexisting Green-Gauss result only as a fallback for a rank-deficient stencil.
      VectorValue<Real> raw_grad;
      raw_grad.zero();
      for (const auto dim_index : make_range(_dim))
        raw_grad(dim_index) = grad_reader[dim_index](dof);

      if (neighbor_samples.size() >= _dim)
      {
        DenseVector<Real> scaled_gradient(_dim);
        normal_matrix.svd_solve(right_hand_side, scaled_gradient);
        for (const auto dim_index : make_range(_dim))
          raw_grad(dim_index) = scaled_gradient(dim_index) / scale;
      }

      // If the stencil is constant (or nearly constant), don't attempt to limit.
      if (std::abs(max_value - min_value) < 1e-14)
      {
        for (const auto dim_index : make_range(_dim))
          temporary_values[dim_index][elem_i] = raw_grad(dim_index);
        continue;
      }

      Real alpha = 1.0;
      const Point & elem_centroid = elem_info->centroid();

      // An affine field is represented exactly by the least-squares polynomial. Do not let the
      // nonlinear limiter destroy that consistency on unequal coarse-fine center spacings.
      Real maximum_fit_residual = 0.0;
      Real value_scale = std::max(1.0, std::abs(phi_elem));
      for (const auto & [normalized_offset, value_delta] : neighbor_samples)
      {
        maximum_fit_residual = std::max(
            maximum_fit_residual, std::abs(value_delta - raw_grad * (scale * normalized_offset)));
        value_scale = std::max(value_scale, std::abs(phi_elem + value_delta));
      }

      const bool affine_stencil = maximum_fit_residual <= 1e-12 * value_scale;

      if (!affine_stencil && _limiter_type == Moose::FV::GradientLimiterType::MichalakOllivierGooch)
      {
        // Michalak & Ollivier-Gooch accuracy-preserving limiter with the extended-bounds
        // modification (MOGE): the admissible min/max are widened with the vertex-neighbor
        // values so that cells which are extremal only within their face-neighbor set (a
        // frequent false positive on stair-stepped 2:1 refinement boundaries) are not
        // mistakenly limited.
        Real extended_max = max_value;
        Real extended_min = min_value;
        for (const auto local_node : make_range(elem->n_nodes()))
        {
          const auto node_it = _node_to_elem_map.find(elem->node_id(local_node));
          if (node_it == _node_to_elem_map.end())
            continue;
          for (const auto neighbor_id : node_it->second)
          {
            if (neighbor_id == elem->id())
              continue;
            const auto & neighbor_info = _fe_problem.mesh().elemInfo(neighbor_id);
            if (!_current_var->hasBlocks(neighbor_info.elem()->subdomain_id()))
              continue;
            const auto neighbor_dof =
                neighbor_info.dofIndices()[_system_number][_current_var->number()];
            if (neighbor_dof == libMesh::DofObject::invalid_id)
              continue;
            // Guard against reading values which are not available in the ghosted solution
            // vector. With the point-neighbor relationship manager in place this should not
            // trigger; the assert flags unexpected ghosting gaps in debug modes.
            if (!_libmesh_system.get_dof_map().semilocal_index(neighbor_dof))
            {
              mooseAssert(false,
                          "A vertex-neighbor dof required by the extended limiter bounds is not "
                          "semilocal. Point-neighbor ghosting appears to be missing.");
              continue;
            }
            const Real phi_neighbor = solution_reader(neighbor_dof);
            extended_max = std::max(extended_max, phi_neighbor);
            extended_min = std::min(extended_min, phi_neighbor);
          }
        }

        // Smooth-extremum deactivation switch: sigma ramps from one (no limiting) to zero
        // (full limiting) as the squared stencil variation crosses (kappa h)^3, using the
        // smooth step S(s) = 2 s^3 - 3 s^2 + 1 for differentiability.
        const Real stencil_range = extended_max - extended_min;
        const Real range_squared = stencil_range * stencil_range;
        const Real kappa_h_cubed = std::pow(mog_smoothness_constant * scale, 3);
        Real sigma;
        if (range_squared <= kappa_h_cubed)
          sigma = 1.0;
        else if (range_squared >= 2.0 * kappa_h_cubed)
          sigma = 0.0;
        else
        {
          const Real s = (range_squared - kappa_h_cubed) / kappa_h_cubed;
          sigma = 2.0 * s * s * s - 3.0 * s * s + 1.0;
        }

        if (sigma < 1.0)
        {
          Real phi_limiter = 1.0;
          for (const auto & face_point : internal_face_points)
          {
            const Real delta_face = raw_grad * (face_point - elem_centroid);
            // A vanishing reconstruction delta cannot violate the bounds (y -> infinity,
            // which lies on the plateau).
            if (std::abs(delta_face) <= 1e-14 * value_scale)
              continue;
            const Real admissible_delta =
                delta_face >= 0.0 ? extended_max - phi_elem : phi_elem - extended_min;
            phi_limiter =
                std::min(phi_limiter, mogLimiterFunction(admissible_delta / std::abs(delta_face)));
          }
          alpha = sigma + phi_limiter * (1.0 - sigma);
        }
      }
      else if (!affine_stencil)
      {
        // Venkatakrishnan's epsilon regularization: eps^2 = (K h)^3 sits between the
        // O(h^4) scale of squared smooth-extremum variations and the O(1) scale of
        // squared discontinuity jumps. It smoothly deactivates the limiter where the
        // data is resolved -- restoring second-order accuracy at smooth extrema, where
        // the previous hard admissible_delta <= 0 clip zeroed the gradient -- while
        // still suppressing overshoots at unresolved fronts.
        const Real epsilon_squared = std::pow(venkatakrishnan_smoothness_constant * scale, 3);

        for (const auto & face_point : internal_face_points)
        {
          const Real delta_face = raw_grad * (face_point - elem_centroid);
          const Real admissible_delta =
              delta_face >= 0.0 ? max_value - phi_elem : phi_elem - min_value;
          if (std::abs(delta_face) <= admissible_delta * (1.0 + 1e-12))
            continue;

          // Regularized form of beta = (2r + 1) / (r (2r + 1) + 1) with
          // r = |delta_face| / admissible_delta: multiplying through by
          // admissible_delta^2 and adding eps^2 to numerator and denominator
          // recovers Venkatakrishnan's smooth limiter function.
          const Real face_delta_magnitude = std::abs(delta_face);
          const Real beta = (admissible_delta * admissible_delta + epsilon_squared +
                             2.0 * admissible_delta * face_delta_magnitude) /
                            (admissible_delta * admissible_delta +
                             admissible_delta * face_delta_magnitude +
                             2.0 * face_delta_magnitude * face_delta_magnitude + epsilon_squared);
          alpha = std::min(alpha, beta);
        }
      }

      const VectorValue<Real> limited_grad = alpha * raw_grad;
      for (const auto dim_index : make_range(_dim))
        temporary_values[dim_index][elem_i] = limited_grad(dim_index);
    }

    for (const auto dim_index : make_range(_dim))
    {
      _temporary_limited_gradient[dim_index]->add_vector(temporary_values[dim_index].data(),
                                                         dof_indices);
    }
  }
}

void
ComputeLinearFVLimitedGradientThread::join(const ComputeLinearFVLimitedGradientThread & /*y*/)
{
}
