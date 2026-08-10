//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "ConservativeGeometricCLSVOFAdvector.h"

#include "CLSVOFTransport.h"
#include "ElemInfo.h"
#include "FEProblemBase.h"
#include "FaceInfo.h"
#include "LinearSystem.h"
#include "MooseFunctorArguments.h"
#include "MooseMesh.h"
#include "PLICGeometry.h"
#include "SubProblem.h"

#include "libmesh/elem.h"
#include "timpi/parallel_sync.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <tuple>

registerMooseObject("NavierStokesApp", ConservativeGeometricCLSVOFAdvector);

InputParameters
ConservativeGeometricCLSVOFAdvector::validParams()
{
  InputParameters params = GeneralUserObject::validParams();
  params += NonADFunctorInterface::validParams();
  params += BlockRestrictable::validParams();
  params.addClassDescription(
      "Advances a volume fraction and level set with geometric PLIC fluxes and the explicit "
      "two-dimensional split CLSVOF update of Sussman and Puckett.");
  params.addRequiredParam<SolverSystemName>("system_name", "Volume-fraction linear system.");
  params.addRequiredParam<VariableName>("variable", "Transported volume-fraction variable.");
  params.addRequiredParam<SolverSystemName>("level_set_system_name", "Level-set linear system.");
  params.addRequiredParam<VariableName>("level_set_variable", "Transported level-set variable.");
  params.addRequiredParam<MooseFunctorName>("face_flux", "Volumetric face-flux functor.");
  params.addRequiredParam<MooseFunctorName>("liquid_density", "Positive-phi phase density.");
  params.addRequiredParam<MooseFunctorName>("gas_density", "Negative-phi phase density.");
  params.addParam<MooseFunctorName>(
      "inflow_volume_fraction",
      "Prescribed incoming volume fraction on every geometric CLSVOF inflow face.");
  params.addParam<MooseFunctorName>(
      "inflow_level_set", "Prescribed incoming level set on every geometric CLSVOF inflow face.");
  params.addRangeCheckedParam<unsigned int>("plane_offset_iterations",
                                            80,
                                            "plane_offset_iterations>0",
                                            "Bisection iterations for the PLIC plane offset.");
  params.addRangeCheckedParam<Real>("boundedness_tolerance",
                                    1e-12,
                                    "boundedness_tolerance>=0",
                                    "Roundoff tolerance outside the physical VOF bounds.");
  params.addRelationshipManager("ElementSideNeighborLayers",
                                Moose::RelationshipManagerType::GEOMETRIC |
                                    Moose::RelationshipManagerType::ALGEBRAIC |
                                    Moose::RelationshipManagerType::COUPLING,
                                [](const InputParameters &, InputParameters & rm_params)
                                {
                                  rm_params.set<unsigned short>("layers") = 2;
                                  rm_params.set<bool>("use_point_neighbors") = true;
                                });
  ExecFlagEnum & exec_enum = params.set<ExecFlagEnum>("execute_on", true);
  exec_enum.addAvailableFlags(EXEC_NONE);
  exec_enum = {EXEC_NONE};
  params.suppressParameter<ExecFlagEnum>("execute_on");
  return params;
}

ConservativeGeometricCLSVOFAdvector::ConservativeGeometricCLSVOFAdvector(
    const InputParameters & params)
  : GeneralUserObject(params),
    NonADFunctorInterface(this),
    BlockRestrictable(this),
    _system_name(getParam<SolverSystemName>("system_name")),
    _variable_name(getParam<VariableName>("variable")),
    _level_set_system_name(getParam<SolverSystemName>("level_set_system_name")),
    _level_set_variable_name(getParam<VariableName>("level_set_variable")),
    _face_flux_name(getParam<MooseFunctorName>("face_flux")),
    _face_flux(getFunctor<Real>("face_flux")),
    _liquid_density(getFunctor<Real>("liquid_density")),
    _gas_density(getFunctor<Real>("gas_density")),
    _inflow_volume_fraction(isParamValid("inflow_volume_fraction")
                                ? &getFunctor<Real>("inflow_volume_fraction")
                                : nullptr),
    _inflow_level_set(isParamValid("inflow_level_set") ? &getFunctor<Real>("inflow_level_set")
                                                       : nullptr),
    _plane_offset_iterations(getParam<unsigned int>("plane_offset_iterations")),
    _boundedness_tolerance(getParam<Real>("boundedness_tolerance")),
    _alpha_phi(_fe_problem.mesh(), blockIDs(), "alpha_phi_limited"),
    _rho_phi(_fe_problem.mesh(), blockIDs(), "rho_phi")
{
  if (_system_name == _level_set_system_name)
    paramError("level_set_system_name", "Alpha and level set must use distinct linear systems.");
  if (static_cast<bool>(_inflow_volume_fraction) != static_cast<bool>(_inflow_level_set))
    paramError("inflow_level_set",
               "Geometric CLSVOF inflow requires both inflow_volume_fraction and "
               "inflow_level_set.");

  for (const auto tid : make_range(libMesh::n_threads()))
  {
    UserObject::_subproblem.addFunctor("alpha_phi_limited", _alpha_phi, tid);
    UserObject::_subproblem.addFunctor("rho_phi", _rho_phi, tid);
  }
}

void
ConservativeGeometricCLSVOFAdvector::initialSetup()
{
  cacheSystemData();
  validateMesh();
  initializeFluxStorage();
}

void
ConservativeGeometricCLSVOFAdvector::meshChanged()
{
  cacheSystemData();
  validateMesh();
  initializeFluxStorage();
}

void
ConservativeGeometricCLSVOFAdvector::cacheSystemData()
{
  _alpha_system = &_fe_problem.getLinearSystem(_fe_problem.linearSysNum(_system_name));
  _level_set_system =
      &_fe_problem.getLinearSystem(_fe_problem.linearSysNum(_level_set_system_name));
  _alpha_var = dynamic_cast<MooseLinearVariableFVReal *>(
      &UserObject::_subproblem.getVariable(0, _variable_name));
  _level_set_var = dynamic_cast<MooseLinearVariableFVReal *>(
      &UserObject::_subproblem.getVariable(0, _level_set_variable_name));
  if (!_alpha_var)
    paramError("variable", "The volume fraction must be a MooseLinearVariableFVReal.");
  if (!_level_set_var)
    paramError("level_set_variable", "The level set must be a MooseLinearVariableFVReal.");
  if (_alpha_var->sys().number() != _alpha_system->number())
    paramError("system_name", "The volume-fraction variable belongs to a different system.");
  if (_level_set_var->sys().number() != _level_set_system->number())
    paramError("level_set_system_name", "The level-set variable belongs to a different system.");

  _alpha_sys_num = _alpha_var->sys().number();
  _alpha_var_num = _alpha_var->number();
  _level_set_sys_num = _level_set_var->sys().number();
  _level_set_var_num = _level_set_var->number();
}

void
ConservativeGeometricCLSVOFAdvector::validateMesh() const
{
  if (_fe_problem.mesh().dimension() != 2)
    mooseError(name(), ": geometric CLSVOF currently requires a two-dimensional mesh.");

  for (const auto * elem : _fe_problem.mesh().getMesh().active_element_ptr_range())
  {
    if (!hasBlocks(elem->subdomain_id()))
      continue;
    if (_subproblem.getCoordSystem(elem->subdomain_id()) != Moose::COORD_XYZ)
      mooseError(name(), ": geometric CLSVOF requires Cartesian XYZ coordinates.");
    if (elem->n_vertices() != 4)
      mooseError(name(), ": geometric CLSVOF requires quadrilateral cells.");

    for (const auto axis : make_range(2))
    {
      Real minimum = std::numeric_limits<Real>::max();
      Real maximum = std::numeric_limits<Real>::lowest();
      for (const auto vertex : make_range(elem->n_vertices()))
      {
        minimum = std::min(minimum, elem->point(vertex)(axis));
        maximum = std::max(maximum, elem->point(vertex)(axis));
      }
      if (maximum - minimum <= libMesh::TOLERANCE)
        mooseError(name(), ": encountered a degenerate geometric CLSVOF cell.");
    }
  }

  for (const auto * fi : _fe_problem.mesh().faceInfo())
    if (fi->faceType(std::make_pair(_alpha_var_num, _alpha_sys_num)) !=
            FaceInfo::VarFaceNeighbors::NEITHER &&
        std::abs(fi->normal()(0)) > libMesh::TOLERANCE &&
        std::abs(fi->normal()(1)) > libMesh::TOLERANCE)
      mooseError(name(), ": geometric CLSVOF currently requires axis-aligned Cartesian faces.");
}

void
ConservativeGeometricCLSVOFAdvector::initializeFluxStorage()
{
  for (const auto * fi : _fe_problem.mesh().faceInfo())
  {
    _alpha_phi[fi->id()] = 0.0;
    _rho_phi[fi->id()] = 0.0;
  }
}

ConservativeGeometricCLSVOFAdvector::ValueMap
ConservativeGeometricCLSVOFAdvector::currentCellValues() const
{
  ValueMap values;
  for (const auto * elem_info : _fe_problem.mesh().elemInfoVector())
  {
    const Elem * const elem = elem_info->elem();
    if (!elem || !hasBlocks(elem->subdomain_id()))
      continue;
    const auto alpha_dof = elem_info->dofIndices()[_alpha_sys_num][_alpha_var_num];
    const auto phi_dof = elem_info->dofIndices()[_level_set_sys_num][_level_set_var_num];
    if (alpha_dof == DofObject::invalid_id || phi_dof == DofObject::invalid_id)
      continue;
    values.emplace(elem->id(),
                   CellValues{_alpha_var->getElemValue(*elem_info, Moose::currentState()),
                              _level_set_var->getElemValue(*elem_info, Moose::currentState())});
  }
  return values;
}

void
ConservativeGeometricCLSVOFAdvector::setCurrentCellValues(const ValueMap & values)
{
  auto & alpha_solution = *_alpha_system->system().current_local_solution;
  auto & phi_solution = *_level_set_system->system().current_local_solution;
  for (const auto * elem_info : _fe_problem.mesh().elemInfoVector())
  {
    const Elem * const elem = elem_info->elem();
    if (!elem || !hasBlocks(elem->subdomain_id()))
      continue;
    const auto value = values.find(elem->id());
    if (value == values.end())
      continue;
    alpha_solution.set(elem_info->dofIndices()[_alpha_sys_num][_alpha_var_num],
                       value->second.alpha);
    phi_solution.set(elem_info->dofIndices()[_level_set_sys_num][_level_set_var_num],
                     value->second.phi);
  }
  alpha_solution.close();
  phi_solution.close();
  _alpha_system->solution() = alpha_solution;
  _level_set_system->solution() = phi_solution;
  _alpha_system->setSolution(alpha_solution);
  _level_set_system->setSolution(phi_solution);
  _alpha_system->computeGradients();
  _level_set_system->computeGradients();
}

void
ConservativeGeometricCLSVOFAdvector::restoreTimestepOldState()
{
  ValueMap old_values;
  for (const auto * elem_info : _fe_problem.mesh().elemInfoVector())
  {
    const Elem * const elem = elem_info->elem();
    if (!elem || !hasBlocks(elem->subdomain_id()))
      continue;
    const auto alpha_dof = elem_info->dofIndices()[_alpha_sys_num][_alpha_var_num];
    const auto phi_dof = elem_info->dofIndices()[_level_set_sys_num][_level_set_var_num];
    old_values.emplace(elem->id(),
                       CellValues{_alpha_system->solutionOld()(alpha_dof),
                                  _level_set_system->solutionOld()(phi_dof)});
  }
  setCurrentCellValues(old_values);
}

void
ConservativeGeometricCLSVOFAdvector::prepareTimestep()
{
  _previous_outer_values = currentCellValues();
  initializeFluxStorage();
  restoreTimestepOldState();
}

unsigned int
ConservativeGeometricCLSVOFAdvector::faceAxis(const FaceInfo & fi) const
{
  return std::abs(fi.normal()(0)) > std::abs(fi.normal()(1)) ? 0 : 1;
}

void
ConservativeGeometricCLSVOFAdvector::buildPLICPlanes()
{
  std::vector<NS::PLIC::AdaptiveCell> cells;
  const auto & mesh = _fe_problem.mesh();
  cells.reserve(mesh.getMesh().n_active_elem());
  for (const auto * const elem : mesh.getMesh().active_element_ptr_range())
  {
    if (!elem || !hasBlocks(elem->subdomain_id()))
      continue;
    const auto & elem_info = mesh.elemInfo(elem->id());
    cells.push_back(
        {elem,
         _level_set_var->getElemValue(elem_info, Moose::currentState()),
         std::clamp(_alpha_var->getElemValue(elem_info, Moose::currentState()), 0.0, 1.0)});
  }
  _plic_planes = NS::PLIC::reconstructAdaptivePlanes(
      _fe_problem.mesh().getMesh(), cells, _plane_offset_iterations);
}

const NS::PLIC::Plane &
ConservativeGeometricCLSVOFAdvector::plicPlane(const ElemInfo & donor) const
{
  const auto plane_it = _plic_planes.find(donor.elem()->id());
  if (plane_it == _plic_planes.end())
    mooseError(name(),
               ": no resolution-consistent PLIC plane is available in mixed element ",
               donor.elem()->id(),
               ".");
  return plane_it->second;
}

Real
ConservativeGeometricCLSVOFAdvector::geometricPhaseFlux(const FaceInfo & fi,
                                                        const ElemInfo & donor,
                                                        const Real donor_alpha,
                                                        const Real volumetric_flux,
                                                        const Real dt) const
{
  const Real integrated_flux = volumetric_flux * fi.faceArea();
  if (donor_alpha <= _boundedness_tolerance)
    return 0.0;
  if (donor_alpha >= 1.0 - _boundedness_tolerance)
    return integrated_flux;

  const auto & plane = plicPlane(donor);
  RealVectorValue tangent(-fi.normal()(1), fi.normal()(0), 0.0);
  const Real tangent_magnitude = tangent.norm();
  if (tangent_magnitude <= libMesh::TOLERANCE)
    mooseError(name(), ": a geometric CLSVOF face has no usable tangent.");
  tangent /= tangent_magnitude;
  // FaceInfo::faceArea is the actual fine subface measure at a coarse/fine interface. Building a
  // side from the coarse element would incorrectly recover the full unsplit coarse face.
  const Point first = fi.faceCentroid() - 0.5 * fi.faceArea() * tangent;
  const Point second = fi.faceCentroid() + 0.5 * fi.faceArea() * tangent;

  const RealVectorValue donor_displacement = fi.normal() * volumetric_flux * dt;
  const Real swept_area =
      NS::PLIC::sweptPositiveArea(first, second, donor_displacement, plane.normal, plane.offset);
  const Real total_swept_area = std::abs(integrated_flux) * dt;
  if (swept_area > total_swept_area + 1e-10 * std::max(total_swept_area, 1.0))
    mooseError(name(), ": clipped phase volume exceeds the swept face volume.");
  return std::copysign(swept_area / dt, volumetric_flux);
}

Real
ConservativeGeometricCLSVOFAdvector::levelSetFlux(const FaceInfo & fi,
                                                  const ElemInfo & donor,
                                                  const Real donor_phi,
                                                  const Real volumetric_flux,
                                                  const Real dt) const
{
  RealVectorValue outward_from_donor = fi.normal();
  if (volumetric_flux < 0.0)
    outward_from_donor *= -1.0;
  const RealVectorValue gradient = MetaPhysicL::raw_value(
      _level_set_var->gradient(makeElemArg(donor.elem()), Moose::currentState()));
  const Real donor_to_face = std::abs((fi.faceCentroid() - donor.centroid()) * outward_from_donor);
  const Real face_value = NS::CLSVOF::spaceTimeFaceValue(
      donor_phi, gradient * outward_from_donor, donor_to_face, std::abs(volumetric_flux), dt);
  return volumetric_flux * fi.faceArea() * face_value;
}

Real
ConservativeGeometricCLSVOFAdvector::rhoPhi(const FaceInfo & fi,
                                            const Real alpha_flux,
                                            const Real volumetric_flux) const
{
  const auto state = Moose::currentState();
  const Real liquid_density =
      MetaPhysicL::raw_value(_liquid_density(functorFaceArg(_liquid_density, fi), state));
  const Real gas_density =
      MetaPhysicL::raw_value(_gas_density(functorFaceArg(_gas_density, fi), state));
  return gas_density * volumetric_flux * fi.faceArea() +
         (liquid_density - gas_density) * alpha_flux;
}

void
ConservativeGeometricCLSVOFAdvector::sweep(const unsigned int axis,
                                           const bool first_sweep,
                                           const Real dt,
                                           const Real timestep_weight)
{
  if (dt <= 0.0)
    mooseError(name(), ": geometric CLSVOF requires a positive time step.");

  buildPLICPlanes();
  const auto values = currentCellValues();
  FluxMap net_alpha_flux;
  FluxMap net_phi_flux;
  FluxMap net_volumetric_flux;
  using FaceKey = std::pair<dof_id_type, unsigned int>;
  using PartitionFlux = std::tuple<FaceKey, Real, Real, Real, Real>;
  std::unordered_map<processor_id_type, std::vector<PartitionFlux>> partition_fluxes_to_send;
  std::map<FaceKey, const FaceInfo *> partition_faces;
  const auto face_key = [](const FaceInfo & fi)
  { return FaceKey(fi.elem().id(), fi.elemSideID()); };

  const auto accumulate_flux = [&](const FaceInfo & fi,
                                   const Real alpha_flux,
                                   const Real phi_flux,
                                   const Real integrated_flux,
                                   const Real rho_flux)
  {
    net_alpha_flux[fi.elem().id()] += alpha_flux;
    net_phi_flux[fi.elem().id()] += phi_flux;
    net_volumetric_flux[fi.elem().id()] += integrated_flux;
    if (fi.neighborPtr())
    {
      net_alpha_flux[fi.neighbor().id()] -= alpha_flux;
      net_phi_flux[fi.neighbor().id()] -= phi_flux;
      net_volumetric_flux[fi.neighbor().id()] -= integrated_flux;
    }

    _alpha_phi[fi.id()] += timestep_weight * alpha_flux;
    _rho_phi[fi.id()] += timestep_weight * rho_flux;
  };

  for (const auto * fi : _fe_problem.mesh().faceInfo())
  {
    const auto face_type = fi->faceType(std::make_pair(_alpha_var_num, _alpha_sys_num));
    if (face_type == FaceInfo::VarFaceNeighbors::NEITHER || faceAxis(*fi) != axis)
      continue;

    const Real volumetric_flux =
        MetaPhysicL::raw_value(_face_flux(functorFaceArg(_face_flux, *fi), Moose::currentState()));
    const bool boundary_face = !fi->neighborPtr();
    if (boundary_face)
    {
      if (face_type != FaceInfo::VarFaceNeighbors::ELEM)
        mooseError(name(), ": geometric CLSVOF requires the volume fraction inside the boundary.");
    }
    else if (face_type != FaceInfo::VarFaceNeighbors::BOTH)
      mooseError(name(), ": geometric CLSVOF requires the volume fraction on both face sides.");
    if (std::abs(volumetric_flux) <= libMesh::TOLERANCE)
      continue;

    if (boundary_face && volumetric_flux < 0.0)
    {
      if (!_inflow_volume_fraction || !_inflow_level_set)
        mooseError(name(),
                   ": geometric CLSVOF inflow requires prescribed volume-fraction and level-set "
                   "boundary data.");

      const Real receiver_width =
          2.0 * std::abs((fi->faceCentroid() - fi->elemInfo()->centroid()) * fi->normal());
      if (std::abs(volumetric_flux) * dt > receiver_width * (1.0 + 1e-10))
        mooseError(name(),
                   ": boundary inflow Courant number exceeds one; reduce dt or enable alpha "
                   "subcycling.");

      const auto state = Moose::currentState();
      const Real incoming_alpha = MetaPhysicL::raw_value(
          (*_inflow_volume_fraction)(functorFaceArg(*_inflow_volume_fraction, *fi), state));
      const Real incoming_phi = MetaPhysicL::raw_value(
          (*_inflow_level_set)(functorFaceArg(*_inflow_level_set, *fi), state));
      if (!std::isfinite(incoming_alpha) || incoming_alpha < -_boundedness_tolerance ||
          incoming_alpha > 1.0 + _boundedness_tolerance)
        mooseError(
            name(), ": prescribed inflow volume fraction ", incoming_alpha, " is outside [0, 1].");
      if (!std::isfinite(incoming_phi))
        mooseError(name(), ": prescribed inflow level set is not finite.");

      const Real integrated_flux = volumetric_flux * fi->faceArea();
      const Real alpha_flux = integrated_flux * std::clamp(incoming_alpha, 0.0, 1.0);
      const Real phi_flux = integrated_flux * incoming_phi;
      accumulate_flux(
          *fi, alpha_flux, phi_flux, integrated_flux, rhoPhi(*fi, alpha_flux, volumetric_flux));
      continue;
    }

    const ElemInfo & donor =
        boundary_face || volumetric_flux >= 0.0 ? *fi->elemInfo() : *fi->neighborInfo();
    const bool partition_face =
        !boundary_face && fi->elem().processor_id() != fi->neighbor().processor_id();
    if (partition_face)
    {
      partition_faces.emplace(face_key(*fi), fi);
      // The donor owner has the complete point-neighbor stencil required by the PLIC fit. It
      // computes the partition flux once and sends that identical flux to the other cell owner.
      if (donor.elem()->processor_id() != processor_id())
        continue;
    }

    const auto donor_values = values.find(donor.elem()->id());
    if (donor_values == values.end())
      mooseError(name(), ": failed to find geometric CLSVOF donor values.");

    const Real donor_width = 2.0 * std::abs((fi->faceCentroid() - donor.centroid()) * fi->normal());
    if (std::abs(volumetric_flux) * dt > donor_width * (1.0 + 1e-10))
      mooseError(name(),
                 ": face Courant number exceeds one; reduce dt or enable alpha subcycling.");

    const Real alpha_flux =
        geometricPhaseFlux(*fi, donor, donor_values->second.alpha, volumetric_flux, dt);
    const Real phi_flux = levelSetFlux(*fi, donor, donor_values->second.phi, volumetric_flux, dt);
    const Real integrated_flux = volumetric_flux * fi->faceArea();
    const Real rho_flux = rhoPhi(*fi, alpha_flux, volumetric_flux);
    accumulate_flux(*fi, alpha_flux, phi_flux, integrated_flux, rho_flux);

    if (partition_face)
    {
      const auto other_pid = fi->elem().processor_id() == processor_id()
                                 ? fi->neighbor().processor_id()
                                 : fi->elem().processor_id();
      partition_fluxes_to_send[other_pid].emplace_back(
          face_key(*fi), alpha_flux, phi_flux, integrated_flux, rho_flux);
    }
  }

  auto receive_partition_fluxes =
      [&](const processor_id_type, const std::vector<PartitionFlux> & received_fluxes)
  {
    for (const auto & [key, alpha_flux, phi_flux, integrated_flux, rho_flux] : received_fluxes)
    {
      const auto face = partition_faces.find(key);
      if (face == partition_faces.end())
        mooseError(name(),
                   ": received flux for unknown partition face (element ",
                   key.first,
                   ", side ",
                   key.second,
                   ").");
      accumulate_flux(*face->second, alpha_flux, phi_flux, integrated_flux, rho_flux);
    }
  };
  TIMPI::push_parallel_vector_data(
      _communicator, partition_fluxes_to_send, receive_partition_fluxes);

  ValueMap updated = values;
  const auto stage = first_sweep ? NS::CLSVOF::SweepStage::First : NS::CLSVOF::SweepStage::Second;
  for (const auto * elem_info : _fe_problem.mesh().elemInfoVector())
  {
    const Elem * const elem = elem_info->elem();
    if (!elem || !hasBlocks(elem->subdomain_id()))
      continue;
    const auto old = values.find(elem->id());
    if (old == values.end())
      continue;
    const Real volume = elem_info->volume() * elem_info->coordFactor();
    auto & value = updated.at(elem->id());
    value.alpha = NS::CLSVOF::splitScalarUpdate(old->second.alpha,
                                                net_alpha_flux[elem->id()],
                                                net_volumetric_flux[elem->id()],
                                                dt,
                                                volume,
                                                stage);
    value.phi = NS::CLSVOF::splitScalarUpdate(old->second.phi,
                                              net_phi_flux[elem->id()],
                                              net_volumetric_flux[elem->id()],
                                              dt,
                                              volume,
                                              stage);
    if (!std::isfinite(value.alpha) || value.alpha < -_boundedness_tolerance ||
        value.alpha > 1.0 + _boundedness_tolerance)
      mooseError(name(),
                 ": geometric CLSVOF produced volume fraction ",
                 value.alpha,
                 " in element ",
                 elem->id(),
                 ".");
    value.alpha = std::clamp(value.alpha, 0.0, 1.0);
  }
  setCurrentCellValues(updated);
}

void
ConservativeGeometricCLSVOFAdvector::advance(const Real dt,
                                             const Real timestep_weight,
                                             const bool x_first)
{
  sweep(x_first ? 0 : 1, true, dt, timestep_weight);
  sweep(x_first ? 1 : 0, false, dt, timestep_weight);
}

void
ConservativeGeometricCLSVOFAdvector::finalizeTimestep()
{
  const auto final_values = currentCellValues();
  Real alpha_difference = 0.0;
  Real alpha_scale = 0.0;
  Real phi_difference = 0.0;
  Real phi_scale = 0.0;
  for (const auto & [elem_id, final_value] : final_values)
  {
    const auto previous = _previous_outer_values.find(elem_id);
    if (previous == _previous_outer_values.end())
      continue;
    const Real alpha_delta = final_value.alpha - previous->second.alpha;
    const Real phi_delta = final_value.phi - previous->second.phi;
    alpha_difference += alpha_delta * alpha_delta;
    alpha_scale += final_value.alpha * final_value.alpha;
    phi_difference += phi_delta * phi_delta;
    phi_scale += final_value.phi * final_value.phi;
  }
  _communicator.sum(alpha_difference);
  _communicator.sum(alpha_scale);
  _communicator.sum(phi_difference);
  _communicator.sum(phi_scale);
  _alpha_residual = std::sqrt(alpha_difference) /
                    std::max(std::sqrt(alpha_scale), std::numeric_limits<Real>::epsilon());
  _level_set_residual = std::sqrt(phi_difference) /
                        std::max(std::sqrt(phi_scale), std::numeric_limits<Real>::epsilon());
}

bool
ConservativeGeometricCLSVOFAdvector::hasFaceSide(const FaceInfo & fi, const bool fi_elem_side) const
{
  const auto face_type = fi.faceType(std::make_pair(_alpha_var_num, _alpha_sys_num));
  if (fi_elem_side)
    return face_type == FaceInfo::VarFaceNeighbors::ELEM ||
           face_type == FaceInfo::VarFaceNeighbors::BOTH;
  return face_type == FaceInfo::VarFaceNeighbors::NEIGHBOR ||
         face_type == FaceInfo::VarFaceNeighbors::BOTH;
}
