//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "PLICGeometry.h"

#include "MooseError.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <tuple>

#include "libmesh/dense_matrix.h"
#include "libmesh/dense_vector.h"
#include "libmesh/elem.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"
#include "libmesh/point_locator_base.h"
#include "timpi/parallel_sync.h"

namespace NS::PLIC
{
Real
polygonArea(const std::vector<Point> & vertices)
{
  Real twice_area = 0.0;
  for (const auto vertex : index_range(vertices))
  {
    const Point & first = vertices[vertex];
    const Point & second = vertices[(vertex + 1) % vertices.size()];
    twice_area += first(0) * second(1) - second(0) * first(1);
  }
  return 0.5 * std::abs(twice_area);
}

bool
isConvex(const std::vector<Point> & vertices)
{
  if (vertices.size() < 3)
    return false;

  Real orientation = 0.0;
  for (const auto vertex : index_range(vertices))
  {
    const Point first_edge = vertices[(vertex + 1) % vertices.size()] - vertices[vertex];
    const Point second_edge =
        vertices[(vertex + 2) % vertices.size()] - vertices[(vertex + 1) % vertices.size()];
    const Real cross = first_edge(0) * second_edge(1) - first_edge(1) * second_edge(0);
    if (std::abs(cross) <= libMesh::TOLERANCE)
      continue;
    if (orientation == 0.0)
      orientation = cross;
    else if (cross * orientation < 0.0)
      return false;
  }
  return orientation != 0.0;
}

Real
positiveArea(const RealVectorValue & normal, const Real offset, const std::vector<Point> & vertices)
{
  return polygonArea(clipPositiveHalfSpace(normal, offset, vertices));
}

std::vector<Point>
clipPositiveHalfSpace(const RealVectorValue & normal,
                      const Real offset,
                      const std::vector<Point> & vertices)
{
  std::vector<Point> clipped;
  clipped.reserve(vertices.size() + 2);

  for (const auto edge : index_range(vertices))
  {
    const Point & first = vertices[edge];
    const Point & second = vertices[(edge + 1) % vertices.size()];
    const Real first_distance = normal * first - offset;
    const Real second_distance = normal * second - offset;
    const bool first_inside = first_distance >= 0.0;
    const bool second_inside = second_distance >= 0.0;

    if (first_inside)
      clipped.push_back(first);
    if (first_inside != second_inside)
      clipped.push_back(first +
                        first_distance / (first_distance - second_distance) * (second - first));
  }

  return clipped;
}

Real
positiveFraction(const RealVectorValue & normal,
                 const Real offset,
                 const std::vector<Point> & vertices)
{
  if (vertices.size() < 3)
    mooseError("Cannot compute a PLIC fraction in a polygon with fewer than three vertices.");

  const Real area = polygonArea(vertices);
  if (area <= std::numeric_limits<Real>::epsilon())
    mooseError("Cannot compute a PLIC fraction in a degenerate polygon.");
  return positiveArea(normal, offset, vertices) / area;
}

Real
planeOffset(const RealVectorValue & normal,
            const Real target_fraction,
            const std::vector<Point> & vertices,
            const unsigned int maximum_iterations)
{
  Real lower = std::numeric_limits<Real>::max();
  Real upper = std::numeric_limits<Real>::lowest();
  for (const auto & vertex : vertices)
  {
    const Real projection = normal * vertex;
    lower = std::min(lower, projection);
    upper = std::max(upper, projection);
  }

  for (const auto iteration : make_range(maximum_iterations))
  {
    (void)iteration;
    const Real midpoint = 0.5 * (lower + upper);
    if (positiveFraction(normal, midpoint, vertices) > target_fraction)
      lower = midpoint;
    else
      upper = midpoint;
  }
  return 0.5 * (lower + upper);
}

Segment
interfaceSegment(const Point & centroid,
                 const RealVectorValue & normal,
                 const Real offset,
                 const std::vector<Point> & vertices)
{
  std::vector<Point> intersections;
  intersections.reserve(vertices.size());

  Real length_scale = 0.0;
  for (const auto & vertex : vertices)
    length_scale = std::max(length_scale, vertex.norm());
  const Real tolerance =
      64.0 * std::numeric_limits<Real>::epsilon() * std::max(length_scale, std::abs(offset));

  const auto add_unique = [&intersections, tolerance](const Point & point)
  {
    if (std::none_of(intersections.begin(),
                     intersections.end(),
                     [&point, tolerance](const Point & existing)
                     { return (point - existing).norm() <= tolerance; }))
      intersections.push_back(point);
  };

  for (const auto edge : index_range(vertices))
  {
    const Point & first = vertices[edge];
    const Point & second = vertices[(edge + 1) % vertices.size()];
    const Real first_distance = normal * first - offset;
    const Real second_distance = normal * second - offset;
    if (std::abs(first_distance) <= tolerance)
      add_unique(first);
    if (first_distance * second_distance < 0.0)
      add_unique(first + first_distance / (first_distance - second_distance) * (second - first));
  }

  if (intersections.size() < 2)
    mooseError("Failed to intersect a CLSVOF PLIC line with its polygonal cell.");

  std::pair<unsigned int, unsigned int> endpoints{0, 1};
  Real maximum_length = 0.0;
  for (const auto first : index_range(intersections))
    for (const auto second : make_range(first + 1, intersections.size()))
      if (const Real length = (intersections[second] - intersections[first]).norm();
          length > maximum_length)
      {
        maximum_length = length;
        endpoints = {first, second};
      }

  return {centroid + intersections[endpoints.first], centroid + intersections[endpoints.second]};
}

std::vector<Point>
sweptFacePolygon(const Point & first,
                 const Point & second,
                 const RealVectorValue & donor_displacement)
{
  if ((second - first).norm() <= std::numeric_limits<Real>::epsilon())
    mooseError("Cannot construct a swept PLIC region from a degenerate face.");
  if (donor_displacement.norm() <= std::numeric_limits<Real>::epsilon())
    return {};

  // donor_displacement points from the donor-cell interior toward the face. The swept region is
  // therefore the face segment extruded backward into the donor cell.
  return {first - donor_displacement, second - donor_displacement, second, first};
}

Real
sweptPositiveArea(const Point & first,
                  const Point & second,
                  const RealVectorValue & donor_displacement,
                  const RealVectorValue & interface_normal,
                  const Real interface_offset)
{
  const auto swept_polygon = sweptFacePolygon(first, second, donor_displacement);
  return swept_polygon.empty() ? 0.0
                               : positiveArea(interface_normal, interface_offset, swept_polygon);
}

Real
distanceToSegment(const Point & point, const Segment & segment)
{
  const Point tangent = segment.second - segment.first;
  const Real squared_length = tangent.norm_sq();
  if (squared_length <= std::numeric_limits<Real>::epsilon())
    return (point - segment.first).norm();

  const Real coordinate =
      std::clamp(((point - segment.first) * tangent) / squared_length, 0.0, 1.0);
  return (point - (segment.first + coordinate * tangent)).norm();
}

PlaneMap
reconstructAdaptivePlanes(const libMesh::MeshBase & mesh,
                          const std::vector<AdaptiveCell> & cells,
                          const unsigned int maximum_iterations)
{
  constexpr Real fraction_tolerance = 1e-12;
  if (mesh.mesh_dimension() != 2)
    mooseError("Adaptive PLIC reconstruction requires a two-dimensional mesh.");
  std::unordered_map<libMesh::dof_id_type, const AdaptiveCell *> cell_by_id;
  std::vector<const AdaptiveCell *> ordered_cells;
  cell_by_id.reserve(cells.size());
  ordered_cells.reserve(cells.size());
  for (const auto & cell : cells)
  {
    if (!cell.elem || !cell.elem->active())
      continue;
    cell_by_id.emplace(cell.elem->id(), &cell);
    ordered_cells.push_back(&cell);
  }
  std::sort(ordered_cells.begin(),
            ordered_cells.end(),
            [](const AdaptiveCell * const first, const AdaptiveCell * const second)
            {
              if (first->elem->level() != second->elem->level())
                return first->elem->level() < second->elem->level();
              return first->elem->id() < second->elem->id();
            });

  auto point_locator = libMesh::PointLocatorBase::build(libMesh::TREE_ELEMENTS, mesh);
  point_locator->enable_out_of_mesh_mode();

  Point domain_minimum(std::numeric_limits<Real>::max(),
                       std::numeric_limits<Real>::max(),
                       std::numeric_limits<Real>::max());
  Point domain_maximum(std::numeric_limits<Real>::lowest(),
                       std::numeric_limits<Real>::lowest(),
                       std::numeric_limits<Real>::lowest());
  for (const auto * const node : mesh.node_ptr_range())
    for (const auto axis : make_range(mesh.mesh_dimension()))
    {
      domain_minimum(axis) = std::min(domain_minimum(axis), (*node)(axis));
      domain_maximum(axis) = std::max(domain_maximum(axis), (*node)(axis));
    }
  for (const auto axis : make_range(mesh.mesh_dimension()))
  {
    mesh.comm().min(domain_minimum(axis));
    mesh.comm().max(domain_maximum(axis));
  }

  std::unordered_map<libMesh::dof_id_type, RealVectorValue> gradients;
  gradients.reserve(cells.size());
  PlaneMap planes;
  planes.reserve(cells.size());

  const auto cell_polygon = [](const libMesh::Elem & elem)
  {
    std::vector<Point> vertices;
    vertices.reserve(elem.n_vertices());
    for (const auto vertex : make_range(elem.n_vertices()))
      vertices.push_back(elem.point(vertex));
    return vertices;
  };

  using RestrictionSum = std::pair<Real, Real>;
  using RestrictionContribution = std::tuple<libMesh::dof_id_type, Real, Real>;
  std::unordered_map<libMesh::processor_id_type,
                     std::unordered_map<libMesh::dof_id_type, RestrictionSum>>
      pending_restrictions;
  // A ghost ancestor may not carry its complete family tree. Accumulate each owned active
  // descendant on the ancestor owner so coarse stencil samples use the full restricted value.
  for (const AdaptiveCell * const cell : ordered_cells)
    if (cell->elem->processor_id() == mesh.processor_id())
    {
      const Real area = polygonArea(cell_polygon(*cell->elem));
      const libMesh::Elem * ancestor = cell->elem->parent();
      while (ancestor && ancestor != libMesh::remote_elem)
      {
        auto & sum = pending_restrictions[ancestor->processor_id()][ancestor->id()];
        sum.first += area * cell->level_set;
        sum.second += area;
        ancestor = ancestor->parent();
      }
    }

  std::unordered_map<libMesh::processor_id_type, std::vector<RestrictionContribution>>
      restrictions_to_owners;
  for (const auto & [owner, contributions] : pending_restrictions)
    for (const auto & [id, sum] : contributions)
      restrictions_to_owners[owner].emplace_back(id, sum.first, sum.second);

  std::unordered_map<libMesh::dof_id_type, RestrictionSum> restricted_level_set;
  auto accumulate_restrictions =
      [&restricted_level_set](const libMesh::processor_id_type,
                              const std::vector<RestrictionContribution> & contributions)
  {
    for (const auto & [id, weighted_value, area] : contributions)
    {
      auto & sum = restricted_level_set[id];
      sum.first += weighted_value;
      sum.second += area;
    }
  };
  TIMPI::push_parallel_vector_data(mesh.comm(), restrictions_to_owners, accumulate_restrictions);

  std::unordered_map<libMesh::processor_id_type, std::vector<libMesh::dof_id_type>> queries;
  for (const AdaptiveCell * const cell : ordered_cells)
  {
    const libMesh::Elem * ancestor = cell->elem->parent();
    while (ancestor && ancestor != libMesh::remote_elem)
    {
      if (ancestor->processor_id() != mesh.processor_id())
        queries[ancestor->processor_id()].push_back(ancestor->id());
      ancestor = ancestor->parent();
    }
  }
  for (auto & [owner, ids] : queries)
  {
    (void)owner;
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
  }

  auto gather_restrictions = [&restricted_level_set](const libMesh::processor_id_type,
                                                     const std::vector<libMesh::dof_id_type> & ids,
                                                     std::vector<RestrictionSum> & sums)
  {
    sums.reserve(ids.size());
    for (const auto id : ids)
      sums.push_back(restricted_level_set.at(id));
  };
  auto receive_restrictions = [&restricted_level_set](const libMesh::processor_id_type,
                                                      const std::vector<libMesh::dof_id_type> & ids,
                                                      const std::vector<RestrictionSum> & sums)
  {
    for (const auto entry : index_range(ids))
      restricted_level_set[ids[entry]] = sums[entry];
  };
  const RestrictionSum * restriction_example = nullptr;
  TIMPI::pull_parallel_vector_data(
      mesh.comm(), queries, gather_restrictions, receive_restrictions, restriction_example);

  for (const AdaptiveCell * const target : ordered_cells)
  {
    const auto * const elem = target->elem;
    if (elem->n_vertices() != 4)
      mooseError("Adaptive PLIC reconstruction requires quadrilateral cells; element ",
                 elem->id(),
                 " has ",
                 elem->n_vertices(),
                 " vertices.");

    std::array<Real, 2> extent;
    for (const auto axis : make_range(2))
    {
      Real minimum = std::numeric_limits<Real>::max();
      Real maximum = std::numeric_limits<Real>::lowest();
      for (const auto vertex : make_range(elem->n_vertices()))
      {
        minimum = std::min(minimum, elem->point(vertex)(axis));
        maximum = std::max(maximum, elem->point(vertex)(axis));
      }
      extent[axis] = maximum - minimum;
      if (extent[axis] <= libMesh::TOLERANCE)
        mooseError("Adaptive PLIC reconstruction encountered a degenerate cell ", elem->id(), ".");
    }

    const Point center = elem->vertex_average();
    const Real scale = elem->hmin();
    const Real epsilon = 2.0 * scale;
    const bool needs_complete_stencil = std::abs(target->level_set) < epsilon ||
                                        (target->volume_fraction > fraction_tolerance &&
                                         target->volume_fraction < 1.0 - fraction_tolerance);
    libMesh::DenseMatrix<Real> matrix(3, 3);
    libMesh::DenseVector<Real> right_hand_side(3);

    const auto add_sample =
        [&](const Point & sample_center, const Real sample_value, const bool center_sample)
    {
      if (std::abs(sample_value) >= epsilon)
        return;
      const Real delta_weight =
          0.5 / epsilon * (1.0 + std::cos(libMesh::pi * sample_value / epsilon));
      const Real weight = (center_sample ? 16.0 : 1.0) * delta_weight;
      const Point normalized_offset = (sample_center - center) / scale;
      const std::array<Real, 3> basis = {normalized_offset(0), normalized_offset(1), 1.0};
      for (const auto row : make_range(3))
      {
        right_hand_side(row) += weight * basis[row] * sample_value;
        for (const auto column : make_range(3))
          matrix(row, column) += weight * basis[row] * basis[column];
      }
    };

    std::array<std::vector<Real>, 2> vertex_coordinates;
    for (const auto axis : make_range(2))
    {
      for (const auto vertex : make_range(elem->n_vertices()))
      {
        const Real coordinate = elem->point(vertex)(axis);
        if (std::none_of(vertex_coordinates[axis].begin(),
                         vertex_coordinates[axis].end(),
                         [coordinate](const Real existing)
                         { return std::abs(existing - coordinate) <= libMesh::TOLERANCE; }))
          vertex_coordinates[axis].push_back(coordinate);
      }
    }
    const bool axis_aligned =
        vertex_coordinates[0].size() == 2 && vertex_coordinates[1].size() == 2;

    if (!axis_aligned)
    {
      std::set<const libMesh::Elem *> patch;
      elem->find_point_neighbors(patch);
      patch.insert(elem);
      for (const auto * const sample : patch)
      {
        const auto sample_it = cell_by_id.find(sample->id());
        if (sample_it != cell_by_id.end())
          add_sample(sample->vertex_average(), sample_it->second->level_set, sample == elem);
      }
    }
    else
    {
      for (const int i : {-1, 0, 1})
        for (const int j : {-1, 0, 1})
        {
          Point sample_center = center;
          sample_center(0) += i * extent[0];
          sample_center(1) += j * extent[1];
          const libMesh::Elem * located = (*point_locator)(sample_center);
          const bool inside_domain = sample_center(0) >= domain_minimum(0) - libMesh::TOLERANCE &&
                                     sample_center(0) <= domain_maximum(0) + libMesh::TOLERANCE &&
                                     sample_center(1) >= domain_minimum(1) - libMesh::TOLERANCE &&
                                     sample_center(1) <= domain_maximum(1) + libMesh::TOLERANCE;
          if (!located || !cell_by_id.count(located->id()))
          {
            if (inside_domain && needs_complete_stencil &&
                elem->processor_id() == mesh.processor_id())
              mooseError("The adaptive PLIC stencil for element ",
                         elem->id(),
                         " is missing the in-domain sample at ",
                         sample_center,
                         located ? "; the locator returned element " +
                                       std::to_string(located->id()) + " without field data"
                                 : "; the point locator returned no element",
                         ".");
            continue;
          }

          const auto located_it = cell_by_id.find(located->id());

          Real sample_value = 0.0;
          if (located->level() < elem->level())
          {
            const AdaptiveCell & coarse = *located_it->second;
            const bool mixed = coarse.volume_fraction > fraction_tolerance &&
                               coarse.volume_fraction < 1.0 - fraction_tolerance;
            if (mixed)
            {
              const auto plane_it = planes.find(located->id());
              if (plane_it == planes.end())
                mooseError("A coarse PLIC plane was not reconstructed before fine element ",
                           elem->id(),
                           ".");
              sample_value = plane_it->second.normal * sample_center - plane_it->second.offset;
            }
            else
            {
              const auto gradient_it = gradients.find(located->id());
              sample_value = coarse.level_set;
              if (gradient_it != gradients.end())
                sample_value += gradient_it->second * (sample_center - located->vertex_average());
            }
          }
          else if (located->level() == elem->level())
            sample_value = located_it->second->level_set;
          else
          {
            const libMesh::Elem * ancestor = located;
            while (ancestor->level() > elem->level())
              ancestor = ancestor->parent();

            const auto restriction = restricted_level_set.find(ancestor->id());
            if (restriction == restricted_level_set.end())
              mooseError("No distributed fine-to-coarse level-set restriction is available for "
                         "element ",
                         ancestor->id(),
                         ".");
            const auto [weighted_value, area_sum] = restriction->second;
            const Real ancestor_area = polygonArea(cell_polygon(*ancestor));
            if (std::abs(area_sum - ancestor_area) > 1e-10 * ancestor_area)
              mooseError("The distributed fine-to-coarse level-set restriction is incomplete for "
                         "element ",
                         ancestor->id(),
                         ".");
            sample_value = weighted_value / area_sum;
          }

          add_sample(sample_center, sample_value, i == 0 && j == 0);
        }
    }

    libMesh::DenseVector<Real> coefficients(3);
    matrix.svd_solve(right_hand_side, coefficients);
    RealVectorValue gradient(coefficients(0) / scale, coefficients(1) / scale, 0.0);
    gradients.emplace(elem->id(), gradient);

    if (target->volume_fraction <= fraction_tolerance ||
        target->volume_fraction >= 1.0 - fraction_tolerance)
      continue;

    const Real magnitude = gradient.norm();
    if (!std::isfinite(magnitude) || magnitude <= libMesh::TOLERANCE)
      mooseError("The resolution-consistent level-set stencil produced no usable PLIC normal in "
                 "mixed element ",
                 elem->id(),
                 ".");
    const RealVectorValue normal = gradient / magnitude;
    const auto vertices = cell_polygon(*elem);
    planes.emplace(elem->id(),
                   Plane{normal,
                         planeOffset(normal,
                                     std::clamp(target->volume_fraction, 0.0, 1.0),
                                     vertices,
                                     maximum_iterations)});
  }

  return planes;
}
}
