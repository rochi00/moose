//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#pragma once

#include "libmesh/point.h"
#include "libmesh/vector_value.h"

#include <unordered_map>
#include <vector>

namespace libMesh
{
class Elem;
class MeshBase;
}

namespace NS::PLIC
{
using libMesh::Point;
using libMesh::Real;
using libMesh::RealVectorValue;

struct Segment
{
  Point first;
  Point second;
};

struct Plane
{
  RealVectorValue normal;
  Real offset = 0.0;
};

struct AdaptiveCell
{
  const libMesh::Elem * elem;
  Real level_set;
  Real volume_fraction;
};

using PlaneMap = std::unordered_map<libMesh::dof_id_type, Plane>;
using PersistentPlaneMap = std::unordered_map<libMesh::unique_id_type, Plane>;

Real polygonArea(const std::vector<Point> & vertices);
bool isConvex(const std::vector<Point> & vertices);
std::vector<Point> clipPositiveHalfSpace(const RealVectorValue & normal,
                                         Real offset,
                                         const std::vector<Point> & vertices);
Real positiveArea(const RealVectorValue & normal, Real offset, const std::vector<Point> & vertices);
Real
positiveFraction(const RealVectorValue & normal, Real offset, const std::vector<Point> & vertices);
Real planeOffset(const RealVectorValue & normal,
                 Real target_fraction,
                 const std::vector<Point> & vertices,
                 unsigned int maximum_iterations);
Segment interfaceSegment(const Point & centroid,
                         const RealVectorValue & normal,
                         Real offset,
                         const std::vector<Point> & vertices);
std::vector<Point> sweptFacePolygon(const Point & first,
                                    const Point & second,
                                    const RealVectorValue & donor_displacement);
Real sweptPositiveArea(const Point & first,
                       const Point & second,
                       const RealVectorValue & donor_displacement,
                       const RealVectorValue & interface_normal,
                       Real interface_offset);
Real distanceToSegment(const Point & point, const Segment & segment);
PlaneMap reconstructAdaptivePlanes(const libMesh::MeshBase & mesh,
                                   const std::vector<AdaptiveCell> & cells,
                                   unsigned int maximum_iterations);
}
