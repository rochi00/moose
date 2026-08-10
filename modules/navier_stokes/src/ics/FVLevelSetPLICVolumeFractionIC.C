//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "FVLevelSetPLICVolumeFractionIC.h"

#include "ElemInfo.h"
#include "FEProblemBase.h"
#include "Function.h"
#include "MooseVariableFE.h"
#include "PLICGeometry.h"
#include "SystemBase.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

registerMooseObject("NavierStokesApp", FVLevelSetPLICVolumeFractionIC);

InputParameters
FVLevelSetPLICVolumeFractionIC::validParams()
{
  InputParameters params = FVInitialCondition::validParams();
  params.addRequiredParam<FunctionName>(
      "level_set_function",
      "Signed level-set function whose positive phase initializes the volume fraction.");
  params.addClassDescription(
      "Initializes a finite-volume phase fraction by clipping each convex quadrilateral "
      "cell with the local tangent plane of a level-set function.");
  return params;
}

FVLevelSetPLICVolumeFractionIC::FVLevelSetPLICVolumeFractionIC(const InputParameters & parameters)
  : FVInitialCondition(parameters), _level_set_function(getFunction("level_set_function"))
{
  if (_fe_problem.mesh().dimension() != 2)
    paramError("variable", "FVLevelSetPLICVolumeFractionIC requires a two-dimensional mesh.");
}

void
FVLevelSetPLICVolumeFractionIC::computeElement(const ElemInfo & elem_info)
{
  const Elem * const elem = elem_info.elem();
  if (elem->n_vertices() != 4)
    mooseError(name(), ": FVLevelSetPLICVolumeFractionIC requires quadrilateral elements.");

  const Point & centroid = elem_info.centroid();
  std::vector<Point> vertices;
  vertices.reserve(elem->n_vertices());
  Real maximum_vertex_distance = 0.0;
  for (const auto vertex : make_range(elem->n_vertices()))
  {
    vertices.push_back(elem->point(vertex) - centroid);
    maximum_vertex_distance = std::max(maximum_vertex_distance, vertices.back().norm());
  }
  if (!NS::PLIC::isConvex(vertices) || NS::PLIC::polygonArea(vertices) <= libMesh::TOLERANCE)
    mooseError(name(), ": requires nondegenerate convex quadrilateral elements.");

  const Real level_set_value = _level_set_function.value(_t, centroid);
  Real fraction;
  if (level_set_value >= maximum_vertex_distance)
    fraction = 1.0;
  else if (level_set_value <= -maximum_vertex_distance)
    fraction = 0.0;
  else
  {
    RealVectorValue normal = _level_set_function.gradient(_t, centroid);
    normal(2) = 0.0;
    const Real gradient_magnitude = normal.norm();
    if (!std::isfinite(gradient_magnitude) || gradient_magnitude <= libMesh::TOLERANCE)
      mooseError(
          name(), ": the level-set function has no usable gradient in element ", elem->id(), ".");
    normal /= gradient_magnitude;

    const Real offset = -level_set_value / gradient_magnitude;
    fraction = NS::PLIC::positiveFraction(normal, offset, vertices);
  }

  _base_var.prepareIC();
  const auto system_number = _base_var.sys().number();
  const auto variable_number = _base_var.number();
  const auto dof = elem_info.dofIndices()[system_number][variable_number];
  _base_var.sys().solution().set(dof, fraction);
}

Real
FVLevelSetPLICVolumeFractionIC::value(const Point &)
{
  mooseError(name(), ": point evaluation is undefined because this IC computes cell fractions.");
}
