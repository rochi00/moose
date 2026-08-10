//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "FVCellGeometricConservationError.h"

#include "FVUtils.h"
#include "MooseMesh.h"
#include "SubProblem.h"

#include <limits>

registerMooseObject("NavierStokesApp", FVCellGeometricConservationError);

InputParameters
FVCellGeometricConservationError::validParams()
{
  InputParameters params = GeneralPostprocessor::validParams();
  params.addClassDescription(
      "Reports the maximum over active finite-volume cells of the surface-vector closure error "
      "normalized by total face area, including split faces at coarse-fine interfaces.");
  return params;
}

FVCellGeometricConservationError::FVCellGeometricConservationError(
    const InputParameters & parameters)
  : GeneralPostprocessor(parameters)
{
}

void
FVCellGeometricConservationError::execute()
{
  _maximum_error = 0.0;
  const auto & mesh = _subproblem.mesh();
  for (const auto * const elem : mesh.getMesh().active_local_element_ptr_range())
  {
    Point surface_closure;
    Real total_face_area = 0.0;
    auto accumulate_surface = [&surface_closure, &total_face_area](const Elem &,
                                                                   const Elem *,
                                                                   const FaceInfo *,
                                                                   const Point & surface_vector,
                                                                   const Real,
                                                                   const bool)
    {
      surface_closure += surface_vector;
      total_face_area += surface_vector.norm();
    };

    const auto coord_type = _subproblem.getCoordSystem(elem->subdomain_id());
    Moose::FV::loopOverElemFaceInfo(
        *elem,
        mesh,
        accumulate_surface,
        coord_type,
        coord_type == Moose::COORD_RZ ? _subproblem.getAxisymmetricRadialCoord()
                                      : libMesh::invalid_uint);

    _maximum_error =
        std::max(_maximum_error,
                 surface_closure.norm() /
                     std::max(total_face_area, std::numeric_limits<Real>::epsilon()));
  }
  _communicator.max(_maximum_error);
}

PostprocessorValue
FVCellGeometricConservationError::getValue() const
{
  return _maximum_error;
}
