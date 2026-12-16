//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "MathFVUtils.h"
#include "MooseLinearVariableFV.h"
#include "FaceInfo.h"

#include <array>
#include <cmath>

class MooseObject;
class InputParameters;
class FEProblemBase;
class ElemInfo;

namespace Moose
{
namespace FV
{
/**
 * Sets the advection and velocity interpolation methods
 * @param obj The \p MooseObject with input parameters to query
 * @param advected_interp_method The advected interpolation method we will set
 * @param velocity_interp_method The velocity interpolation method we will set
 * @return Whether the interpolation methods have indicated that we will need more than the
 * default level of ghosting
 */
bool setInterpolationMethods(const MooseObject & obj,
                             Moose::FV::InterpMethod & advected_interp_method,
                             Moose::FV::InterpMethod & velocity_interp_method);

/**
 * @return interpolation parameters for use in advection object input parameters
 */
InputParameters interpolationParameters();
}
}

namespace NS
{
/**
 * Divide \p numerator by \p denominator, returning \p fallback when the quotient is not
 * representable.
 *
 * Guarding a division with an absolute cutoff such as libMesh::TOLERANCE is only meaningful
 * when the denominator is dimensionless and O(1). libMesh documents that constant as a
 * floating point equality tolerance ("v == 0 is changed to std::abs(v) < TOLERANCE"), so
 * applying it to the dimensional quantities carried by the finite volume machinery -- face
 * areas, cell volumes, densities, integrated fluxes, time steps -- turns the guard into a
 * problem-scale test in disguise. It then rejects perfectly valid values on fine meshes, in
 * small-extent domains, and for any area or volume in 3D. The test below is unit free: it
 * asks only whether the quotient itself came out finite.
 */
inline Real
safeDivide(const Real numerator, const Real denominator, const Real fallback = 0.0)
{
  if (denominator == 0.0)
    return fallback;

  const Real quotient = numerator / denominator;
  return std::isfinite(quotient) ? quotient : fallback;
}

using LinearFVVelocityVariableArray = std::array<const MooseLinearVariableFVReal *, 3>;

/**
 * Adds the standard velocity-component parameters used by linear FV Navier-Stokes objects.
 */
void addLinearFVVelocityVariableParams(InputParameters & params);

/**
 * Gets and validates linear FV velocity variables from the standard u/v/w parameters.
 */
LinearFVVelocityVariableArray getLinearFVVelocityVariables(const MooseObject & obj,
                                                           FEProblemBase & problem,
                                                           THREAD_ID tid,
                                                           unsigned int dim);

/**
 * Reconstructs a velocity vector from linear FV cell-centered velocity component variables.
 */
RealVectorValue linearFVCellVelocity(const LinearFVVelocityVariableArray & velocity_vars,
                                     unsigned int dim,
                                     const ElemInfo & elem_info,
                                     const Moose::StateArg & state);

const ElemInfo & linearFVBoundaryElemInfo(const FaceInfo & fi,
                                          FaceInfo::VarFaceNeighbors face_type);
const ElemInfo & linearFVFaceSideElemInfo(const FaceInfo & fi,
                                          FaceInfo::VarFaceNeighbors face_type);
Real linearFVBoundaryNormalMultiplier(FaceInfo::VarFaceNeighbors face_type);
RealVectorValue linearFVOutwardUnitNormal(const FaceInfo & fi,
                                          FaceInfo::VarFaceNeighbors face_type);

/**
 * Checks to see whether the porosity value jumps from one side to the other of the provided face
 * @param porosity the porosity
 * @param fi the face to inspect for porosity jumps
 * @param time A temporal argument indicating at what time state to evaluate the porosity
 * @return a tuple where the zeroth member indicates whether there is a jump, the first member is
 * the porosity value on the "element" side of the face, and the second member is the porosity value
 * on the "neighbor" side of the face
 */
template <class T>
std::tuple<bool, T, T> isPorosityJumpFace(const Moose::FunctorBase<T> & porosity,
                                          const FaceInfo & fi,
                                          const Moose::StateArg & time);

extern template std::tuple<bool, Real, Real> isPorosityJumpFace<Real>(
    const Moose::FunctorBase<Real> & porosity, const FaceInfo & fi, const Moose::StateArg & time);
extern template std::tuple<bool, ADReal, ADReal> isPorosityJumpFace<ADReal>(
    const Moose::FunctorBase<ADReal> & porosity, const FaceInfo & fi, const Moose::StateArg & time);
}
