//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "LinearFVEnthalpyConduction.h"

#include "LinearFVAdvectionDiffusionBC.h"

registerMooseObject("NavierStokesApp", LinearFVEnthalpyConduction);

InputParameters
LinearFVEnthalpyConduction::validParams()
{
  InputParameters params = LinearFVFluxKernel::validParams();
  params.addClassDescription(
      "Conduction term for the enthalpy-primary low-Mach phase-change method: the matrix "
      "carries the implicit k*dT/dh coefficient acting on the specific enthalpy while a "
      "deferred right-hand-side correction restores the exact two-point k*grad(T) face flux "
      "at convergence of the enclosing fixed-point iteration.");
  params.addParam<MooseFunctorName>(
      "diffusion_coeff", "low_mach_k_dT_dh", "The implicit conduction coefficient k*dT/dh.");
  params.addParam<MooseFunctorName>("thermal_conductivity",
                                    "low_mach_thermal_conductivity",
                                    "The exact three-phase thermal conductivity k.");
  params.addParam<MooseFunctorName>("temperature",
                                    "low_mach_temperature_from_enthalpy",
                                    "The temperature reconstructed from the specific enthalpy.");
  params.addParam<InterpolationMethodName>(
      "coeff_interp_method",
      "Optional finite volume interpolation method used to compute the face-centered conduction "
      "coefficients. If omitted, the functors are evaluated directly on the face.");
  params.addParam<bool>("use_nonorthogonal_correction",
                        false,
                        "Nonorthogonal correction is not implemented for this kernel.");
  return params;
}

LinearFVEnthalpyConduction::LinearFVEnthalpyConduction(const InputParameters & params)
  : LinearFVFluxKernel(params),
    FVInterpolationMethodInterface(this),
    _diffusion_coeff(getFunctor<Real>("diffusion_coeff")),
    _thermal_conductivity(getFunctor<Real>("thermal_conductivity")),
    _temperature(getFunctor<Real>("temperature")),
    _coeff_interp_method(isParamValid("coeff_interp_method")
                             ? &getFVFaceInterpolationMethod(
                                   getParam<InterpolationMethodName>("coeff_interp_method"))
                             : nullptr),
    _flux_matrix_contribution(0.0),
    _flux_rhs_contribution(0.0),
    _cached_face_coefficients(false),
    _face_implicit_coefficient(0.0),
    _face_conductivity(0.0)
{
  if (getParam<bool>("use_nonorthogonal_correction"))
    paramError("use_nonorthogonal_correction",
               "Nonorthogonal correction is not implemented for this kernel.");
}

void
LinearFVEnthalpyConduction::setupFaceData(const FaceInfo * face_info)
{
  LinearFVFluxKernel::setupFaceData(face_info);
  _cached_face_coefficients = false;
}

void
LinearFVEnthalpyConduction::initialSetup()
{
  for (const auto bc : _var.getBoundaryConditionMap())
    if (!dynamic_cast<const LinearFVAdvectionDiffusionBC *>(bc.second))
      mooseError(
          bc.second->type(), " is not a compatible boundary condition with ", this->type(), "!");
}

void
LinearFVEnthalpyConduction::computeFaceCoefficients()
{
  if (!_cached_face_coefficients)
  {
    mooseAssert(_current_face_type == FaceInfo::VarFaceNeighbors::BOTH,
                "computeFaceCoefficients() is only valid for two-sided internal faces.");

    const auto state = determineState();

    if (_coeff_interp_method)
    {
      _face_implicit_coefficient =
          _coeff_interp_method->interpolate(_diffusion_coeff, *_current_face_info, state);
      _face_conductivity =
          _coeff_interp_method->interpolate(_thermal_conductivity, *_current_face_info, state);
    }
    else
    {
      const auto face_arg = makeCDFace(*_current_face_info);
      _face_implicit_coefficient = _diffusion_coeff(face_arg, state);
      _face_conductivity = _thermal_conductivity(face_arg, state);
    }

    _cached_face_coefficients = true;
  }
}

Real
LinearFVEnthalpyConduction::computeElemMatrixContribution()
{
  return computeFluxMatrixContribution();
}

Real
LinearFVEnthalpyConduction::computeNeighborMatrixContribution()
{
  return -computeFluxMatrixContribution();
}

Real
LinearFVEnthalpyConduction::computeElemRightHandSideContribution()
{
  return computeFluxRHSContribution();
}

Real
LinearFVEnthalpyConduction::computeNeighborRightHandSideContribution()
{
  return -computeFluxRHSContribution();
}

Real
LinearFVEnthalpyConduction::computeFluxMatrixContribution()
{
  if (!_cached_matrix_contribution)
  {
    computeFaceCoefficients();
    _flux_matrix_contribution =
        _face_implicit_coefficient / _current_face_info->dCNMag() * _current_face_area;
    _cached_matrix_contribution = true;
  }

  return _flux_matrix_contribution;
}

Real
LinearFVEnthalpyConduction::computeFluxRHSContribution()
{
  if (!_cached_rhs_contribution)
  {
    computeFaceCoefficients();

    const auto state = determineState();
    const Real h_elem = _var.getElemValue(*_current_face_info->elemInfo(), state);
    const Real h_neighbor = _var.getElemValue(*_current_face_info->neighborInfo(), state);
    const Real T_elem = _temperature(makeElemArg(_current_face_info->elemPtr()), state);
    const Real T_neighbor = _temperature(makeElemArg(_current_face_info->neighborPtr()), state);

    // Deferred correction: cancels the lagged implicit k*dT/dh enthalpy flux and replaces it
    // with the exact two-point k*grad(T) flux. Identically zero away from the mushy front
    // where T(h) is affine with slope dT/dh.
    _flux_rhs_contribution = (_face_implicit_coefficient * (h_elem - h_neighbor) -
                              _face_conductivity * (T_elem - T_neighbor)) /
                             _current_face_info->dCNMag() * _current_face_area;
    _cached_rhs_contribution = true;
  }

  return _flux_rhs_contribution;
}

Real
LinearFVEnthalpyConduction::computeBoundaryMatrixContribution(const LinearFVBoundaryCondition & bc)
{
  const auto * const diff_bc = static_cast<const LinearFVAdvectionDiffusionBC *>(&bc);
  mooseAssert(diff_bc, "This should be a valid BC!");

  auto grad_contrib = diff_bc->computeBoundaryGradientMatrixContribution() * _current_face_area;
  // If the boundary condition does not include the diffusivity contribution then
  // add it here.
  if (!diff_bc->includesMaterialPropertyMultiplier())
    grad_contrib *= _diffusion_coeff(singleSidedFaceArg(_current_face_info), determineState());

  return grad_contrib;
}

Real
LinearFVEnthalpyConduction::computeBoundaryRHSContribution(const LinearFVBoundaryCondition & bc)
{
  const auto * const diff_bc = static_cast<const LinearFVAdvectionDiffusionBC *>(&bc);
  mooseAssert(diff_bc, "This should be a valid BC!");

  const auto face_arg = singleSidedFaceArg(_current_face_info);
  const auto state = determineState();
  auto grad_contrib = diff_bc->computeBoundaryGradientRHSContribution() * _current_face_area;

  // Value-based boundary conditions (e.g. Dirichlet) supply a two-point boundary-value
  // gradient which we scale by the implicit coefficient and then correct back to the exact
  // two-point k*grad(T) flux. Flux-based boundary conditions already prescribe the physical
  // heat flux, so neither the coefficient nor the correction applies.
  if (!diff_bc->includesMaterialPropertyMultiplier())
  {
    grad_contrib *= _diffusion_coeff(face_arg, state);

    const auto elem_info = (_current_face_type == FaceInfo::VarFaceNeighbors::ELEM)
                               ? _current_face_info->elemInfo()
                               : _current_face_info->neighborInfo();
    const auto cell_to_face = _current_face_info->faceCentroid() - elem_info->centroid();
    const Real distance = std::abs(cell_to_face * _current_face_info->normal());

    const Real h_cell = _var.getElemValue(*elem_info, state);
    const Real h_face = MetaPhysicL::raw_value(_var(face_arg, state));
    const Real T_cell = _temperature(makeElemArg(elem_info->elem()), state);
    const Real T_face = _temperature(face_arg, state);

    // Deferred boundary correction, the single-sided analogue of the internal-face form.
    grad_contrib += (_diffusion_coeff(face_arg, state) * (h_cell - h_face) -
                     _thermal_conductivity(face_arg, state) * (T_cell - T_face)) /
                    distance * _current_face_area;
  }

  return grad_contrib;
}
