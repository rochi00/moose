//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "LinearFVFluxKernel.h"
#include "FVFaceInterpolationMethod.h"
#include "FVInterpolationMethodInterface.h"

/**
 * Conduction term for the enthalpy-primary low-Mach phase-change method. The matrix carries
 * the implicit coefficient k*dT/dh acting on the specific-enthalpy variable, while a deferred
 * right-hand-side correction restores the exact two-point k*grad(T) face flux at convergence
 * of the enclosing fixed-point iteration. In single-phase cells the temperature is an affine
 * function of the enthalpy, so the correction is identically zero there; only faces touching
 * the mushy front iterate.
 */
class LinearFVEnthalpyConduction : public LinearFVFluxKernel, public FVInterpolationMethodInterface
{
public:
  static InputParameters validParams();

  /**
   * Class constructor.
   * @param params The InputParameters for the kernel.
   */
  LinearFVEnthalpyConduction(const InputParameters & params);

  virtual void setupFaceData(const FaceInfo * face_info) override;

  virtual void initialSetup() override;

  virtual Real computeElemMatrixContribution() override;

  virtual Real computeNeighborMatrixContribution() override;

  virtual Real computeElemRightHandSideContribution() override;

  virtual Real computeNeighborRightHandSideContribution() override;

  virtual Real computeBoundaryMatrixContribution(const LinearFVBoundaryCondition & bc) override;

  virtual Real computeBoundaryRHSContribution(const LinearFVBoundaryCondition & bc) override;

protected:
  /// Computes and caches the implicit (k*dT/dh) and exact (k) face coefficients.
  void computeFaceCoefficients();

  /**
   * Computes the matrix contribution of the implicit k*dT/dh face flux. The cached value
   * is used with different signs for the cell and neighbor rows.
   */
  Real computeFluxMatrixContribution();

  /**
   * Computes the deferred-correction right hand side contribution which replaces the
   * implicit k*dT/dh enthalpy flux with the exact two-point k*grad(T) flux at convergence.
   */
  Real computeFluxRHSContribution();

  /// The functor for the implicit conduction coefficient k*dT/dh
  const Moose::Functor<Real> & _diffusion_coeff;

  /// The functor for the exact thermal conductivity k
  const Moose::Functor<Real> & _thermal_conductivity;

  /// The functor for the temperature reconstructed from the specific enthalpy
  const Moose::Functor<Real> & _temperature;

  /// Optional interpolation method for the face coefficients
  const FVFaceInterpolationMethod * _coeff_interp_method;

  /// The cached matrix contribution
  Real _flux_matrix_contribution;

  /// The cached right hand side contribution
  Real _flux_rhs_contribution;

  /// Cache for the interpolated face coefficients
  bool _cached_face_coefficients;
  Real _face_implicit_coefficient;
  Real _face_conductivity;
};
