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

#include <unordered_map>

/**
 * Conduction term for the enthalpy-primary low-Mach phase-change method. The matrix carries
 * the Newton tangents of the exact two-point flux F = k_f*(T(h_C) - T(h_N))/d: the h_C column
 * holds k_f*dT/dh|_C and the h_N column k_f*dT/dh|_N with cell-local slopes, while a deferred
 * right-hand-side correction restores the exact flux at convergence of the enclosing
 * fixed-point iteration. Because the matrix and the lagged correction share the same tangents,
 * the correction's derivative with respect to the lagged enthalpies vanishes: the iteration
 * converges at Newton quality independent of dt and mesh spacing, and only cells whose
 * tangent changes between iterations (solidus/liquidus crossings) iterate.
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

  /**
   * Begin capturing the face conductivities of the next assembly so that they stay frozen
   * over the remainder of the enclosing enthalpy fixed-point sweep. The conductivity varies
   * with the liquid fraction, and at a steep front its lagged variation dk/dh * dT dominates
   * the Newton tangent k * dT/dh; freezing it per sweep makes the within-sweep operator
   * piecewise linear in the enthalpy (the segregated property treatment of the reference
   * algorithm), while the outer iteration refreshes it.
   */
  void beginFixedPointConductivityCapture();
  /// Stop capturing and replay the captured face conductivities in subsequent assemblies.
  void finishFixedPointConductivityCapture();

protected:
  /// Computes and caches the per-side tangent coefficients k_f*dT/dh|_C, k_f*dT/dh|_N and
  /// the exact face conductivity k_f.
  void computeFaceCoefficients();

  /// Returns the face conductivity for the current face, frozen over the fixed-point sweep
  /// when the capture machinery is engaged.
  Real faceConductivity(const Real live_value);

  /**
   * Computes the deferred-correction right hand side contribution which replaces the
   * lagged per-side tangent enthalpy flux with the exact two-point k*grad(T) flux at
   * convergence.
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

  /// The cached right hand side contribution
  Real _flux_rhs_contribution;

  /// Cache for the face coefficients
  bool _cached_face_coefficients;
  /// Newton tangent coefficients k_f*dT/dh evaluated with the elem- and neighbor-local slopes
  Real _face_elem_coefficient;
  Real _face_neighbor_coefficient;
  Real _face_conductivity;

  /// Face conductivities frozen over one enthalpy fixed-point sweep
  std::unordered_map<dof_id_type, Real> _fixed_point_face_conductivity;
  /// Whether the next assembly captures its face conductivities
  bool _capture_fixed_point_conductivity = false;
  /// Whether assemblies replay the captured face conductivities
  bool _use_fixed_point_conductivity = false;
};
