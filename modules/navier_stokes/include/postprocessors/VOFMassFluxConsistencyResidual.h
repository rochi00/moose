//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "GeneralPostprocessor.h"

/**
 * Reports the maximum over cells of the mass-momentum consistency residual
 *   | rho^{n+1} - rho^n + div(rho_phi) * dt / V |
 * i.e. the discrepancy between the realized cell density change and the change implied
 * by the published phase-consistent face mass flux. A nonzero value means the momentum
 * advection flux is inconsistent with the actual volume-fraction update at that cell.
 */
class VOFMassFluxConsistencyResidual : public GeneralPostprocessor
{
public:
  static InputParameters validParams();

  VOFMassFluxConsistencyResidual(const InputParameters & parameters);

  virtual void initialize() override {}
  virtual void execute() override;
  virtual void finalize() override;
  virtual PostprocessorValue getValue() const override;

protected:
  /// Area-integrated face mass flux published by the VOF transport (oriented elem -> neighbor)
  const Moose::Functor<Real> & _mass_flux;

  /// Cell density functor
  const Moose::Functor<Real> & _density;

  /// Optional per-area volumetric face flux; when present, the face mass flux is
  /// density(face) * volumetric_flux(face) * area instead of mass_flux_functor
  const Moose::Functor<Real> * const _volumetric_face_flux;

  /// Only print the residual location when the maximum exceeds this value
  const Real _report_threshold;

  /// Maximum residual in density-change units (kg/m^3)
  Real _max_residual;

  /// Location of the maximum residual
  Point _max_point;

  /// Density states at the maximum-residual cell (for interface context)
  Real _max_rho_old;
  Real _max_rho_new;
};
