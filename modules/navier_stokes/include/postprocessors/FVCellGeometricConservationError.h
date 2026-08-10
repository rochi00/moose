//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#pragma once

#include "GeneralPostprocessor.h"

/**
 * Reports the largest normalized finite-volume cell surface-vector closure error.
 */
class FVCellGeometricConservationError : public GeneralPostprocessor
{
public:
  static InputParameters validParams();

  FVCellGeometricConservationError(const InputParameters & parameters);

  void initialize() override {}
  void execute() override;
  void finalize() override {}
  PostprocessorValue getValue() const override;

private:
  Real _maximum_error = 0.0;
};
