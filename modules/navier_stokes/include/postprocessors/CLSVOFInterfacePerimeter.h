//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#pragma once

#include "GeneralPostprocessor.h"

class MassConservedLevelSetCorrector;

/**
 * Computes interface perimeter from the PLIC segments reconstructed by a coupled CLSVOF
 * corrector.
 */
class CLSVOFInterfacePerimeter : public GeneralPostprocessor
{
public:
  static InputParameters validParams();

  CLSVOFInterfacePerimeter(const InputParameters & parameters);

  void initialize() override {}
  void execute() override;
  void finalize() override {}
  PostprocessorValue getValue() const override;

private:
  const MassConservedLevelSetCorrector & _corrector;
  Real _perimeter = 0.0;
};
