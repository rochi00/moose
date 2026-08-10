//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#pragma once

#include "FVInitialConditionTempl.h"

class Function;

/**
 * Initializes a cell-centered volume fraction from the tangent plane of a level-set function.
 */
class FVLevelSetPLICVolumeFractionIC : public FVInitialCondition
{
public:
  static InputParameters validParams();

  FVLevelSetPLICVolumeFractionIC(const InputParameters & parameters);

  virtual void computeElement(const ElemInfo & elem_info) override;

protected:
  virtual Real value(const Point & point) override;

  const Function & _level_set_function;
};
