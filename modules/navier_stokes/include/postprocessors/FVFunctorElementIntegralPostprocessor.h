//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#pragma once

#include "ElementIntegralPostprocessor.h"

/**
 * Integrates a cell-centered functor using one ElemArg evaluation per finite-volume cell.
 */
class FVFunctorElementIntegralPostprocessor : public ElementIntegralPostprocessor
{
public:
  static InputParameters validParams();

  FVFunctorElementIntegralPostprocessor(const InputParameters & parameters);

protected:
  virtual Real computeQpIntegral() override;

  const Moose::Functor<Real> & _functor;
};
