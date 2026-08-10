//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "FVFunctorElementIntegralPostprocessor.h"

#include "MooseFunctorArguments.h"

registerMooseObject("NavierStokesApp", FVFunctorElementIntegralPostprocessor);

InputParameters
FVFunctorElementIntegralPostprocessor::validParams()
{
  InputParameters params = ElementIntegralPostprocessor::validParams();
  params.addRequiredParam<MooseFunctorName>("functor", "Cell-centered functor to integrate.");
  params.addClassDescription(
      "Integrates a finite-volume functor using an element argument instead of a quadrature-point "
      "argument.");
  return params;
}

FVFunctorElementIntegralPostprocessor::FVFunctorElementIntegralPostprocessor(
    const InputParameters & parameters)
  : ElementIntegralPostprocessor(parameters), _functor(getFunctor<Real>("functor"))
{
}

Real
FVFunctorElementIntegralPostprocessor::computeQpIntegral()
{
  return _functor(makeElemArg(_current_elem), determineState());
}
