//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "CLSVOFInterfacePerimeter.h"

#include "MassConservedLevelSetCorrector.h"

registerMooseObject("NavierStokesApp", CLSVOFInterfacePerimeter);

InputParameters
CLSVOFInterfacePerimeter::validParams()
{
  InputParameters params = GeneralPostprocessor::validParams();
  params.addRequiredParam<UserObjectName>(
      "level_set_corrector", "Coupled CLSVOF corrector that owns the PLIC reconstruction.");
  params.addClassDescription(
      "Computes interface perimeter from coupled volume-fraction PLIC segments.");
  return params;
}

CLSVOFInterfacePerimeter::CLSVOFInterfacePerimeter(const InputParameters & parameters)
  : GeneralPostprocessor(parameters),
    _corrector(getUserObject<MassConservedLevelSetCorrector>("level_set_corrector"))
{
}

void
CLSVOFInterfacePerimeter::execute()
{
  _perimeter = _corrector.plicPerimeter();
}

PostprocessorValue
CLSVOFInterfacePerimeter::getValue() const
{
  return _perimeter;
}
