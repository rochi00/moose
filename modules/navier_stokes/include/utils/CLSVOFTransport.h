//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#pragma once

#include "MooseTypes.h"

namespace NS::CLSVOF
{
enum class SweepStage
{
  First,
  Second
};

/**
 * Apply the two-dimensional split update of Sussman and Puckett, equations (28)-(29).
 * Flux arguments are net outward, integrated face fluxes.
 */
Real splitScalarUpdate(Real old_value,
                       Real net_scalar_flux,
                       Real net_volumetric_flux,
                       Real dt,
                       Real cell_volume,
                       SweepStage stage);

/**
 * Extrapolate a level-set value to the space-time midpoint of an outgoing face flux.
 * This is the coordinate-free form of equations (34)-(35) for a Cartesian sweep.
 */
Real spaceTimeFaceValue(Real donor_value,
                        Real directional_derivative,
                        Real donor_to_face_distance,
                        Real outgoing_normal_speed,
                        Real dt);
}
