//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "CLSVOFTransport.h"

#include "MooseError.h"

#include <cmath>
#include <limits>

namespace NS::CLSVOF
{
Real
splitScalarUpdate(const Real old_value,
                  const Real net_scalar_flux,
                  const Real net_volumetric_flux,
                  const Real dt,
                  const Real cell_volume,
                  const SweepStage stage)
{
  if (dt < 0.0)
    mooseError("A CLSVOF split update requires a nonnegative time step.");
  if (cell_volume <= std::numeric_limits<Real>::epsilon())
    mooseError("A CLSVOF split update requires a positive cell volume.");

  const Real flux_scale = dt / cell_volume;
  if (stage == SweepStage::Second)
    return old_value - flux_scale * net_scalar_flux + flux_scale * old_value * net_volumetric_flux;

  const Real denominator = 1.0 - flux_scale * net_volumetric_flux;
  if (!std::isfinite(denominator) || denominator <= libMesh::TOLERANCE)
    mooseError("The first CLSVOF directional sweep has a nonpositive split-divergence "
               "denominator. Reduce the time step.");

  return (old_value - flux_scale * net_scalar_flux) / denominator;
}

Real
spaceTimeFaceValue(const Real donor_value,
                   const Real directional_derivative,
                   const Real donor_to_face_distance,
                   const Real outgoing_normal_speed,
                   const Real dt)
{
  if (donor_to_face_distance < 0.0 || outgoing_normal_speed < 0.0 || dt < 0.0)
    mooseError("CLSVOF space-time extrapolation requires nonnegative distance, speed, and time.");

  return donor_value +
         (donor_to_face_distance - 0.5 * outgoing_normal_speed * dt) * directional_derivative;
}
}
