//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "gtest/gtest.h"

#include "CLSVOFTransport.h"

TEST(TestCLSVOFTransport, FirstSweepUsesSplitDivergenceDenominator)
{
  EXPECT_NEAR(NS::CLSVOF::splitScalarUpdate(0.4, 0.1, 0.2, 0.5, 1.0, NS::CLSVOF::SweepStage::First),
              0.35 / 0.9,
              1e-14);
}

TEST(TestCLSVOFTransport, SecondSweepUsesConservativeCompletion)
{
  EXPECT_NEAR(
      NS::CLSVOF::splitScalarUpdate(0.4, -0.1, -0.2, 0.5, 1.0, NS::CLSVOF::SweepStage::Second),
      0.41,
      1e-14);
}

TEST(TestCLSVOFTransport, PreservesConstantAcrossDivergenceFreeSweepPair)
{
  constexpr Real value = 0.37;
  constexpr Real x_divergence = 0.2;
  constexpr Real dt = 0.5;

  const Real intermediate = NS::CLSVOF::splitScalarUpdate(
      value, value * x_divergence, x_divergence, dt, 1.0, NS::CLSVOF::SweepStage::First);
  const Real final = NS::CLSVOF::splitScalarUpdate(intermediate,
                                                   -intermediate * x_divergence,
                                                   -x_divergence,
                                                   dt,
                                                   1.0,
                                                   NS::CLSVOF::SweepStage::Second);

  EXPECT_NEAR(intermediate, value, 1e-14);
  EXPECT_NEAR(final, value, 1e-14);
}

TEST(TestCLSVOFTransport, ExtrapolatesLevelSetInSpaceAndTime)
{
  // phi(x) = 2 x + 1, donor center x=0, face x=0.5, u=0.25, dt=0.4.
  // The time-centered departure point is x=0.45, so phi_face=1.9.
  EXPECT_NEAR(NS::CLSVOF::spaceTimeFaceValue(1.0, 2.0, 0.5, 0.25, 0.4), 1.9, 1e-14);
}
