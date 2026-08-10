//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details

#include "gtest/gtest.h"

#include "PLICGeometry.h"

#include <cmath>

namespace
{
const std::vector<libMesh::Point> unit_square = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
}

TEST(TestPLICGeometry, ClipsPositiveHalfSpace)
{
  const libMesh::RealVectorValue normal(1.0, 0.0, 0.0);
  const auto clipped = NS::PLIC::clipPositiveHalfSpace(normal, 0.25, unit_square);

  EXPECT_EQ(clipped.size(), std::size_t{4});
  EXPECT_NEAR(NS::PLIC::polygonArea(clipped), 0.75, 1e-14);
  EXPECT_NEAR(NS::PLIC::positiveFraction(normal, 0.25, unit_square), 0.75, 1e-14);
}

TEST(TestPLICGeometry, RecoversPlaneOffset)
{
  const libMesh::Real inverse_root_two = 1.0 / std::sqrt(2.0);
  const libMesh::RealVectorValue normal(inverse_root_two, inverse_root_two, 0.0);

  const auto offset = NS::PLIC::planeOffset(normal, 0.5, unit_square, 80);
  EXPECT_NEAR(offset, inverse_root_two, 1e-14);
  EXPECT_NEAR(NS::PLIC::positiveFraction(normal, offset, unit_square), 0.5, 1e-14);
}

TEST(TestPLICGeometry, ClipsSweptFaceRegion)
{
  const libMesh::Point face_first(1.0, 0.0);
  const libMesh::Point face_second(1.0, 1.0);
  const libMesh::RealVectorValue displacement(0.2, 0.0, 0.0);
  const auto swept = NS::PLIC::sweptFacePolygon(face_first, face_second, displacement);

  EXPECT_NEAR(NS::PLIC::polygonArea(swept), 0.2, 1e-14);
  EXPECT_NEAR(
      NS::PLIC::sweptPositiveArea(
          face_first, face_second, displacement, libMesh::RealVectorValue(1.0, 0.0, 0.0), 0.9),
      0.1,
      1e-14);
  EXPECT_NEAR(
      NS::PLIC::sweptPositiveArea(
          face_first, face_second, displacement, libMesh::RealVectorValue(0.0, 1.0, 0.0), 0.25),
      0.15,
      1e-14);
}
