// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include <gtest/gtest.h>

#include <BRepMesh_CircleTool.hxx>
#include <Precision.hxx>
#include <gp_XY.hxx>

#include <cmath>
#include <cstdlib>
#include <ctime>
#include <random>
#include <vector>

namespace
{
// Returns true if thePoint lies on the circle defined by theCenter and theRadius.
bool isOnCircle(const gp_XY& thePoint, const gp_XY& theCenter, const double theRadius)
{
  static const double aSqPrec = Precision::PConfusion() * Precision::PConfusion();
  const gp_XY         aDiff   = thePoint - theCenter;
  return aDiff.SquareModulus() - theRadius * theRadius < aSqPrec;
}
} // namespace

// OCC24923: BRepMesh_CircleTool produces bad circles
// For a large set of random non-degenerate triangles, every circumscribed circle
// computed by BRepMesh_CircleTool::MakeCircle must pass through all three input points.
TEST(BRepMesh_CircleTool_Test, OCC24923_CircumCirclePassesThroughAllVertices)
{
  srand(42);

  static const double aSqPrec  = Precision::PConfusion() * Precision::PConfusion();
  const double        aMinArea = 5.0 * M_PI / 180.0; // same threshold as the original command
  const int           aNbTests = 100000;

  int aNbFailed = 0;
  int i         = 0;
  while (i < aNbTests)
  {
    gp_XY p[3];
    for (int j = 0; j < 3; ++j)
    {
      p[j].SetCoord(static_cast<double>(rand()) / RAND_MAX, static_cast<double>(rand()) / RAND_MAX);
    }

    // Skip degenerate (nearly collinear) triangles - retry like the original.
    const gp_XY aV1 = p[1] - p[0];
    const gp_XY aV2 = p[2] - p[0];
    if (aV1.SquareModulus() <= aSqPrec || aV2.SquareModulus() <= aSqPrec || (aV1 ^ aV2) <= aMinArea)
    {
      continue;
    }

    ++i;

    gp_XY  aCenter;
    double aRadius = 0.0;
    if (!BRepMesh_CircleTool::MakeCircle(p[0], p[1], p[2], aCenter, aRadius))
    {
      continue;
    }

    if (!isOnCircle(p[0], aCenter, aRadius) || !isOnCircle(p[1], aCenter, aRadius)
        || !isOnCircle(p[2], aCenter, aRadius))
    {
      ++aNbFailed;
    }
  }

  // Allow at most 1% failure rate (same threshold as the original Draw test).
  const double aFailRate = static_cast<double>(aNbFailed) / static_cast<double>(aNbTests);
  EXPECT_LE(aFailRate, 0.01) << "Too many bad circumscribed circles: " << aNbFailed << " / "
                             << aNbTests;
}

// The circles a point is in come the last bound first, those over a good part
// of the face, which are kept once, among those that are put into the cells
// they cover, and a deleted one does not come. The triangles of a mesh, and
// their order, are made of that.
TEST(BRepMesh_CircleTool_Test, Select_LastBoundFirst_LargeCirclesAmongSmall)
{
  std::mt19937                           aGen(42);
  std::uniform_real_distribution<double> aUnit(0., 1.);

  BRepMesh_CircleTool aTool(new NCollection_IncAllocator);
  aTool.SetMinMaxSize(gp_XY(0., 0.), gp_XY(1., 1.));
  aTool.SetCellSize(0.05, 0.05);

  struct Circle
  {
    gp_XY  Center;
    double Radius;
    bool   IsAlive;
  };

  std::vector<Circle> aCircles(1, {gp_XY(), 0., false}); // indices from 1
  int                 aNbShot = 0, aNbLarge = 0;
  for (int aStep = 0; aStep < 3000; ++aStep)
  {
    // a triangle, small or thin and with a circle over the whole face
    const gp_XY aP(aUnit(aGen), aUnit(aGen));
    const bool  isThin = aStep % 3 == 0;
    const gp_XY aD1(0.02, isThin ? 0.0001 : 0.001), aD2(0.04, isThin ? 0. : 0.03);
    Circle      aCircle{gp_XY(), 0., true};
    ASSERT_TRUE(
      BRepMesh_CircleTool::MakeCircle(aP, aP + aD1, aP + aD2, aCircle.Center, aCircle.Radius));
    // the first of them as a mesh that is there already brings them
    const int anIndex = static_cast<int>(aCircles.size());
    ASSERT_TRUE(aStep < 100 ? aTool.BindUnordered(anIndex, aP, aP + aD1, aP + aD2)
                            : aTool.Bind(anIndex, aP, aP + aD1, aP + aD2));
    aCircles.push_back(aCircle);
    aNbLarge += aCircle.Radius > 0.5;

    if (aStep % 2 == 0) // half of them go again
    {
      const int aGone = 1 + static_cast<int>(aUnit(aGen) * (aCircles.size() - 1));
      aTool.Delete(aGone);
      aCircles[aGone].IsAlive = false;
    }

    const gp_XY      aPoint(aUnit(aGen), aUnit(aGen));
    std::vector<int> aWant, aGot;
    for (int i = anIndex; i > 0; --i)
    {
      const double aDist = (aPoint - aCircles[i].Center).Modulus();
      if (aCircles[i].IsAlive && aDist <= aCircles[i].Radius)
      {
        aWant.push_back(i);
      }
    }
    for (IMeshData::ListOfInteger::Iterator anIt(aTool.Select(aPoint)); anIt.More(); anIt.Next())
    {
      aGot.push_back(anIt.Value());
    }
    ASSERT_EQ(aGot, aWant) << "at step " << aStep;
    aNbShot += static_cast<int>(aGot.size());
  }
  EXPECT_GT(aNbLarge, 500);
  EXPECT_GT(aNbShot, 100000);
}
