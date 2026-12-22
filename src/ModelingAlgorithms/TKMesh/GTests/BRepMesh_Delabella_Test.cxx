// Copyright (c) 2026 Zheng, Lei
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

// Delabella itself, to call it without the kernel round it: TKMesh does not
// export it. It comes first, with the header its interface needs.
#include <cstdio>

#include "../BRepMesh/delabella.cpp"

#include "../BRepMesh/delabella_sign.pxx"

#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepMesh_DelabellaBaseMeshAlgo.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRep_Tool.hxx>
#include <IMeshTools_Parameters.hxx>
#include <Poly_PolygonOnTriangulation.hxx>
#include <Poly_Triangulation.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

using delabella_sign::Point;

namespace
{
int signOf(const int64_t theV)
{
  return theV > 0 ? 1 : (theV < 0 ? -1 : 0);
}

struct Hole
{
  double x, y, r;
};

//! A plate theW by theH in XY with round holes, a corner of it at (0, 0) and the
//! origin of its plane, so of the points' coordinates, in the middle.
TopoDS_Face makePlate(const double theW, const double theH, const std::vector<Hole>& theHoles)
{
  BRepBuilderAPI_MakePolygon aRim(gp_Pnt(0, 0, 0), gp_Pnt(theW, 0, 0), gp_Pnt(theW, theH, 0));
  aRim.Add(gp_Pnt(0, theH, 0));
  aRim.Close();
  BRepBuilderAPI_MakeFace aFace(gp_Pln(gp_Pnt(0.5 * theW, 0.5 * theH, 0), gp::DZ()), aRim.Wire());
  for (const Hole& aHole : theHoles)
  {
    const gp_Circ aCirc(gp_Ax2(gp_Pnt(aHole.x, aHole.y, 0), gp::DZ()), aHole.r);
    TopoDS_Wire   aWire = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(aCirc).Edge()).Wire();
    aWire.Reverse();
    aFace.Add(aWire);
  }
  return aFace.Face();
}

//! theNb holes of radius theR, theCols in a row, their centres theP apart.
std::vector<Hole> makeGrid(const int theNb, const int theCols, const double theP, const double theR)
{
  std::vector<Hole> aHoles;
  for (int i = 0; i < theNb; ++i)
  {
    aHoles.push_back({theP * (i % theCols + 1), theP * (i / theCols + 1), theR});
  }
  return aHoles;
}

//! Meshes the face by Delabella, and compares the area of its triangles with
//! the area inside its own discretized boundary.
void checkArea(const TopoDS_Face& theFace, const double theDeflection, const double theAngleDeg)
{
  IMeshTools_Parameters aParams;
  aParams.Deflection = theDeflection;
  aParams.Angle      = theAngleDeg * M_PI / 180.0;
  aParams.MeshAlgo   = IMeshTools_MeshAlgoType_Delabella;
  BRepMesh_IncrementalMesh aMesher(theFace, aParams);

  TopLoc_Location                       aLoc;
  const occ::handle<Poly_Triangulation> aTris = BRep_Tool::Triangulation(theFace, aLoc);
  ASSERT_FALSE(aTris.IsNull());

  double aCovered = 0.0;
  for (int i = 1; i <= aTris->NbTriangles(); ++i)
  {
    int aN1, aN2, aN3;
    aTris->Triangle(i).Get(aN1, aN2, aN3);
    const gp_Pnt aP = aTris->Node(aN1), aQ = aTris->Node(aN2), aR = aTris->Node(aN3);
    aCovered += 0.5
                * std::fabs((aQ.X() - aP.X()) * (aR.Y() - aP.Y())
                            - (aQ.Y() - aP.Y()) * (aR.X() - aP.X()));
  }

  double aBounded = 0.0;
  for (TopExp_Explorer anExp(theFace, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge&                             anEdge = TopoDS::Edge(anExp.Current());
    const occ::handle<Poly_PolygonOnTriangulation> aPoly =
      BRep_Tool::PolygonOnTriangulation(anEdge, aTris, aLoc);
    ASSERT_FALSE(aPoly.IsNull());
    const double aSign = anEdge.Orientation() == TopAbs_REVERSED ? -0.5 : 0.5;
    for (int i = 1; i < aPoly->NbNodes(); ++i)
    {
      const gp_Pnt aP = aTris->Node(aPoly->Node(i)), aQ = aTris->Node(aPoly->Node(i + 1));
      aBounded += aSign * (aP.X() * aQ.Y() - aP.Y() * aQ.X());
    }
  }
  EXPECT_NEAR(aCovered, std::fabs(aBounded), 1e-9 * std::fabs(aBounded));
}
} // namespace

// The signs rely on strict double arithmetic: a build that reorders sums, keeps
// them in more than double, or has an fma() rounding twice, fails here.
TEST(BRepMesh_DelabellaTest, ArithmeticIsExact)
{
  EXPECT_TRUE(delabella_sign::IsArithmeticExact());
  EXPECT_EQ(BRepMesh_Delabella_ExactSigns(), 1);
}

// Points of a small grid, where a great many are on a line or on a circle: the
// signs against the same polynomials in 64-bit integers.
TEST(BRepMesh_DelabellaTest, SignsAreThoseOfIntegers)
{
  std::mt19937 aGen(798);
  int          aNbOnLine = 0, aNbOnCircle = 0;
  for (const int aSize : {4, 12, 4000})
  {
    std::uniform_int_distribution<int> aDist(-aSize, aSize);
    for (int i = 0; i < 100000; ++i)
    {
      int64_t aX[4], aY[4];
      Point   aP[4];
      for (int k = 0; k < 4; ++k)
      {
        aX[k] = aDist(aGen);
        aY[k] = aDist(aGen);
        aP[k] = {std::ldexp(double(aX[k]), -13), std::ldexp(double(aY[k]), -13)};
      }
      const int64_t aBx = aX[1] - aX[0], aBy = aY[1] - aY[0];
      const int64_t aCx = aX[2] - aX[0], aCy = aY[2] - aY[0];
      const int64_t aDx = aX[3] - aX[0], aDy = aY[3] - aY[0];
      const auto    aLift = [&](const int k) { return aX[k] * aX[k] + aY[k] * aY[k]; };
      const int64_t aBz = aLift(1) - aLift(0), aCz = aLift(2) - aLift(0), aDz = aLift(3) - aLift(0);
      const int64_t aTurn = aBx * aCy - aBy * aCx;
      const int64_t aSide =
        (aBy * aCz - aBz * aCy) * aDx + (aBz * aCx - aBx * aCz) * aDy + aTurn * aDz;
      ASSERT_EQ(delabella_sign::Turn(aP[0], aP[1], aP[2]), signOf(aTurn));
      ASSERT_EQ(delabella_sign::Side(aP[0], aP[1], aP[2], aP[3]), signOf(aSide));
      ASSERT_EQ(delabella_sign::Farther(aP[0], aP[1]), signOf(aLift(0) - aLift(1)));
      aNbOnLine += aTurn == 0;
      aNbOnCircle += aTurn != 0 && aSide == 0;
    }
  }
  EXPECT_GT(aNbOnLine, 1000);
  EXPECT_GT(aNbOnCircle, 1000);
}

// Points on a circle to the last bit: exchanging two of them changes the sign
// and nothing else, whichever two. Rounded sums contradict themselves here.
TEST(BRepMesh_DelabellaTest, SignsAgreeWithEachOther)
{
  std::mt19937                       aGen(799);
  std::uniform_int_distribution<int> aDist(0, 359);
  for (int i = 0; i < 100000; ++i)
  {
    Point aP[4];
    for (Point& aPnt : aP)
    {
      const double anAngle = aDist(aGen) * M_PI / 180.0;
      aPnt = {0.13 + 0.07 * std::cos(anAngle), -0.21 + 0.07 * std::sin(anAngle)};
    }
    const int aSide = delabella_sign::Side(aP[0], aP[1], aP[2], aP[3]);
    ASSERT_EQ(delabella_sign::Side(aP[1], aP[0], aP[2], aP[3]), -aSide);
    ASSERT_EQ(delabella_sign::Side(aP[1], aP[2], aP[0], aP[3]), aSide);
    ASSERT_EQ(delabella_sign::Side(aP[3], aP[1], aP[2], aP[0]), -aSide);
    ASSERT_EQ(delabella_sign::Side(aP[0], aP[1], aP[3], aP[2]), -aSide);
  }
}

TEST(BRepMesh_DelabellaTest, RangeIsFiniteAndBounded)
{
  EXPECT_TRUE(delabella_sign::IsInRange(0.0));
  EXPECT_TRUE(delabella_sign::IsInRange(-0.5));
  EXPECT_TRUE(delabella_sign::IsInRange(std::ldexp(1.0, -54)));
  EXPECT_FALSE(delabella_sign::IsInRange(std::numeric_limits<double>::infinity()));
  EXPECT_FALSE(delabella_sign::IsInRange(std::numeric_limits<double>::quiet_NaN()));
  EXPECT_FALSE(delabella_sign::IsInRange(1e-300));
  EXPECT_FALSE(delabella_sign::IsInRange(1e300));
}

// Plates whose holes came out filled where long double is no more than double
// (MSVC): 3277.34 for 3249.21, a whole hole, of the first.
TEST(BRepMesh_DelabellaTest, PlatesOfHolesKeepTheirHoles)
{
  checkArea(makePlate(6 * 10.29, 6 * 10.29, makeGrid(20, 5, 10.29, 3.0)), 0.5, 20.0);
  checkArea(makePlate(6 * 10.3, 6 * 10.3, makeGrid(20, 5, 10.3, 3.0)), 0.5, 20.0);
  for (int i = 0; i < 40; ++i)
  {
    const double aP = 10.0 + 0.01 * i;
    checkArea(makePlate(14 * aP, 14 * aP, makeGrid(150, 13, aP, 3.0)), 0.5, 20.0);
    checkArea(makePlate(14 * aP, 14 * aP, makeGrid(150, 13, aP, 3.0)), 0.5, 28.65);
  }
}

// Four holes at no regular places. Where long double is no more than double the
// next point saw no face of the hull, and the search for one ran off the front
// of the array: the program ended.
TEST(BRepMesh_DelabellaTest, NoFaceSeenEndsNothing)
{
  const std::vector<Hole> aHoles = {{23.940773677291023, 27.875291776168226, 3.526853113194286},
                                    {51.944977783439114, 25.702598084152868, 3.316346809416744},
                                    {30.28807989795355, 48.61576043534775, 4.926546140123725},
                                    {51.24114697949248, 53.96068053559249, 3.5346241887152168}};
  checkArea(makePlate(76.19999999999999, 76.19999999999999, aHoles), 0.25399999999999995, 28.65);
}

// Points that are all on one circle, which BRepMesh never gives: it adds the
// corners of a box round them. The last of them was left in the contour it was
// to be the top over, and the program ended.
TEST(BRepMesh_DelabellaTest, PointsAllOnOneCircle)
{
  // a square; and the twelve points of whole coordinates at 5 from the origin
  const std::vector<std::vector<double>> aSets = {
    {-0.25, -0.25, 0.25, -0.25, 0.25, 0.25, -0.25, 0.25},
    {3, 4, 4, 3, 5, 0, 0, 5, -3, 4, -4, 3, 3, -4, 4, -3, -3, -4, -4, -3, -5, 0, 0, -5}};
  const std::vector<double> anAreas = {0.25, 74.0};
  for (size_t aSet = 0; aSet < aSets.size(); ++aSet)
  {
    const std::vector<double>& aXY = aSets[aSet];
    const int                  aNb = static_cast<int>(aXY.size() / 2);
    IDelaBella*                aDelabella = IDelaBella::Create();
    ASSERT_EQ(aDelabella->Triangulate(aNb, &aXY[0], &aXY[1], 2 * sizeof(double)), 3 * (aNb - 2));

    int    aNbTris = 0;
    double anArea  = 0.0;
    for (const DelaBella_Triangle* aTri = aDelabella->GetFirstDelaunayTriangle(); aTri != nullptr;
         aTri                           = aTri->next)
    {
      const DelaBella_Vertex *aP = aTri->v[0], *aQ = aTri->v[1], *aR = aTri->v[2];
      anArea +=
        0.5 * std::fabs((aQ->x - aP->x) * (aR->y - aP->y) - (aQ->y - aP->y) * (aR->x - aP->x));
      ++aNbTris;
    }
    aDelabella->Destroy();
    EXPECT_EQ(aNbTris, aNb - 2);
    EXPECT_DOUBLE_EQ(anArea, anAreas[aSet]);
  }
}
