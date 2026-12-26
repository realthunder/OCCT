// Created on: 1993-06-15
// Created by: Didier PIFFAULT
// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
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

#include <BRepMesh_CircleTool.hxx>
#include <BRepMesh_GeomTool.hxx>
#include <gp_Circ2d.hxx>
#include <Precision.hxx>
#include <BRepMesh_Circle.hxx>
#include <BRepMesh_CircleInspector.hxx>

#include <vector>

// The share of the face the box of a circle has at least to be a large one
static constexpr double THE_LARGE_CIRCLE = 1. / 16.;

//=================================================================================================

BRepMesh_CircleTool::BRepMesh_CircleTool(const occ::handle<NCollection_IncAllocator>& theAllocator)
    : myTolerance(Precision::PConfusion()),
      myAllocator(theAllocator),
      myCellFilter(10.0, theAllocator),
      mySelector(myTolerance, 64, theAllocator)
{
}

//=================================================================================================

BRepMesh_CircleTool::BRepMesh_CircleTool(const int theReservedSize,
                                         const occ::handle<NCollection_IncAllocator>& theAllocator)
    : myTolerance(Precision::PConfusion()),
      myAllocator(theAllocator),
      myCellFilter(10.0, theAllocator),
      mySelector(myTolerance, std::max(theReservedSize, 64), theAllocator)
{
}

//=================================================================================================

void BRepMesh_CircleTool::bind(const int theIndex, const gp_XY& theLocation, const double theRadius)
{
  bind(theIndex, theLocation, theRadius, true);
}

//=================================================================================================

void BRepMesh_CircleTool::bind(const int    theIndex,
                               const gp_XY& theLocation,
                               const double theRadius,
                               const bool   isOrdered)
{
  BRepMesh_Circle aCirle(theLocation, theRadius);

  // compute coords
  double aMaxX = std::min(theLocation.X() + theRadius, myFaceMax.X());
  double aMinX = std::max(theLocation.X() - theRadius, myFaceMin.X());
  double aMaxY = std::min(theLocation.Y() + theRadius, myFaceMax.Y());
  double aMinY = std::max(theLocation.Y() - theRadius, myFaceMin.Y());

  gp_XY aMinPnt(aMinX, aMinY);
  gp_XY aMaxPnt(aMaxX, aMaxY);

  // A circle over a good part of the face is put into one cell of its own kind,
  // which Select() looks at for every point, and not into every cell it covers:
  // those of the thin triangles between the points of a hole's edge reach over
  // the whole face, and of a plate with 400 holes of 180 points they took 95 %
  // of 4.8 GB. Select() puts the two lists together in the order of the
  // indices, so the index has to be greater than all before it.
  const gp_XY aFace = myFaceMax - myFaceMin;
  if (isOrdered && theIndex >= mySelector.Circles().Length()
      && (aMaxX - aMinX) * (aMaxY - aMinY) >= THE_LARGE_CIRCLE * aFace.X() * aFace.Y()
      && aFace.X() > 0. && aFace.Y() > 0.)
  {
    myCellFilter.Add(theIndex, largeCirclesCell());
  }
  else
  {
    myCellFilter.Add(theIndex, aMinPnt, aMaxPnt);
  }
  mySelector.Bind(theIndex, aCirle);
}

//=================================================================================================

void BRepMesh_CircleTool::Bind(const int theIndex, const gp_Circ2d& theCircle)
{
  gp_XY  aCoord  = theCircle.Location().Coord();
  double aRadius = theCircle.Radius();
  bind(theIndex, aCoord, aRadius);
}

//=================================================================================================

bool BRepMesh_CircleTool::MakeCircle(const gp_XY& thePoint1,
                                     const gp_XY& thePoint2,
                                     const gp_XY& thePoint3,
                                     gp_XY&       theLocation,
                                     double&      theRadius)
{
  static const double aPrecision   = Precision::PConfusion();
  static const double aSqPrecision = aPrecision * aPrecision;

  gp_XY aLink1(
    const_cast<gp_XY&>(thePoint3).ChangeCoord(1) - const_cast<gp_XY&>(thePoint2).ChangeCoord(1),
    const_cast<gp_XY&>(thePoint2).ChangeCoord(2) - const_cast<gp_XY&>(thePoint3).ChangeCoord(2));
  if (aLink1.SquareModulus() < aSqPrecision)
  {
    return false;
  }

  gp_XY aLink2(
    const_cast<gp_XY&>(thePoint1).ChangeCoord(1) - const_cast<gp_XY&>(thePoint3).ChangeCoord(1),
    const_cast<gp_XY&>(thePoint3).ChangeCoord(2) - const_cast<gp_XY&>(thePoint1).ChangeCoord(2));
  if (aLink2.SquareModulus() < aSqPrecision)
  {
    return false;
  }

  gp_XY aLink3(
    const_cast<gp_XY&>(thePoint2).ChangeCoord(1) - const_cast<gp_XY&>(thePoint1).ChangeCoord(1),
    const_cast<gp_XY&>(thePoint1).ChangeCoord(2) - const_cast<gp_XY&>(thePoint2).ChangeCoord(2));
  if (aLink3.SquareModulus() < aSqPrecision)
  {
    return false;
  }

  const double aD = 2
                    * (const_cast<gp_XY&>(thePoint1).ChangeCoord(1) * aLink1.Y()
                       + const_cast<gp_XY&>(thePoint2).ChangeCoord(1) * aLink2.Y()
                       + const_cast<gp_XY&>(thePoint3).ChangeCoord(1) * aLink3.Y());

  if (std::abs(aD) < gp::Resolution())
  {
    return false;
  }

  const double aInvD   = 1. / aD;
  const double aSqMod1 = thePoint1.SquareModulus();
  const double aSqMod2 = thePoint2.SquareModulus();
  const double aSqMod3 = thePoint3.SquareModulus();
  theLocation.ChangeCoord(1) =
    (aSqMod1 * aLink1.Y() + aSqMod2 * aLink2.Y() + aSqMod3 * aLink3.Y()) * aInvD;

  theLocation.ChangeCoord(2) =
    (aSqMod1 * aLink1.X() + aSqMod2 * aLink2.X() + aSqMod3 * aLink3.X()) * aInvD;

  theRadius = std::sqrt(std::max(std::max((thePoint1 - theLocation).SquareModulus(),
                                          (thePoint2 - theLocation).SquareModulus()),
                                 (thePoint3 - theLocation).SquareModulus()))
              + 2 * RealEpsilon();

  return true;
}

//=================================================================================================

bool BRepMesh_CircleTool::Bind(const int    theIndex,
                               const gp_XY& thePoint1,
                               const gp_XY& thePoint2,
                               const gp_XY& thePoint3)
{
  gp_XY  aLocation;
  double aRadius;
  if (!MakeCircle(thePoint1, thePoint2, thePoint3, aLocation, aRadius))
  {
    return false;
  }

  bind(theIndex, aLocation, aRadius);
  return true;
}

//=================================================================================================

bool BRepMesh_CircleTool::BindUnordered(const int    theIndex,
                                        const gp_XY& thePoint1,
                                        const gp_XY& thePoint2,
                                        const gp_XY& thePoint3)
{
  gp_XY  aLocation;
  double aRadius;
  if (!MakeCircle(thePoint1, thePoint2, thePoint3, aLocation, aRadius))
  {
    return false;
  }

  bind(theIndex, aLocation, aRadius, false);
  return true;
}

//=================================================================================================

void BRepMesh_CircleTool::Delete(const int theIndex)
{
  BRepMesh_Circle& aCircle = mySelector.Circle(theIndex);
  if (aCircle.Radius() > 0.)
  {
    aCircle.SetRadius(-1);
  }
}

//=================================================================================================

IMeshData::ListOfInteger& BRepMesh_CircleTool::Select(const gp_XY& thePoint)
{
  mySelector.SetPoint(thePoint);
  myCellFilter.Inspect(largeCirclesCell(), mySelector);
  IMeshData::ListOfInteger& aShot    = mySelector.GetShotCircles();
  const int                 aNbLarge = aShot.Extent();
  myCellFilter.Inspect(thePoint, mySelector);
  if (aNbLarge == 0 || aShot.Extent() == aNbLarge)
  {
    return aShot;
  }

  // The last bound first, as in a cell: a large one is older than a small one
  // only if its index is less.
  std::vector<int> aLarge, aSmall;
  aLarge.reserve(aNbLarge);
  aSmall.reserve(aShot.Extent() - aNbLarge);
  for (IMeshData::ListOfInteger::Iterator anIt(aShot); anIt.More(); anIt.Next())
  {
    (static_cast<int>(aLarge.size()) < aNbLarge ? aLarge : aSmall).push_back(anIt.Value());
  }
  std::size_t aL = 0, aS = 0;
  for (IMeshData::ListOfInteger::Iterator anIt(aShot); anIt.More(); anIt.Next())
  {
    const bool isLarge = aS == aSmall.size() || (aL < aLarge.size() && aLarge[aL] > aSmall[aS]);
    anIt.ChangeValue() = isLarge ? aLarge[aL++] : aSmall[aS++];
  }
  return aShot;
}

//=================================================================================================

gp_XY BRepMesh_CircleTool::largeCirclesCell() const
{
  return myFaceMax + (myFaceMax - myFaceMin) * 10.;
}

//=================================================================================================

void BRepMesh_CircleTool::MocBind(const int theIndex)
{
  BRepMesh_Circle aNullCir(gp::Origin2d().Coord(), -1.);
  mySelector.Bind(theIndex, aNullCir);
}
