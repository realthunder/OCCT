// Copyright (c) 1995-1999 Matra Datavision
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

#include <BndLib.hxx>

#include <Bnd_Box.hxx>
#include <Bnd_Box2d.hxx>
#include <ElCLib.hxx>
#include <gp_Circ.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Elips.hxx>
#include <gp_Elips2d.hxx>
#include <gp_Hypr.hxx>
#include <gp_Hypr2d.hxx>
#include <gp_Lin.hxx>
#include <gp_Lin2d.hxx>
#include <gp_Parab.hxx>
#include <gp_Parab2d.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_XY.hxx>
#include <gp_XYZ.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <ElSLib.hxx>

#include <cmath>

static int ComputeBox(const gp_Hypr& aHypr, const double aT1, const double aT2, Bnd_Box& aBox);

namespace
{
//! Cosine of M_PI/8 (22.5 degrees) - used for 8-point polygon approximation.
constexpr double THE_COS_PI8 = 0.92387953251128674;

//! Cosine (and sine) of M_PI/4 (45 degrees) - used for diagonal points.
constexpr double THE_COS_PI4 = 0.70710678118654746;

//! Compute method
template <class PointType, class BndBoxType>
void Compute(const double     theP1,
             const double     theP2,
             const double     theRa,
             const double     theRb,
             const PointType& theXd,
             const PointType& theYd,
             const PointType& theO,
             BndBoxType&      theB)
{
  double aTeta1;
  double aTeta2;
  if (theP2 < theP1)
  {
    aTeta1 = theP2;
    aTeta2 = theP1;
  }
  else
  {
    aTeta1 = theP1;
    aTeta2 = theP2;
  }

  double aDelta = std::abs(aTeta2 - aTeta1);
  if (aDelta > 2. * M_PI)
  {
    aTeta1 = 0.;
    aTeta2 = 2. * M_PI;
  }
  else
  {
    // Normalize aTeta1 to [0, 2*PI) range
    aTeta1 = std::fmod(aTeta1, 2. * M_PI);
    if (aTeta1 < 0.)
    {
      aTeta1 += 2. * M_PI;
    }
    aTeta2 = aTeta1 + aDelta;
  }

  // One places already both ends
  double aCn1, aSn1, aCn2, aSn2;
  aCn1 = std::cos(aTeta1);
  aSn1 = std::sin(aTeta1);
  aCn2 = std::cos(aTeta2);
  aSn2 = std::sin(aTeta2);
  theB.Add(PointType(theO.Coord() + theRa * aCn1 * theXd.Coord() + theRb * aSn1 * theYd.Coord()));
  theB.Add(PointType(theO.Coord() + theRa * aCn2 * theXd.Coord() + theRb * aSn2 * theYd.Coord()));

  double aRam, aRbm;
  if (aDelta > M_PI / 8.)
  {
    // Main radiuses to take into account only 8 points (/cos(Pi/8.))
    aRam = theRa / THE_COS_PI8;
    aRbm = theRb / THE_COS_PI8;
  }
  else
  {
    // Main radiuses to take into account the arrow
    double aTc = std::cos(aDelta / 2);
    aRam       = theRa / aTc;
    aRbm       = theRb / aTc;
  }
  theB.Add(PointType(theO.Coord() + aRam * aCn1 * theXd.Coord() + aRbm * aSn1 * theYd.Coord()));
  theB.Add(PointType(theO.Coord() + aRam * aCn2 * theXd.Coord() + aRbm * aSn2 * theYd.Coord()));

  // X and Y multipliers for 8 polygon points at 45-degree intervals (0, 45, 90, ..., 315 degrees).
  // Point i corresponds to angle i * 45 degrees.
  constexpr double aXMult[8] =
    {1., THE_COS_PI4, 0., -THE_COS_PI4, -1., -THE_COS_PI4, 0., THE_COS_PI4};
  constexpr double aYMult[8] =
    {0., THE_COS_PI4, 1., THE_COS_PI4, 0., -THE_COS_PI4, -1., -THE_COS_PI4};

  // Lambda to add polygon point by index (0-7).
  const auto addPoint = [&](int theIdx) {
    theB.Add(PointType(theO.Coord() + aRam * aXMult[theIdx] * theXd.Coord()
                       + aRbm * aYMult[theIdx] * theYd.Coord()));
  };

  int aDeb = static_cast<int>(aTeta1 / (M_PI / 4.));
  int aFin = static_cast<int>(aTeta2 / (M_PI / 4.));
  aDeb++;

  if (aDeb > aFin)
  {
    return;
  }

  // Add polygon points from aDeb to aFin, wrapping around using modulo 8.
  for (int i = aDeb; i <= aFin; ++i)
  {
    addPoint(i % 8);
  }
}
} // end namespace

static void OpenMin(const gp_Dir& V, Bnd_Box& B)
{
  // OpenMin opens the box in the direction of decreasing parameter.
  // For a line P(t) = Origin + t*V, as t -> -Inf:
  //   - If V.X() > 0, x-coordinate -> -Inf, so open Xmin
  //   - If V.X() < 0, x-coordinate -> +Inf, so open Xmax
  if (V.IsParallel(gp::DX(), Precision::Angular()))
  {
    if (V.X() > 0.)
    {
      B.OpenXmin();
    }
    else
    {
      B.OpenXmax();
    }
  }
  else if (V.IsParallel(gp::DY(), Precision::Angular()))
  {
    if (V.Y() > 0.)
    {
      B.OpenYmin();
    }
    else
    {
      B.OpenYmax();
    }
  }
  else if (V.IsParallel(gp::DZ(), Precision::Angular()))
  {
    if (V.Z() > 0.)
    {
      B.OpenZmin();
    }
    else
    {
      B.OpenZmax();
    }
  }
  else
  {
    B.OpenXmin();
    B.OpenYmin();
    B.OpenZmin();
  }
}

static void OpenMax(const gp_Dir& V, Bnd_Box& B)
{
  // OpenMax opens the box in the direction of increasing parameter.
  // For a line P(t) = Origin + t*V, as t -> +Inf:
  //   - If V.X() > 0, x-coordinate -> +Inf, so open Xmax
  //   - If V.X() < 0, x-coordinate -> -Inf, so open Xmin
  if (V.IsParallel(gp::DX(), Precision::Angular()))
  {
    if (V.X() > 0.)
    {
      B.OpenXmax();
    }
    else
    {
      B.OpenXmin();
    }
  }
  else if (V.IsParallel(gp::DY(), Precision::Angular()))
  {
    if (V.Y() > 0.)
    {
      B.OpenYmax();
    }
    else
    {
      B.OpenYmin();
    }
  }
  else if (V.IsParallel(gp::DZ(), Precision::Angular()))
  {
    if (V.Z() > 0.)
    {
      B.OpenZmax();
    }
    else
    {
      B.OpenZmin();
    }
  }
  else
  {
    B.OpenXmax();
    B.OpenYmax();
    B.OpenZmax();
  }
}

static void OpenMinMax(const gp_Dir& V, Bnd_Box& B)
{
  if (V.IsParallel(gp::DX(), Precision::Angular()))
  {
    B.OpenXmax();
    B.OpenXmin();
  }
  else if (V.IsParallel(gp::DY(), Precision::Angular()))
  {
    B.OpenYmax();
    B.OpenYmin();
  }
  else if (V.IsParallel(gp::DZ(), Precision::Angular()))
  {
    B.OpenZmax();
    B.OpenZmin();
  }
  else
  {
    B.OpenXmin();
    B.OpenYmin();
    B.OpenZmin();
    B.OpenXmax();
    B.OpenYmax();
    B.OpenZmax();
  }
}

static void OpenMin(const gp_Dir2d& V, Bnd_Box2d& B)
{
  // OpenMin opens the box in the direction of decreasing parameter.
  // For a line P(t) = Origin + t*V, as t -> -Inf:
  //   - If V.X() > 0, x-coordinate -> -Inf, so open Xmin
  //   - If V.X() < 0, x-coordinate -> +Inf, so open Xmax
  if (V.IsParallel(gp::DX2d(), Precision::Angular()))
  {
    if (V.X() > 0.)
    {
      B.OpenXmin();
    }
    else
    {
      B.OpenXmax();
    }
  }
  else if (V.IsParallel(gp::DY2d(), Precision::Angular()))
  {
    if (V.Y() > 0.)
    {
      B.OpenYmin();
    }
    else
    {
      B.OpenYmax();
    }
  }
  else
  {
    B.OpenXmin();
    B.OpenYmin();
  }
}

static void OpenMax(const gp_Dir2d& V, Bnd_Box2d& B)
{
  // OpenMax opens the box in the direction of increasing parameter.
  // For a line P(t) = Origin + t*V, as t -> +Inf:
  //   - If V.X() > 0, x-coordinate -> +Inf, so open Xmax
  //   - If V.X() < 0, x-coordinate -> -Inf, so open Xmin
  if (V.IsParallel(gp::DX2d(), Precision::Angular()))
  {
    if (V.X() > 0.)
    {
      B.OpenXmax();
    }
    else
    {
      B.OpenXmin();
    }
  }
  else if (V.IsParallel(gp::DY2d(), Precision::Angular()))
  {
    if (V.Y() > 0.)
    {
      B.OpenYmax();
    }
    else
    {
      B.OpenYmin();
    }
  }
  else
  {
    B.OpenXmax();
    B.OpenYmax();
  }
}

static void OpenMinMax(const gp_Dir2d& V, Bnd_Box2d& B)
{
  if (V.IsParallel(gp::DX2d(), Precision::Angular()))
  {
    B.OpenXmax();
    B.OpenXmin();
  }
  else if (V.IsParallel(gp::DY2d(), Precision::Angular()))
  {
    B.OpenYmax();
    B.OpenYmin();
  }
  else
  {
    B.OpenXmin();
    B.OpenYmin();
    B.OpenXmax();
    B.OpenYmax();
  }
}

void BndLib::Add(const gp_Lin& L, const double P1, const double P2, const double Tol, Bnd_Box& B)
{

  if (Precision::IsNegativeInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      OpenMinMax(L.Direction(), B);
      B.Add(ElCLib::Value(0., L));
    }
    else
    {
      OpenMin(L.Direction(), B);
      B.Add(ElCLib::Value(P2, L));
    }
  }
  else if (Precision::IsPositiveInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      OpenMinMax(L.Direction(), B);
      B.Add(ElCLib::Value(0., L));
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else
    {
      OpenMax(L.Direction(), B);
      B.Add(ElCLib::Value(P2, L));
    }
  }
  else
  {
    B.Add(ElCLib::Value(P1, L));
    if (Precision::IsNegativeInfinite(P2))
    {
      OpenMin(L.Direction(), B);
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      OpenMax(L.Direction(), B);
    }
    else
    {
      B.Add(ElCLib::Value(P2, L));
    }
  }
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Lin2d& L,
                 const double    P1,
                 const double    P2,
                 const double    Tol,
                 Bnd_Box2d&      B)
{

  if (Precision::IsNegativeInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      OpenMinMax(L.Direction(), B);
      B.Add(ElCLib::Value(0., L));
    }
    else
    {
      OpenMin(L.Direction(), B);
      B.Add(ElCLib::Value(P2, L));
    }
  }
  else if (Precision::IsPositiveInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      OpenMinMax(L.Direction(), B);
      B.Add(ElCLib::Value(0., L));
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else
    {
      OpenMax(L.Direction(), B);
      B.Add(ElCLib::Value(P2, L));
    }
  }
  else
  {
    B.Add(ElCLib::Value(P1, L));
    if (Precision::IsNegativeInfinite(P2))
    {
      OpenMin(L.Direction(), B);
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      OpenMax(L.Direction(), B);
    }
    else
    {
      B.Add(ElCLib::Value(P2, L));
    }
  }
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Circ& C, const double Tol, Bnd_Box& B)
{
  double U1 = 0., U2 = 2. * M_PI;
  Add(C, U1, U2, Tol, B);
}

void BndLib::Add(const gp_Circ& C, const double U1, const double U2, const double Tol, Bnd_Box& B)
{
  double period = 2. * M_PI - Epsilon(2. * M_PI);

  double utrim1 = U1, utrim2 = U2;
  if (U2 - U1 > period)
  {
    utrim1 = 0.;
    utrim2 = 2. * M_PI;
  }
  else
  {
    double tol = Epsilon(1.);
    ElCLib::AdjustPeriodic(0., 2. * M_PI, tol, utrim1, utrim2);
  }
  double        R   = C.Radius();
  gp_XYZ        O   = C.Location().XYZ();
  gp_XYZ        Xd  = C.XAxis().Direction().XYZ();
  gp_XYZ        Yd  = C.YAxis().Direction().XYZ();
  const gp_Ax2& pos = C.Position();
  //
  double tt;
  double xmin, xmax, txmin, txmax;
  if (std::abs(Xd.X()) > gp::Resolution())
  {
    txmin = std::atan(Yd.X() / Xd.X());
    txmin = ElCLib::InPeriod(txmin, 0., 2. * M_PI);
  }
  else
  {
    txmin = M_PI / 2.;
  }
  txmax = txmin <= M_PI ? txmin + M_PI : txmin - M_PI;
  xmin  = R * std::cos(txmin) * Xd.X() + R * std::sin(txmin) * Yd.X() + O.X();
  xmax  = R * std::cos(txmax) * Xd.X() + R * std::sin(txmax) * Yd.X() + O.X();
  if (xmin > xmax)
  {
    tt    = xmin;
    xmin  = xmax;
    xmax  = tt;
    tt    = txmin;
    txmin = txmax;
    txmax = tt;
  }
  //
  double ymin, ymax, tymin, tymax;
  if (std::abs(Xd.Y()) > gp::Resolution())
  {
    tymin = std::atan(Yd.Y() / Xd.Y());
    tymin = ElCLib::InPeriod(tymin, 0., 2. * M_PI);
  }
  else
  {
    tymin = M_PI / 2.;
  }
  tymax = tymin <= M_PI ? tymin + M_PI : tymin - M_PI;
  ymin  = R * std::cos(tymin) * Xd.Y() + R * std::sin(tymin) * Yd.Y() + O.Y();
  ymax  = R * std::cos(tymax) * Xd.Y() + R * std::sin(tymax) * Yd.Y() + O.Y();
  if (ymin > ymax)
  {
    tt    = ymin;
    ymin  = ymax;
    ymax  = tt;
    tt    = tymin;
    tymin = tymax;
    tymax = tt;
  }
  //
  double zmin, zmax, tzmin, tzmax;
  if (std::abs(Xd.Z()) > gp::Resolution())
  {
    tzmin = std::atan(Yd.Z() / Xd.Z());
    tzmin = ElCLib::InPeriod(tzmin, 0., 2. * M_PI);
  }
  else
  {
    tzmin = M_PI / 2.;
  }
  tzmax = tzmin <= M_PI ? tzmin + M_PI : tzmin - M_PI;
  zmin  = R * std::cos(tzmin) * Xd.Z() + R * std::sin(tzmin) * Yd.Z() + O.Z();
  zmax  = R * std::cos(tzmax) * Xd.Z() + R * std::sin(tzmax) * Yd.Z() + O.Z();
  if (zmin > zmax)
  {
    tt    = zmin;
    zmin  = zmax;
    zmax  = tt;
    tt    = tzmin;
    tzmin = tzmax;
    tzmax = tt;
  }
  //
  if (utrim2 - utrim1 >= period)
  {
    B.Update(xmin, ymin, zmin, xmax, ymax, zmax);
  }
  else
  {
    gp_Pnt P = ElCLib::CircleValue(utrim1, pos, R);
    B.Add(P);
    P = ElCLib::CircleValue(utrim2, pos, R);
    B.Add(P);
    double Xmin, Ymin, Zmin, Xmax, Ymax, Zmax;
    B.FinitePart().Get(Xmin, Ymin, Zmin, Xmax, Ymax, Zmax);
    double gap = B.GetGap();
    Xmin += gap;
    Ymin += gap;
    Zmin += gap;
    Xmax -= gap;
    Ymax -= gap;
    Zmax -= gap;
    //
    txmin = ElCLib::InPeriod(txmin, utrim1, utrim1 + 2. * M_PI);
    if (txmin >= utrim1 && txmin <= utrim2)
    {
      Xmin = std::min(xmin, Xmin);
    }
    txmax = ElCLib::InPeriod(txmax, utrim1, utrim1 + 2. * M_PI);
    if (txmax >= utrim1 && txmax <= utrim2)
    {
      Xmax = std::max(xmax, Xmax);
    }
    //
    tymin = ElCLib::InPeriod(tymin, utrim1, utrim1 + 2. * M_PI);
    if (tymin >= utrim1 && tymin <= utrim2)
    {
      Ymin = std::min(ymin, Ymin);
    }
    tymax = ElCLib::InPeriod(tymax, utrim1, utrim1 + 2. * M_PI);
    if (tymax >= utrim1 && tymax <= utrim2)
    {
      Ymax = std::max(ymax, Ymax);
    }
    //
    tzmin = ElCLib::InPeriod(tzmin, utrim1, utrim1 + 2. * M_PI);
    if (tzmin >= utrim1 && tzmin <= utrim2)
    {
      Zmin = std::min(zmin, Zmin);
    }
    tzmax = ElCLib::InPeriod(tzmax, utrim1, utrim1 + 2. * M_PI);
    if (tzmax >= utrim1 && tzmax <= utrim2)
    {
      Zmax = std::max(zmax, Zmax);
    }
    //
    B.Update(Xmin, Ymin, Zmin, Xmax, Ymax, Zmax);
  }
  //
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Circ2d& C, const double Tol, Bnd_Box2d& B)
{

  double R  = C.Radius();
  gp_XY  O  = C.Location().XY();
  gp_XY  Xd = C.XAxis().Direction().XY();
  gp_XY  Yd = C.YAxis().Direction().XY();
  B.Add(gp_Pnt2d(O - R * Xd - R * Yd));
  B.Add(gp_Pnt2d(O - R * Xd + R * Yd));
  B.Add(gp_Pnt2d(O + R * Xd - R * Yd));
  B.Add(gp_Pnt2d(O + R * Xd + R * Yd));
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Circ2d& C,
                 const double     P1,
                 const double     P2,
                 const double     Tol,
                 Bnd_Box2d&       B)
{

  Compute(P1,
          P2,
          C.Radius(),
          C.Radius(),
          gp_Pnt2d(C.XAxis().Direction().XY()),
          gp_Pnt2d(C.YAxis().Direction().XY()),
          C.Location(),
          B);
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Elips& C, const double Tol, Bnd_Box& B)
{
  double U1 = 0., U2 = 2. * M_PI;
  Add(C, U1, U2, Tol, B);
}

void BndLib::Add(const gp_Elips& C, const double U1, const double U2, const double Tol, Bnd_Box& B)
{
  double period = 2. * M_PI - Epsilon(2. * M_PI);

  double utrim1 = U1, utrim2 = U2;
  if (U2 - U1 > period)
  {
    utrim1 = 0.;
    utrim2 = 2. * M_PI;
  }
  else
  {
    double tol = Epsilon(1.);
    ElCLib::AdjustPeriodic(0., 2. * M_PI, tol, utrim1, utrim2);
  }
  double        MajR = C.MajorRadius();
  double        MinR = C.MinorRadius();
  gp_XYZ        O    = C.Location().XYZ();
  gp_XYZ        Xd   = C.XAxis().Direction().XYZ();
  gp_XYZ        Yd   = C.YAxis().Direction().XYZ();
  const gp_Ax2& pos  = C.Position();
  //
  double tt;
  double xmin, xmax, txmin, txmax;
  if (std::abs(Xd.X()) > gp::Resolution())
  {
    txmin = std::atan((MinR * Yd.X()) / (MajR * Xd.X()));
    txmin = ElCLib::InPeriod(txmin, 0., 2. * M_PI);
  }
  else
  {
    txmin = M_PI / 2.;
  }
  txmax = txmin <= M_PI ? txmin + M_PI : txmin - M_PI;
  xmin  = MajR * std::cos(txmin) * Xd.X() + MinR * std::sin(txmin) * Yd.X() + O.X();
  xmax  = MajR * std::cos(txmax) * Xd.X() + MinR * std::sin(txmax) * Yd.X() + O.X();
  if (xmin > xmax)
  {
    tt    = xmin;
    xmin  = xmax;
    xmax  = tt;
    tt    = txmin;
    txmin = txmax;
    txmax = tt;
  }
  //
  double ymin, ymax, tymin, tymax;
  if (std::abs(Xd.Y()) > gp::Resolution())
  {
    tymin = std::atan((MinR * Yd.Y()) / (MajR * Xd.Y()));
    tymin = ElCLib::InPeriod(tymin, 0., 2. * M_PI);
  }
  else
  {
    tymin = M_PI / 2.;
  }
  tymax = tymin <= M_PI ? tymin + M_PI : tymin - M_PI;
  ymin  = MajR * std::cos(tymin) * Xd.Y() + MinR * std::sin(tymin) * Yd.Y() + O.Y();
  ymax  = MajR * std::cos(tymax) * Xd.Y() + MinR * std::sin(tymax) * Yd.Y() + O.Y();
  if (ymin > ymax)
  {
    tt    = ymin;
    ymin  = ymax;
    ymax  = tt;
    tt    = tymin;
    tymin = tymax;
    tymax = tt;
  }
  //
  double zmin, zmax, tzmin, tzmax;
  if (std::abs(Xd.Z()) > gp::Resolution())
  {
    tzmin = std::atan((MinR * Yd.Z()) / (MajR * Xd.Z()));
    tzmin = ElCLib::InPeriod(tzmin, 0., 2. * M_PI);
  }
  else
  {
    tzmin = M_PI / 2.;
  }
  tzmax = tzmin <= M_PI ? tzmin + M_PI : tzmin - M_PI;
  zmin  = MajR * std::cos(tzmin) * Xd.Z() + MinR * std::sin(tzmin) * Yd.Z() + O.Z();
  zmax  = MajR * std::cos(tzmax) * Xd.Z() + MinR * std::sin(tzmax) * Yd.Z() + O.Z();
  if (zmin > zmax)
  {
    tt    = zmin;
    zmin  = zmax;
    zmax  = tt;
    tt    = tzmin;
    tzmin = tzmax;
    tzmax = tt;
  }
  //
  if (utrim2 - utrim1 >= period)
  {
    B.Update(xmin, ymin, zmin, xmax, ymax, zmax);
  }
  else
  {
    gp_Pnt P = ElCLib::EllipseValue(utrim1, pos, MajR, MinR);
    B.Add(P);
    P = ElCLib::EllipseValue(utrim2, pos, MajR, MinR);
    B.Add(P);
    double Xmin, Ymin, Zmin, Xmax, Ymax, Zmax;
    B.FinitePart().Get(Xmin, Ymin, Zmin, Xmax, Ymax, Zmax);
    double gap = B.GetGap();
    Xmin += gap;
    Ymin += gap;
    Zmin += gap;
    Xmax -= gap;
    Ymax -= gap;
    Zmax -= gap;
    //
    txmin = ElCLib::InPeriod(txmin, utrim1, utrim1 + 2. * M_PI);
    if (txmin >= utrim1 && txmin <= utrim2)
    {
      Xmin = std::min(xmin, Xmin);
    }
    txmax = ElCLib::InPeriod(txmax, utrim1, utrim1 + 2. * M_PI);
    if (txmax >= utrim1 && txmax <= utrim2)
    {
      Xmax = std::max(xmax, Xmax);
    }
    //
    tymin = ElCLib::InPeriod(tymin, utrim1, utrim1 + 2. * M_PI);
    if (tymin >= utrim1 && tymin <= utrim2)
    {
      Ymin = std::min(ymin, Ymin);
    }
    tymax = ElCLib::InPeriod(tymax, utrim1, utrim1 + 2. * M_PI);
    if (tymax >= utrim1 && tymax <= utrim2)
    {
      Ymax = std::max(ymax, Ymax);
    }
    //
    tzmin = ElCLib::InPeriod(tzmin, utrim1, utrim1 + 2. * M_PI);
    if (tzmin >= utrim1 && tzmin <= utrim2)
    {
      Zmin = std::min(zmin, Zmin);
    }
    tzmax = ElCLib::InPeriod(tzmax, utrim1, utrim1 + 2. * M_PI);
    if (tzmax >= utrim1 && tzmax <= utrim2)
    {
      Zmax = std::max(zmax, Zmax);
    }
    //
    B.Update(Xmin, Ymin, Zmin, Xmax, Ymax, Zmax);
  }
  //
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Elips2d& C, const double Tol, Bnd_Box2d& B)
{

  double Ra = C.MajorRadius();
  double Rb = C.MinorRadius();
  gp_XY  Xd = C.XAxis().Direction().XY();
  gp_XY  Yd = C.YAxis().Direction().XY();
  gp_XY  O  = C.Location().XY();
  B.Add(gp_Pnt2d(O + Ra * Xd + Rb * Yd));
  B.Add(gp_Pnt2d(O - Ra * Xd + Rb * Yd));
  B.Add(gp_Pnt2d(O - Ra * Xd - Rb * Yd));
  B.Add(gp_Pnt2d(O + Ra * Xd - Rb * Yd));
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Elips2d& C,
                 const double      P1,
                 const double      P2,
                 const double      Tol,
                 Bnd_Box2d&        B)
{

  Compute(P1,
          P2,
          C.MajorRadius(),
          C.MinorRadius(),
          gp_Pnt2d(C.XAxis().Direction().XY()),
          gp_Pnt2d(C.YAxis().Direction().XY()),
          C.Location(),
          B);
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Parab& P, const double P1, const double P2, const double Tol, Bnd_Box& B)
{

  if (Precision::IsNegativeInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      B.OpenXmax();
      B.OpenYmax();
      B.OpenZmax();
    }
    else
    {
      B.Add(ElCLib::Value(P2, P));
    }
    B.OpenXmin();
    B.OpenYmin();
    B.OpenZmin();
  }
  else if (Precision::IsPositiveInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      B.OpenXmin();
      B.OpenYmin();
      B.OpenZmin();
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else
    {
      B.Add(ElCLib::Value(P2, P));
    }
    B.OpenXmax();
    B.OpenYmax();
    B.OpenZmax();
  }
  else
  {
    B.Add(ElCLib::Value(P1, P));
    if (Precision::IsNegativeInfinite(P2))
    {
      B.OpenXmin();
      B.OpenYmin();
      B.OpenZmin();
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      B.OpenXmax();
      B.OpenYmax();
      B.OpenZmax();
    }
    else
    {
      B.Add(ElCLib::Value(P2, P));
      if (P1 * P2 < 0)
      {
        B.Add(ElCLib::Value(0., P));
      }
    }
  }
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Parab2d& P,
                 const double      P1,
                 const double      P2,
                 const double      Tol,
                 Bnd_Box2d&        B)
{

  if (Precision::IsNegativeInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      B.OpenXmax();
      B.OpenYmax();
    }
    else
    {
      B.Add(ElCLib::Value(P2, P));
    }
    B.OpenXmin();
    B.OpenYmin();
  }
  else if (Precision::IsPositiveInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      B.OpenXmin();
      B.OpenYmin();
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else
    {
      B.Add(ElCLib::Value(P2, P));
    }
    B.OpenXmax();
    B.OpenYmax();
  }
  else
  {
    B.Add(ElCLib::Value(P1, P));
    if (Precision::IsNegativeInfinite(P2))
    {
      B.OpenXmin();
      B.OpenYmin();
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      B.OpenXmax();
      B.OpenYmax();
    }
    else
    {
      B.Add(ElCLib::Value(P2, P));
      if (P1 * P2 < 0)
      {
        B.Add(ElCLib::Value(0., P));
      }
    }
  }
  B.Enlarge(Tol);
}

//=================================================================================================

void BndLib::Add(const gp_Hypr& H, const double P1, const double P2, const double Tol, Bnd_Box& B)
{
  if (Precision::IsNegativeInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      B.OpenXmax();
      B.OpenYmax();
      B.OpenZmax();
    }
    else
    {
      B.Add(ElCLib::Value(P2, H));
    }
    B.OpenXmin();
    B.OpenYmin();
    B.OpenZmin();
  }
  else if (Precision::IsPositiveInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      B.OpenXmin();
      B.OpenYmin();
      B.OpenZmin();
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else
    {
      B.Add(ElCLib::Value(P2, H));
    }
    B.OpenXmax();
    B.OpenYmax();
    B.OpenZmax();
  }
  else
  {
    B.Add(ElCLib::Value(P1, H));
    if (Precision::IsNegativeInfinite(P2))
    {
      B.OpenXmin();
      B.OpenYmin();
      B.OpenZmin();
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      B.OpenXmax();
      B.OpenYmax();
      B.OpenZmax();
    }
    else
    {
      ComputeBox(H, P1, P2, B);
    }
  }
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Hypr2d& H,
                 const double     P1,
                 const double     P2,
                 const double     Tol,
                 Bnd_Box2d&       B)
{

  if (Precision::IsNegativeInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      B.OpenXmax();
      B.OpenYmax();
    }
    else
    {
      B.Add(ElCLib::Value(P2, H));
    }
    B.OpenXmin();
    B.OpenYmin();
  }
  else if (Precision::IsPositiveInfinite(P1))
  {
    if (Precision::IsNegativeInfinite(P2))
    {
      B.OpenXmin();
      B.OpenYmin();
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else
    {
      B.Add(ElCLib::Value(P2, H));
    }
    B.OpenXmax();
    B.OpenYmax();
  }
  else
  {
    B.Add(ElCLib::Value(P1, H));
    if (Precision::IsNegativeInfinite(P2))
    {
      B.OpenXmin();
      B.OpenYmin();
    }
    else if (Precision::IsPositiveInfinite(P2))
    {
      B.OpenXmax();
      B.OpenYmax();
    }
    else
    {
      B.Add(ElCLib::Value(P2, H));
      if (P1 * P2 < 0)
      {
        B.Add(ElCLib::Value(0., H));
      }
    }
  }
  B.Enlarge(Tol);
}

static void ComputeCyl(const gp_Cylinder& Cyl,
                       const double       UMin,
                       const double       UMax,
                       const double       VMin,
                       const double       VMax,
                       Bnd_Box&           B)
{
  gp_Circ aC = ElSLib::CylinderVIso(Cyl.Position(), Cyl.Radius(), VMin);
  BndLib::Add(aC, UMin, UMax, 0., B);
  //
  gp_Vec aT = (VMax - VMin) * Cyl.Axis().Direction();
  aC.Translate(aT);
  BndLib::Add(aC, UMin, UMax, 0., B);
}

void BndLib::Add(const gp_Cylinder& S,
                 const double       UMin,
                 const double       UMax,
                 const double       VMin,
                 const double       VMax,
                 const double       Tol,
                 Bnd_Box&           B)
{
  // Cache axis direction for infinite cases.
  const gp_Dir& aDir = S.Axis().Direction();

  if (Precision::IsNegativeInfinite(VMin))
  {
    if (Precision::IsNegativeInfinite(VMax))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else if (Precision::IsPositiveInfinite(VMax))
    {
      OpenMinMax(aDir, B);
    }
    else
    {
      ComputeCyl(S, UMin, UMax, 0., VMax, B);
      OpenMin(aDir, B);
    }
  }
  else if (Precision::IsPositiveInfinite(VMin))
  {
    if (Precision::IsNegativeInfinite(VMax))
    {
      OpenMinMax(aDir, B);
    }
    else if (Precision::IsPositiveInfinite(VMax))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else
    {
      ComputeCyl(S, UMin, UMax, 0., VMax, B);
      OpenMax(aDir, B);
    }
  }
  else
  {
    if (Precision::IsNegativeInfinite(VMax))
    {
      ComputeCyl(S, UMin, UMax, VMin, 0., B);
      OpenMin(aDir, B);
    }
    else if (Precision::IsPositiveInfinite(VMax))
    {
      ComputeCyl(S, UMin, UMax, VMin, 0., B);
      OpenMax(aDir, B);
    }
    else
    {
      ComputeCyl(S, UMin, UMax, VMin, VMax, B);
    }
  }

  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Cylinder& S,
                 const double       VMin,
                 const double       VMax,
                 const double       Tol,
                 Bnd_Box&           B)
{

  BndLib::Add(S, 0., 2. * M_PI, VMin, VMax, Tol, B);
}

static void ComputeCone(const gp_Cone& Cone,
                        const double   UMin,
                        const double   UMax,
                        const double   VMin,
                        const double   VMax,
                        Bnd_Box&       B)
{
  const gp_Ax3& aPos = Cone.Position();
  double        R    = Cone.RefRadius();
  double        sang = Cone.SemiAngle();
  gp_Circ       aC   = ElSLib::ConeVIso(aPos, R, sang, VMin);
  if (aC.Radius() > Precision::Confusion())
  {
    BndLib::Add(aC, UMin, UMax, 0., B);
  }
  else
  {
    B.Add(aC.Location());
  }
  //
  aC = ElSLib::ConeVIso(aPos, R, sang, VMax);
  if (aC.Radius() > Precision::Confusion())
  {
    BndLib::Add(aC, UMin, UMax, 0., B);
  }
  else
  {
    B.Add(aC.Location());
  }
}

void BndLib::Add(const gp_Cone& S,
                 const double   UMin,
                 const double   UMax,
                 const double   VMin,
                 const double   VMax,
                 const double   Tol,
                 Bnd_Box&       B)
{
  // Cache axis direction for infinite cases.
  const gp_Dir& aD = S.Axis().Direction();

  if (Precision::IsNegativeInfinite(VMin))
  {
    if (Precision::IsNegativeInfinite(VMax))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else if (Precision::IsPositiveInfinite(VMax))
    {
      OpenMinMax(aD, B);
    }
    else
    {
      ComputeCone(S, UMin, UMax, 0., VMax, B);
      OpenMin(aD, B);
    }
  }
  else if (Precision::IsPositiveInfinite(VMin))
  {
    if (Precision::IsNegativeInfinite(VMax))
    {
      OpenMinMax(aD, B);
    }
    else if (Precision::IsPositiveInfinite(VMax))
    {
      throw Standard_Failure("BndLib::bad parameter");
    }
    else
    {
      ComputeCone(S, UMin, UMax, 0., VMax, B);
      OpenMax(aD, B);
    }
  }
  else
  {
    if (Precision::IsNegativeInfinite(VMax))
    {
      ComputeCone(S, UMin, UMax, VMin, 0., B);
      OpenMin(aD, B);
    }
    else if (Precision::IsPositiveInfinite(VMax))
    {
      ComputeCone(S, UMin, UMax, VMin, 0., B);
      OpenMax(aD, B);
    }
    else
    {
      ComputeCone(S, UMin, UMax, VMin, VMax, B);
    }
  }

  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Cone& S,
                 const double   VMin,
                 const double   VMax,
                 const double   Tol,
                 Bnd_Box&       B)
{

  BndLib::Add(S, 0., 2. * M_PI, VMin, VMax, Tol, B);
}

static void ComputeSphere(const gp_Sphere& Sphere,
                          const double     UMin,
                          const double     UMax,
                          const double     VMin,
                          const double     VMax,
                          Bnd_Box&         B)
{
  gp_Pnt P = Sphere.Location();
  double R = Sphere.Radius();
  double xmin, ymin, zmin, xmax, ymax, zmax;
  xmin = P.X() - R;
  xmax = P.X() + R;
  ymin = P.Y() - R;
  ymax = P.Y() + R;
  zmin = P.Z() - R;
  zmax = P.Z() + R;

  constexpr double uper = 2. * M_PI - Precision::PConfusion();
  constexpr double vper = M_PI - Precision::PConfusion();
  if (UMax - UMin >= uper && VMax - VMin >= vper)
  {
    // a whole sphere
    B.Update(xmin, ymin, zmin, xmax, ymax, zmax);
  }
  else
  {
    double        u, v;
    double        umax = UMin + 2. * M_PI;
    const gp_Ax3& Pos  = Sphere.Position();
    gp_Pnt        PExt = P;
    PExt.SetX(xmin);
    ElSLib::SphereParameters(Pos, R, PExt, u, v);
    u = ElCLib::InPeriod(u, UMin, umax);
    if (u >= UMin && u <= UMax && v >= VMin && v <= VMax)
    {
      B.Add(PExt);
    }
    //
    PExt.SetX(xmax);
    ElSLib::SphereParameters(Pos, R, PExt, u, v);
    u = ElCLib::InPeriod(u, UMin, umax);
    if (u >= UMin && u <= UMax && v >= VMin && v <= VMax)
    {
      B.Add(PExt);
    }
    PExt.SetX(P.X());
    //
    PExt.SetY(ymin);
    ElSLib::SphereParameters(Pos, R, PExt, u, v);
    u = ElCLib::InPeriod(u, UMin, umax);
    if (u >= UMin && u <= UMax && v >= VMin && v <= VMax)
    {
      B.Add(PExt);
    }
    //
    PExt.SetY(ymax);
    ElSLib::SphereParameters(Pos, R, PExt, u, v);
    u = ElCLib::InPeriod(u, UMin, umax);
    if (u >= UMin && u <= UMax && v >= VMin && v <= VMax)
    {
      B.Add(PExt);
    }
    PExt.SetY(P.Y());
    //
    PExt.SetZ(zmin);
    ElSLib::SphereParameters(Pos, R, PExt, u, v);
    u = ElCLib::InPeriod(u, UMin, umax);
    if (u >= UMin && u <= UMax && v >= VMin && v <= VMax)
    {
      B.Add(PExt);
    }
    //
    PExt.SetZ(zmax);
    ElSLib::SphereParameters(Pos, R, PExt, u, v);
    u = ElCLib::InPeriod(u, UMin, umax);
    if (u >= UMin && u <= UMax && v >= VMin && v <= VMax)
    {
      B.Add(PExt);
    }
    //
    // Add boundaries of patch
    // UMin, UMax
    gp_Circ aC = ElSLib::SphereUIso(Pos, R, UMin);
    BndLib::Add(aC, VMin, VMax, 0., B);
    aC = ElSLib::SphereUIso(Pos, R, UMax);
    BndLib::Add(aC, VMin, VMax, 0., B);
    // VMin, VMax
    aC = ElSLib::SphereVIso(Pos, R, VMin);
    BndLib::Add(aC, UMin, UMax, 0., B);
    aC = ElSLib::SphereVIso(Pos, R, VMax);
    BndLib::Add(aC, UMin, UMax, 0., B);
  }
}

void BndLib::Add(const gp_Sphere& S,
                 const double     UMin,
                 const double     UMax,
                 const double     VMin,
                 const double     VMax,
                 const double     Tol,
                 Bnd_Box&         B)
{
  ComputeSphere(S, UMin, UMax, VMin, VMax, B);
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Sphere& S, const double Tol, Bnd_Box& B)
{
  gp_Pnt P = S.Location();
  double R = S.Radius();
  double xmin, ymin, zmin, xmax, ymax, zmax;
  xmin = P.X() - R;
  xmax = P.X() + R;
  ymin = P.Y() - R;
  ymax = P.Y() + R;
  zmin = P.Z() - R;
  zmax = P.Z() + R;
  B.Update(xmin, ymin, zmin, xmax, ymax, zmax);
  B.Enlarge(Tol);
}

namespace
{
//! A range of an angle as the ring's box takes it: from myFirst over mySpan,
//! a whole turn where the span reaches one, or where an end is not finite.
struct AngleRange
{
  double myFirst;
  double mySpan;

  AngleRange(const double theP1, const double theP2)
      : myFirst(0.),
        mySpan(2. * M_PI)
  {
    if (!std::isfinite(theP1) || !std::isfinite(theP2))
    {
      return;
    }
    const double aSpan = std::abs(theP2 - theP1);
    if (aSpan < 2. * M_PI)
    {
      myFirst = std::min(theP1, theP2);
      mySpan  = aSpan;
    }
  }

  double Last() const { return myFirst + mySpan; }

  //! Whether the angle, or the angle a number of turns on, is in the range.
  //! An angle a hair outside counts as inside: the point it gives is a hair
  //! off the patch, where a point left out could leave the box too small.
  bool Holds(const double theAngle) const
  {
    constexpr double THE_HAIR = 1.e-9;
    double           aTurned  = std::fmod(theAngle - myFirst, 2. * M_PI);
    if (aTurned < 0.)
    {
      aTurned += 2. * M_PI;
    }
    return aTurned <= mySpan + THE_HAIR || aTurned >= 2. * M_PI - THE_HAIR;
  }
};

//! Adds a whole ring, exactly: along an axis it reaches Ra h + Ri to either
//! side of its centre, h the length of what the plane of the ring has of
//! that axis.
void addWholeRing(const gp_Torus& theTorus, Bnd_Box& theB)
{
  const gp_XYZ aO = theTorus.Location().XYZ();
  const gp_XYZ aX = theTorus.XAxis().Direction().XYZ();
  const gp_XYZ aY = theTorus.YAxis().Direction().XYZ();
  gp_XYZ       aHalf;
  for (int i = 1; i <= 3; ++i)
  {
    aHalf.SetCoord(i,
                   theTorus.MajorRadius() * std::hypot(aX.Coord(i), aY.Coord(i))
                     + theTorus.MinorRadius());
  }
  theB.Add(gp_Pnt(aO - aHalf));
  theB.Add(gp_Pnt(aO + aHalf));
}
} // namespace

void BndLib::Add(const gp_Torus& S,
                 const double    UMin,
                 const double    UMax,
                 const double    VMin,
                 const double    VMax,
                 const double    Tol,
                 Bnd_Box&        B)
{
  // The patch is O + (Ra + Ri cos v) (cos u X + sin u Y) + Ri sin v Z. Along
  // an axis of which the ring's own axes have a, b and c, that is
  //   O + (Ra + Ri cos v) g + Ri c sin v,  g = a cos u + b sin u,
  // and g runs over an interval as u runs over its range: between its values
  // at the two ends, and as far as +-hypot(a, b) where the range holds the
  // angle of that. For any v the patch is greatest and least at an end of
  // the interval, and for g at an end it is
  //   O + Ra g + Ri hypot(g, c) cos(v - atan2(c, g)),
  // greatest and least at the ends of v's range or where the range holds
  // that angle or the one opposite. So the box is exact, for any two radii.
  // Before, each circle about the axis was taken by a polygon laid around
  // it, 1 / cos(pi/8) of its radius, and the tube by eight points on it: the
  // ring's box 8% of its radius too large, and too small for a fat ring that
  // is turned (radii 10 and 9, the axis 67.5 degrees off: 12.66 for 12.83);
  // and a ring whose tube reaches across its axis had the box of one along Z
  // whichever way it was turned.
  const AngleRange aURange(UMin, UMax);
  const AngleRange aVRange(VMin, VMax);
  if (aURange.mySpan >= 2. * M_PI && aVRange.mySpan >= 2. * M_PI)
  {
    addWholeRing(S, B);
    B.Enlarge(Tol);
    return;
  }

  const double Ra = S.MajorRadius();
  const double Ri = S.MinorRadius();
  const gp_XYZ aO = S.Location().XYZ();
  const gp_XYZ aX = S.XAxis().Direction().XYZ();
  const gp_XYZ aY = S.YAxis().Direction().XYZ();
  const gp_XYZ aZ = S.Axis().Direction().XYZ();

  const double aCosV[2] = {std::cos(aVRange.myFirst), std::cos(aVRange.Last())};
  const double aSinV[2] = {std::sin(aVRange.myFirst), std::sin(aVRange.Last())};

  gp_XYZ aMin, aMax;
  for (int i = 1; i <= 3; ++i)
  {
    const double a = aX.Coord(i);
    const double b = aY.Coord(i);
    const double c = aZ.Coord(i);

    // the interval of g
    double       aG[2] = {0., 0.};
    const double aH    = std::hypot(a, b);
    if (aH > gp::Resolution())
    {
      const double aPhi = std::atan2(b, a);
      const double aG1  = aH * std::cos(aURange.myFirst - aPhi);
      const double aG2  = aH * std::cos(aURange.Last() - aPhi);
      aG[0]             = aURange.Holds(aPhi + M_PI) ? -aH : std::min(aG1, aG2);
      aG[1]             = aURange.Holds(aPhi) ? aH : std::max(aG1, aG2);
    }

    double aLow  = RealLast();
    double aHigh = -RealLast();
    for (const double g : aG)
    {
      for (int k = 0; k < 2; ++k)
      {
        const double anEnd = Ra * g + Ri * (g * aCosV[k] + c * aSinV[k]);
        aLow               = std::min(aLow, anEnd);
        aHigh              = std::max(aHigh, anEnd);
      }
      const double aRho = std::hypot(g, c);
      if (aRho > gp::Resolution())
      {
        const double aPsi = std::atan2(c, g);
        if (aVRange.Holds(aPsi))
        {
          aHigh = std::max(aHigh, Ra * g + Ri * aRho);
        }
        if (aVRange.Holds(aPsi + M_PI))
        {
          aLow = std::min(aLow, Ra * g - Ri * aRho);
        }
      }
    }
    aMin.SetCoord(i, aO.Coord(i) + aLow);
    aMax.SetCoord(i, aO.Coord(i) + aHigh);
  }
  B.Add(gp_Pnt(aMin));
  B.Add(gp_Pnt(aMax));
  B.Enlarge(Tol);
}

void BndLib::Add(const gp_Torus& S, const double Tol, Bnd_Box& B)
{
  // (the corners of the ring's own box, taken before, are outside the ring
  // where it is turned)
  addWholeRing(S, B);
  B.Enlarge(Tol);
}

//=================================================================================================

int ComputeBox(const gp_Hypr& aHypr, const double aT1, const double aT2, Bnd_Box& aBox)
{
  int    i, iErr;
  double aRmaj, aRmin, aA, aB, aABP, aBAM, aT3, aCf, aEps;
  gp_Pnt aP1, aP2, aP3, aP0;
  //
  //
  aP1 = ElCLib::Value(aT1, aHypr);
  aP2 = ElCLib::Value(aT2, aHypr);
  //
  aBox.Add(aP1);
  aBox.Add(aP2);
  //
  if (aT1 * aT2 < 0.)
  {
    aP0 = ElCLib::Value(0., aHypr);
    aBox.Add(aP0);
  }
  //
  aEps = Epsilon(1.);
  iErr = 1;
  //
  const gp_Ax2& aPos  = aHypr.Position();
  const gp_XYZ& aXDir = aPos.XDirection().XYZ();
  const gp_XYZ& aYDir = aPos.YDirection().XYZ();
  aRmaj               = aHypr.MajorRadius();
  aRmin               = aHypr.MinorRadius();
  //
  // Find extrema for each coordinate (X, Y, Z) independently.
  // Each coordinate can have its extremum at a different parameter value.
  for (i = 1; i <= 3; ++i)
  {
    aA = aRmin * aYDir.Coord(i);
    aB = aRmaj * aXDir.Coord(i);
    //
    aABP = aA + aB;
    aBAM = aB - aA;
    //
    aABP = std::abs(aABP);
    aBAM = std::abs(aBAM);
    //
    if (aABP < aEps || aBAM < aEps)
    {
      continue;
    }
    //
    aCf = aBAM / aABP;
    aT3 = 0.5 * std::log(aCf);
    //
    if (aT3 < aT1 || aT3 > aT2)
    {
      continue;
    }
    // Add extremum point for this coordinate.
    aP3 = ElCLib::Value(aT3, aHypr);
    aBox.Add(aP3);
    iErr = 0;
  }
  //
  return iErr;
}
