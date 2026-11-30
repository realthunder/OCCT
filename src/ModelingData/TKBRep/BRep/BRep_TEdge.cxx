// Created on: 1992-08-25
// Created by: Modelistation
// Copyright (c) 1992-1999 Matra Datavision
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

#include <BRep_CurveOn2Surfaces.hxx>
#include <BRep_CurveRepresentation.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Surface.hxx>
#include <TopLoc_Location.hxx>

#include <functional>
#include <BRep_GCurve.hxx>
#include <BRep_TEdge.hxx>
#if defined(_MSC_VER)
  #include <intrin.h>
#endif
#include <Standard_Type.hxx>
#include <TopoDS_Shape.hxx>

IMPLEMENT_STANDARD_RTTIEXT(BRep_TEdge, TopoDS_TEdge)

static const int ParameterMask   = 1;
static const int RangeMask       = 2;
static const int DegeneratedMask = 4;

// The answers of BRepTools::IsPCurveOmittable (PCurveOmittable), above
// upstream's three flags (bits 0 to 2): from bit 4 a bit "asked" and a bit
// "yes" for each of the first eight representations, and in the twelve bits
// from bit 20 a fingerprint of the list they were taken from. An answer is
// given only while the list has that fingerprint, whatever was done to the
// edge in between.
static const int      OmittableShift   = 4;
static const int      OmittableSlots   = 8;
static const int      FingerprintShift = 20;
static const unsigned FingerprintMask  = 0xFFFu << FingerprintShift;
static const int      OmittableMask    = ~0xF;

//=================================================================================================

BRep_TEdge::BRep_TEdge()
    : myTolerance(RealEpsilon()),
      myFlags(0)
{
  SameParameter(true);
  SameRange(true);
}

//=================================================================================================

bool BRep_TEdge::SameParameter() const
{
  return (myFlags & ParameterMask) != 0;
}

//=================================================================================================

void BRep_TEdge::SameParameter(const bool S)
{
  // (nothing written where nothing changes: an Immutable edge's flags are
  // read and its kept answers set from several threads; and a change drops
  // those answers)
  if (S == ((myFlags & ParameterMask) != 0))
  {
    return;
  }
  myFlags = ((S ? (myFlags | ParameterMask) : (myFlags & ~ParameterMask)) & ~OmittableMask);
}

//=================================================================================================

bool BRep_TEdge::SameRange() const
{
  return (myFlags & RangeMask) != 0;
}

//=================================================================================================

void BRep_TEdge::SameRange(const bool S)
{
  // (nothing written where nothing changes: an Immutable edge's flags are
  // read and its kept answers set from several threads; and a change drops
  // those answers)
  if (S == ((myFlags & RangeMask) != 0))
  {
    return;
  }
  myFlags = ((S ? (myFlags | RangeMask) : (myFlags & ~RangeMask)) & ~OmittableMask);
}

//=================================================================================================

bool BRep_TEdge::Degenerated() const
{
  return (myFlags & DegeneratedMask) != 0;
}

//=================================================================================================

void BRep_TEdge::Degenerated(const bool S)
{
  // (nothing written where nothing changes: an Immutable edge's flags are
  // read and its kept answers set from several threads; and a change drops
  // those answers)
  if (S == ((myFlags & DegeneratedMask) != 0))
  {
    return;
  }
  myFlags = ((S ? (myFlags | DegeneratedMask) : (myFlags & ~DegeneratedMask)) & ~OmittableMask);
}

//=================================================================================================

namespace
{
//! The place of a representation in the edge's list (-1 past the slots, or
//! not of the list), and the fingerprint of the list: how many there are,
//! each one's address, and for a curve on a surface the addresses of its
//! curve and its surface and its location -- what an answer depends on and
//! what a caller can change (the list is open to any caller, ChangeCurves;
//! a representation's curve can be replaced in it) -- with the edge's
//! tolerance.
int omittableSlot(const NCollection_List<occ::handle<BRep_CurveRepresentation>>& theCurves,
                  const occ::handle<BRep_CurveRepresentation>&                   theCR,
                  const double                                                   theTolerance,
                  unsigned&                                                      theFingerprint)
{
  size_t aHash = std::hash<double>()(theTolerance);
  auto   aFold = [&aHash](const size_t theValue) {
    aHash ^= theValue + size_t(0x9e3779b97f4a7c15ULL) + (aHash << 6) + (aHash >> 2);
  };
  int aSlot = -1, aNb = 0;
  for (NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator anIt(theCurves);
       anIt.More();
       anIt.Next(), ++aNb)
  {
    const occ::handle<BRep_CurveRepresentation>& aCR = anIt.Value();
    if (aCR == theCR && aNb < OmittableSlots)
    {
      aSlot = aNb;
    }
    aFold(std::hash<const void*>()(aCR.get()));
    if (!aCR.IsNull() && aCR->IsCurveOnSurface())
    {
      aFold(std::hash<const void*>()(aCR->PCurve().get()));
      aFold(std::hash<const void*>()(aCR->Surface().get()));
      aFold(aCR->Location().HashCode());
    }
  }
  aFold(static_cast<size_t>(aNb));
  theFingerprint = static_cast<unsigned>((aHash ^ (aHash >> 12) ^ (aHash >> 24) ^ (aHash >> 36)
                                          ^ (aHash >> 48))
                                         & 0xFFFu);
  return aSlot;
}

int loadFlags(const int& theFlags)
{
#if defined(_MSC_VER)
  return *static_cast<const volatile int*>(&theFlags);
#else
  return __atomic_load_n(&theFlags, __ATOMIC_RELAXED);
#endif
}

//! One exchange of the whole word: no reader sees a part of a change.
bool exchangeFlags(int& theFlags, int& theExpected, const int theNew)
{
#if defined(_MSC_VER)
  const long aWas = _InterlockedCompareExchange(reinterpret_cast<volatile long*>(&theFlags),
                                                static_cast<long>(theNew),
                                                static_cast<long>(theExpected));
  if (aWas == static_cast<long>(theExpected))
  {
    return true;
  }
  theExpected = static_cast<int>(aWas);
  return false;
#else
  return __atomic_compare_exchange_n(&theFlags,
                                     &theExpected,
                                     theNew,
                                     false,
                                     __ATOMIC_RELAXED,
                                     __ATOMIC_RELAXED);
#endif
}
} // namespace

//=================================================================================================

int BRep_TEdge::PCurveOmittable(const occ::handle<BRep_CurveRepresentation>& theCR) const
{
  unsigned  aFingerprint = 0;
  const int aSlot        = omittableSlot(myCurves, theCR, myTolerance, aFingerprint);
  if (aSlot < 0)
  {
    return -1;
  }
  const int aFlags = loadFlags(myFlags);
  if ((static_cast<unsigned>(aFlags) & FingerprintMask) != (aFingerprint << FingerprintShift))
  {
    return -1; // of another list
  }
  const int aBits = (aFlags >> (OmittableShift + 2 * aSlot)) & 3;
  return (aBits & 1) == 0 ? -1 : (aBits >> 1);
}

//=================================================================================================

void BRep_TEdge::PCurveOmittable(const occ::handle<BRep_CurveRepresentation>& theCR,
                                 const bool                                   theOmittable) const
{
  unsigned  aFingerprint = 0;
  const int aSlot        = omittableSlot(myCurves, theCR, myTolerance, aFingerprint);
  if (aSlot < 0)
  {
    return;
  }
  const int aShift = OmittableShift + 2 * aSlot;
  const int aPrint = static_cast<int>(aFingerprint << FingerprintShift);
  int       anOld  = loadFlags(myFlags);
  for (;;)
  {
    // the answers of another list go with its fingerprint
    int aNew = (static_cast<unsigned>(anOld) & FingerprintMask) == static_cast<unsigned>(aPrint)
                 ? anOld
                 : ((anOld & ~OmittableMask) | aPrint);
    aNew = (aNew & ~(3 << aShift)) | ((theOmittable ? 3 : 1) << aShift);
    if (exchangeFlags(myFlags, anOld, aNew))
    {
      break;
    }
  }
}

//=================================================================================================

void BRep_TEdge::ForgetPCurveOmittable() const
{
  // (read first: an edge that keeps nothing, which is nearly every edge that
  // is not Immutable, is not written)
  int anOld = loadFlags(myFlags);
  while ((anOld & OmittableMask) != 0 && !exchangeFlags(myFlags, anOld, anOld & ~OmittableMask))
  {
  }
}

//=================================================================================================

occ::handle<TopoDS_TShape> BRep_TEdge::EmptyCopy() const
{
  occ::handle<BRep_TEdge> TE = new BRep_TEdge();
  TE->Tolerance(myTolerance);
  // copy the curves representations
  NCollection_List<occ::handle<BRep_CurveRepresentation>>&          l = TE->ChangeCurves();
  NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator itr(myCurves);

  while (itr.More())
  {
    // do NOT copy polygons
    if (itr.Value()->IsKind(STANDARD_TYPE(BRep_GCurve))
        || itr.Value()->IsKind(STANDARD_TYPE(BRep_CurveOn2Surfaces)))
    {
      l.Append(itr.Value()->Copy());
    }
    itr.Next();
  }

  TE->Degenerated(Degenerated());
  TE->SameParameter(SameParameter());
  TE->SameRange(SameRange());

  return TE;
}

//=================================================================================================

void BRep_TEdge::DumpJson(Standard_OStream& theOStream, int theDepth) const
{
  OCCT_DUMP_TRANSIENT_CLASS_BEGIN(theOStream)

  OCCT_DUMP_BASE_CLASS(theOStream, theDepth, TopoDS_TEdge)

  OCCT_DUMP_FIELD_VALUE_NUMERICAL(theOStream, myTolerance)
  // (upstream's three flags, as upstream dumps them: not the answers kept
  // above them)
  const int myFlags = this->myFlags & ~OmittableMask;
  OCCT_DUMP_FIELD_VALUE_NUMERICAL(theOStream, myFlags)

  for (NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator itr(myCurves); itr.More();
       itr.Next())
  {
    const occ::handle<BRep_CurveRepresentation>& aCurveRepresentation = itr.Value();
    OCCT_DUMP_FIELD_VALUES_DUMPED(theOStream, theDepth, aCurveRepresentation.get())
  }
}
