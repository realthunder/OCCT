// Created on: 1992-05-27
// Created by: Remi LEQUETTE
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

#ifndef _BRep_TEdge_HeaderFile
#define _BRep_TEdge_HeaderFile

#include <Standard.hxx>
#include <Standard_Type.hxx>

#include <Standard_Integer.hxx>
#include <BRep_CurveRepresentation.hxx>
#include <NCollection_List.hxx>
#include <TopoDS_LockedShape.hxx>
#include <TopoDS_TEdge.hxx>
class TopoDS_TShape;

//! The TEdge from BRep is inherited from the TEdge
//! from TopoDS. It contains the geometric data.
//!
//! The TEdge contains a:
//!
//! * tolerance.
//! * same parameter flag.
//! * same range flag.
//! * Degenerated flag.
//! * list of curve representation.
class BRep_TEdge : public TopoDS_TEdge
{

public:
  //! Creates an empty TEdge.
  Standard_EXPORT BRep_TEdge();

  double Tolerance() const;

  //! On an Immutable TShape (a fork flag) a change throws TopoDS_LockedShape;
  //! the same value again is no change. BRep_Builder is not the only writer:
  //! BRepLib raises a vertex tolerance here directly.
  void Tolerance(const double T);

  //! Sets the tolerance to the max of <T> and the
  //! current tolerance.
  void UpdateTolerance(const double T);

  Standard_EXPORT bool SameParameter() const;

  Standard_EXPORT void SameParameter(const bool S);

  Standard_EXPORT bool SameRange() const;

  Standard_EXPORT void SameRange(const bool S);

  Standard_EXPORT bool Degenerated() const;

  Standard_EXPORT void Degenerated(const bool S);

  //! What BRepTools::IsPCurveOmittable answered for the representation
  //! theCR of this edge, an Immutable one (realthunder): -1 not asked yet
  //! (or not one of the first eight representations of the edge), 0 no,
  //! 1 yes. The answer is derived from geometry and a tolerance the flag
  //! freezes, and a writer asked again on every save is spared the
  //! projection. Kept in bits of the edge's flags that upstream leaves
  //! unused, two for a representation by its place in the list, with a
  //! fingerprint of the list they were taken from (the representations,
  //! their curves, surfaces and locations, the tolerance): an answer is
  //! given only while the list still has it, so one taken before the edge
  //! was thawed and changed is not given after. The classes keep upstream's
  //! size, which a member of the representation did not (tests/fork/abi).
  //! A new edge starts unasked.
  //!
  //! Eight, because a meshed edge has more than its curve and two pcurves:
  //! a polygon on each face's triangulation, sometimes a 3D polygon -- five
  //! or six is ordinary, and the builder appends them after the curves. A
  //! representation past the eighth place is not kept and is computed each
  //! time; never answered from another's place. The mesher appending a
  //! polygon to a frozen edge changes the fingerprint: the answers are
  //! computed once more after it. Not seen by the fingerprint, which is of
  //! addresses: a curve or surface object edited in place under a frozen
  //! edge, which the freeze forbids.
  Standard_EXPORT int PCurveOmittable(const occ::handle<BRep_CurveRepresentation>& theCR) const;

  //! Records the answer, for an Immutable edge only (see above). Written by
  //! whichever thread asks first; every one computes the same.
  Standard_EXPORT void PCurveOmittable(const occ::handle<BRep_CurveRepresentation>& theCR,
                                       const bool theOmittable) const;

  //! Drops every answer kept (see above). An edge that is not Immutable
  //! keeps none: BRepTools::IsPCurveOmittable calls this when it is asked of
  //! one, so that an edge frozen, asked, thawed in place and changed -- its
  //! list of representations is open to any caller (ChangeCurves) -- does
  //! not bring answers of the list it had into its next freeze.
  Standard_EXPORT void ForgetPCurveOmittable() const;

  const NCollection_List<occ::handle<BRep_CurveRepresentation>>& Curves() const;

  NCollection_List<occ::handle<BRep_CurveRepresentation>>& ChangeCurves();

  //! Returns a copy of the TShape with no sub-shapes.
  Standard_EXPORT occ::handle<TopoDS_TShape> EmptyCopy() const override;

  //! Dumps the content of me into the stream
  Standard_EXPORT void DumpJson(Standard_OStream& theOStream, int theDepth = -1) const override;

  DEFINE_STANDARD_RTTIEXT(BRep_TEdge, TopoDS_TEdge)

private:
  double                                                  myTolerance;
  mutable int                                             myFlags;
  NCollection_List<occ::handle<BRep_CurveRepresentation>> myCurves;
};

#include <BRep_TEdge.lxx>

#endif // _BRep_TEdge_HeaderFile
