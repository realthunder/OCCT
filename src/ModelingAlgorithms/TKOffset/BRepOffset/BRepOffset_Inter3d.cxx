// Created on: 1996-09-03
// Created by: Yves FRICAUD
// Copyright (c) 1996-1999 Matra Datavision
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

//  Modified by skv - Fri Dec 26 12:20:14 2003 OCC4455

#include <Bnd_Tools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepAlgo_AsDes.hxx>
#include <BRepAlgo_Image.hxx>
#include <BRepLib_MakeFace.hxx>
#include <BRepLib_MakePolygon.hxx>
#include <BRepLib_MakeVertex.hxx>
#include <BRepOffset_Analyse.hxx>
#include <BRepOffset_SectionTie.pxx>
#include <BRepOffset_Inter3d.hxx>
#include <BRepOffset_Interval.hxx>
#include <NCollection_List.hxx>
#include <BRepOffset_Offset.hxx>
#include <BRepOffset_Tool.hxx>
#include <BRepTools.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Geom2dAPI_InterCurveCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <IntRes2d_IntersectionPoint.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopTools.hxx>
#include <ElSLib.hxx>
#include <Extrema_ExtPC.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_Map.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_DataMap.hxx>
//
#include <BRepBndLib.hxx>
#include <BOPTools_BoxTree.hxx>
//
#include <BOPTools_AlgoTools.hxx>
#include <BRepOffset_BySplits.pxx>

#include <algorithm>
#include <vector>

//=================================================================================================

BRepOffset_Inter3d::BRepOffset_Inter3d(const occ::handle<BRepAlgo_AsDes>& AsDes,
                                       const TopAbs_State                 Side,
                                       const double                       Tol)
    : myAsDes(AsDes),
      mySide(Side),
      myTol(Tol)
{
}

//=================================================================================================

// theIsOpenTurn: an arc of less than half a turn is taken round 0.45 of what
// it leaves free each way, short of closing. Closed, the arc of a removed
// face's edge -- the ceiling of a step cut off a cylinder's side, the Arc
// join -- cut the side's offset all the way round, the removed face's rim
// became a whole disc, and the solid came out inside out above it.
static void ExtentEdge(const TopoDS_Face& /*F*/,
                       const TopoDS_Edge& E,
                       TopoDS_Edge&       NE,
                       const bool         theIsOpenTurn = false)
{
  TopoDS_Shape aLocalShape = E.EmptyCopied();
  NE                       = TopoDS::Edge(aLocalShape);
  //  NE = TopoDS::Edge(E.EmptyCopied());

  // Enough for analytic edges, in general case reconstruct the
  // geometry of the edge recalculating the intersection of surfaces.

  NE.Orientation(TopAbs_FORWARD);
  double f0, l0, f, l;
  BRep_Tool::Range(E, f0, l0);
  double length = l0 - f0;
  f              = f0 - 100 * length;
  l              = l0 + 100 * length;

  BRep_Builder B;
  B.Range(NE, f, l);
  BRepAdaptor_Curve CE(E);
  TopoDS_Vertex     aV1, aV2;
  TopExp::Vertices(E, aV1, aV2);
  if (!CE.IsPeriodic() && !aV1.IsNull() && aV1.IsSame(aV2))
  {
    // Closed on a curve that is not periodic -- the offset of an ellipse is
    // a closed B-spline: there is nothing beyond its ends, and the curve
    // evaluated 100 lengths out is at 1e34. It stays as it is.
    B.Range(NE, f0, l0);
    TopoDS_Vertex V = BRepLib_MakeVertex(CE.Value(f0));
    B.Add(NE, V.Oriented(TopAbs_FORWARD));
    B.Add(NE, V.Oriented(TopAbs_REVERSED));
    NE.Closed(true);
  }
  else if (CE.IsPeriodic() && l - f >= CE.Period() && theIsOpenTurn
           && l0 - f0 < CE.Period() / 2. - Precision::Confusion())
  {
    const double aFree = CE.Period() - (l0 - f0);
    f                  = f0 - 0.45 * aFree;
    l                  = l0 + 0.45 * aFree;
    B.Range(NE, f, l);
    TopoDS_Vertex V1 = BRepLib_MakeVertex(CE.Value(f));
    TopoDS_Vertex V2 = BRepLib_MakeVertex(CE.Value(l));
    B.Add(NE, V1.Oriented(TopAbs_FORWARD));
    B.Add(NE, V2.Oriented(TopAbs_REVERSED));
  }
  else if (CE.IsPeriodic() && l - f >= CE.Period())
  {
    length = CE.Period() - (l0 - f0);
    f      = f0 - length / 2;
    l      = l0 + length / 2;
    B.Range(NE, f, l);
    TopoDS_Vertex V = BRepLib_MakeVertex(CE.Value(f));
    B.Add(NE, V.Oriented(TopAbs_FORWARD));
    B.Add(NE, V.Oriented(TopAbs_REVERSED));
    NE.Closed(true);
  }
  else
  {
    if (!CE.IsPeriodic())
    {
      BRepOffset_Tool::KeepToCurvesDomain(E, f, l);
      B.Range(NE, f, l);
    }
    TopoDS_Vertex V1 = BRepLib_MakeVertex(CE.Value(f));
    TopoDS_Vertex V2 = BRepLib_MakeVertex(CE.Value(l));
    B.Add(NE, V1.Oriented(TopAbs_FORWARD));
    B.Add(NE, V2.Oriented(TopAbs_REVERSED));
  }
  NE.Orientation(E.Orientation());
}

//=======================================================================
// function : KeepWallInItsBand
// purpose  : A wall closing a tangent edge between two faces of one sphere
//            (BRepOffset_Analyse::TreatTangentCaps) is a cone, and grown it
//            runs on to its apex. The face at the wall's end cut it there
//            too: the flat side of a half ball in two lunes, one removed,
//            along a hyperbola that leaves the wall's band at one end and
//            comes back into it at the other, and the section ran the length
//            of the shape -- the flat's offset took it for an edge, and the
//            kept lune's offset was left hanging. The wall stands in its band
//            one thickness deep: grown across it by a tenth of the band.
//=======================================================================
static bool IsSphereCapWall(const TopoDS_Shape& theF, const BRepOffset_Analyse& theAnalyse)
{
  if (theF.ShapeType() != TopAbs_FACE
      || BRepAdaptor_Surface(TopoDS::Face(theF), false).GetType() != GeomAbs_Cone
      || theAnalyse.NewFaceOffset(theF) != 0.)
  {
    return false;
  }
  for (NCollection_List<TopoDS_Shape>::Iterator itNF(theAnalyse.NewFaces()); itNF.More();
       itNF.Next())
  {
    if (itNF.Value().IsSame(theF))
    {
      return true;
    }
  }
  return false;
}

// The strip closing a tangent edge (TreatTangentCaps) is a plane, and grown
// it runs on across the whole shape. Where both its ends meet one face --
// a groove across a cylinder's end, the side at both ends -- the section
// with that face's offset is one closed curve, a circle round the side, and
// one end took it all: the other was left with nothing, and the side's
// offset cut all round. The strip stands in its band one thickness wide,
// as the wall does: grown across it by a tenth of the band, along it by its
// length and a hundred bands. The band is a polygon on the strip's own
// surface, whose frame need not run along the edge.
static void KeepStripInItsBand(const TopoDS_Face&        theF,
                               const BRepOffset_Analyse& theAnalyse,
                               TopoDS_Face&              theNF)
{
  if (theNF.IsNull() || theF.ShapeType() != TopAbs_FACE
      || BRepAdaptor_Surface(theF, false).GetType() != GeomAbs_Plane
      || theAnalyse.NewFaceOffset(theF) == 0.)
  {
    return;
  }
  bool isNew = false;
  for (NCollection_List<TopoDS_Shape>::Iterator itNF(theAnalyse.NewFaces()); itNF.More() && !isNew;
       itNF.Next())
  {
    isNew = itNF.Value().IsSame(theF);
  }
  if (!isNew)
  {
    return;
  }
  // The tangent edge: along the band; the strip's other vertices: across it.
  TopoDS_Edge aTanE;
  for (TopExp_Explorer anExp(theF, TopAbs_EDGE); anExp.More() && aTanE.IsNull(); anExp.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(anExp.Current());
    if (theAnalyse.HasAncestor(aE) && !theAnalyse.Type(aE).IsEmpty()
        && theAnalyse.Type(aE).First().Type() == ChFiDS_Tangential)
    {
      aTanE = aE;
    }
  }
  if (aTanE.IsNull())
  {
    return;
  }
  TopoDS_Vertex aV1, aV2;
  TopExp::Vertices(aTanE, aV1, aV2);
  if (aV1.IsNull() || aV2.IsNull() || aV1.IsSame(aV2))
  {
    return;
  }
  const gp_Pnt anO = BRep_Tool::Pnt(aV1);
  gp_Vec       aT(anO, BRep_Tool::Pnt(aV2));
  const double aL = aT.Magnitude();
  if (aL < Precision::Confusion())
  {
    return;
  }
  aT /= aL;
  gp_Vec aD;
  for (TopExp_Explorer anExp(theF, TopAbs_VERTEX); anExp.More(); anExp.Next())
  {
    const TopoDS_Vertex& aV = TopoDS::Vertex(anExp.Current());
    if (aV.IsSame(aV1) || aV.IsSame(aV2))
    {
      continue;
    }
    gp_Vec aDV(anO, BRep_Tool::Pnt(aV));
    aDV -= aT * aDV.Dot(aT);
    if (aDV.Magnitude() > aD.Magnitude())
    {
      aD = aDV;
    }
  }
  const double aW = aD.Magnitude();
  if (aW < Precision::Confusion())
  {
    return;
  }
  aD /= aW;
  BRepAdaptor_Surface aBAS(theNF, false);
  if (aBAS.GetType() != GeomAbs_Plane)
  {
    return;
  }
  const gp_Pln aPln = aBAS.Plane();
  double       aU1, aU2, aVv1, aVv2;
  BRepTools::UVBounds(theNF, aU1, aU2, aVv1, aVv2);
  // Along the band, far enough for any face at its ends, not as far as the
  // grown face: a polygon's edges forty million long are lost by the
  // section (none found with the side of a cylinder).
  const double aGrow = std::min(std::max(aU2 - aU1, aVv2 - aVv1), aL + 100. * aW);
  // The strip's origin on the grown face's plane.
  double aPU, aPV;
  ElSLib::Parameters(aPln, anO, aPU, aPV);
  const gp_Pnt anOn = ElSLib::Value(aPU, aPV, aPln);
  const double aS[2] = {-aGrow, aL + aGrow}, aTt[2] = {-0.1 * aW, 1.1 * aW};
  const bool   isCCW =
    (aT ^ aD).Dot(gp_Vec(aPln.Axis().Direction())) > 0.;
  TopLoc_Location                  aLoc;
  const occ::handle<Geom_Surface>& aSurf = BRep_Tool::Surface(theNF, aLoc);
  const gp_Trsf                    aToLocal = aLoc.Transformation().Inverted();
  BRepLib_MakePolygon              aMP;
  const int aI[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
  for (int k = 0; k < 4; ++k)
  {
    const int* aIJ = aI[isCCW ? k : 3 - k];
    aMP.Add(anOn.Translated(aT * aS[aIJ[0]] + aD * aTt[aIJ[1]]).Transformed(aToLocal));
  }
  aMP.Close();
  if (!aMP.IsDone())
  {
    return;
  }
  BRepLib_MakeFace aMF(aSurf, aMP.Wire(), true);
  if (!aMF.IsDone())
  {
    return;
  }
  TopoDS_Face aNF = aMF.Face();
  aNF.Location(aLoc);
  aNF.Orientation(theNF.Orientation());
  theNF = aNF;
}

static void KeepWallInItsBand(const TopoDS_Face&        theF,
                              const BRepOffset_Analyse& theAnalyse,
                              TopoDS_Face&              theNF)
{
  KeepStripInItsBand(theF, theAnalyse, theNF);
  if (theNF.IsNull() || !IsSphereCapWall(theF, theAnalyse))
  {
    return;
  }
  double aU1, aU2, aV1, aV2, aNU1, aNU2, aNV1, aNV2;
  BRepTools::UVBounds(theF, aU1, aU2, aV1, aV2);
  BRepTools::UVBounds(theNF, aNU1, aNU2, aNV1, aNV2);
  const double aD   = 0.1 * (aV2 - aV1);
  const double aNVL = std::max(aNV1, aV1 - aD), aNVH = std::min(aNV2, aV2 + aD);
  if (aNVL == aNV1 && aNVH == aNV2)
  {
    return;
  }
  TopLoc_Location                  aLoc;
  const occ::handle<Geom_Surface>& aS = BRep_Tool::Surface(theNF, aLoc);
  BRepLib_MakeFace aMF(aS, aNU1, aNU2, aNVL, aNVH, Precision::Confusion());
  if (!aMF.IsDone())
  {
    return;
  }
  TopoDS_Face aNF = aMF.Face();
  aNF.Location(aLoc);
  aNF.Orientation(theNF.Orientation());
  theNF = aNF;
}

//=================================================================================================

void BRepOffset_Inter3d::CompletInt(const NCollection_List<TopoDS_Shape>& SetOfFaces,
                                    const BRepAlgo_Image&                 InitOffsetFace,
                                    const Message_ProgressRange&          theRange)
{
  //---------------------------------------------------------------
  // Calculate the intersections of offset faces
  // Distinction of intersection between faces // tangents.
  //---------------------------------------------------------------

  // Prepare tools for sorting the bounding boxes
  BOPTools_BoxTree aBBTree;
  aBBTree.SetSize(SetOfFaces.Extent());
  //
  NCollection_IndexedDataMap<TopoDS_Shape, Bnd_Box, TopTools_ShapeMapHasher> aMFaces;
  // Construct bounding boxes for faces and add them to the tree
  NCollection_List<TopoDS_Shape>::Iterator aItL(SetOfFaces);
  for (; aItL.More(); aItL.Next())
  {
    const TopoDS_Face& aF = TopoDS::Face(aItL.Value());
    //
    // compute bounding box
    Bnd_Box aBoxF;
    BRepBndLib::Add(aF, aBoxF);
    //
    int i = aMFaces.Add(aF, aBoxF);
    //
    aBBTree.Add(i, Bnd_Tools::Bnd2BVH(aBoxF));
  }

  // Build BVH
  aBBTree.Build();

  // Perform selection of the pairs
  BOPTools_BoxPairSelector aSelector;
  aSelector.SetBVHSets(&aBBTree, &aBBTree);
  aSelector.SetSame(true);
  aSelector.Select();
  aSelector.Sort();

  // Treat the selected pairs
  const NCollection_LinearVector<BOPTools_BoxPairSelector::PairIDs>& aPairs = aSelector.Pairs();
  const int             aNbPairs = static_cast<int>(aPairs.Size());
  Message_ProgressScope aPS(theRange, "Complete intersection", aNbPairs);
  for (int iPair = 0; iPair < aNbPairs; ++iPair, aPS.Next())
  {
    if (!aPS.More())
    {
      return;
    }
    const BOPTools_BoxPairSelector::PairIDs& aPair = aPairs[iPair];

    const TopoDS_Face& aF1 = TopoDS::Face(aMFaces.FindKey(std::min(aPair.ID1, aPair.ID2)));
    const TopoDS_Face& aF2 = TopoDS::Face(aMFaces.FindKey(std::max(aPair.ID1, aPair.ID2)));

    // intersect faces
    FaceInter(aF1, aF2, InitOffsetFace);
  }
}

//=======================================================================
// function : FaceInter
// purpose  : Performs intersection of the given faces
//=======================================================================

void BRepOffset_Inter3d::FaceInter(const TopoDS_Face&    F1,
                                   const TopoDS_Face&    F2,
                                   const BRepAlgo_Image& InitOffsetFace)
{
  NCollection_List<TopoDS_Shape> LInt1, LInt2;
  TopoDS_Edge                    NullEdge;
  TopoDS_Face                    NullFace;

  if (F1.IsSame(F2))
  {
    return;
  }
  if (IsDone(F1, F2))
  {
    return;
  }

  const TopoDS_Shape& InitF1 = InitOffsetFace.ImageFrom(F1);
  const TopoDS_Shape& InitF2 = InitOffsetFace.ImageFrom(F2);
  if (InitF1.IsSame(InitF2))
  {
    return;
  }

  bool InterPipes = (InitF2.ShapeType() == TopAbs_EDGE && InitF1.ShapeType() == TopAbs_EDGE);
  bool InterFaces = (InitF1.ShapeType() == TopAbs_FACE && InitF2.ShapeType() == TopAbs_FACE);
  NCollection_List<TopoDS_Shape> LE, LV;
  LInt1.Clear();
  LInt2.Clear();
  if (BRepOffset_Tool::FindCommonShapes(F1, F2, LE, LV) || myAsDes->HasCommonDescendant(F1, F2, LE))
  {
    //-------------------------------------------------
    // F1 and F2 share shapes.
    //-------------------------------------------------
    if (LE.IsEmpty() && !LV.IsEmpty())
    {
      if (InterPipes)
      {
        //----------------------
        // tubes share a vertex.
        //----------------------
        const TopoDS_Edge& EE1 = TopoDS::Edge(InitF1);
        const TopoDS_Edge& EE2 = TopoDS::Edge(InitF2);
        TopoDS_Vertex      VE1[2], VE2[2];
        TopExp::Vertices(EE1, VE1[0], VE1[1]);
        TopExp::Vertices(EE2, VE2[0], VE2[1]);
        TopoDS_Vertex V;
        for (int i = 0; i < 2; i++)
        {
          for (int j = 0; j < 2; j++)
          {
            if (VE1[i].IsSame(VE2[j]))
            {
              V = VE1[i];
            }
          }
        }
        if (!InitOffsetFace.HasImage(V))
        { // no sphere
          BRepOffset_Tool::PipeInter(F1, F2, LInt1, LInt2, mySide);
        }
      }
      else
      {
        //--------------------------------------------------------
        // Intersection having only common vertices
        // and supports having common edges.
        // UNSUFFICIENT, but a larger criterion shakes too
        // many sections.
        //--------------------------------------------------------
        if (InterFaces)
        {
          if (BRepOffset_Tool::FindCommonShapes(TopoDS::Face(InitF1), TopoDS::Face(InitF2), LE, LV))
          {
            if (!LE.IsEmpty())
            {
              BRepOffset_Tool::Inter3D(F1, F2, LInt1, LInt2, mySide, NullEdge, NullFace, NullFace);
            }
          }
          else
          {
            BRepOffset_Tool::Inter3D(F1, F2, LInt1, LInt2, mySide, NullEdge, NullFace, NullFace);
          }
        }
      }
    }
  }
  else
  {
    if (InterPipes)
    {
      BRepOffset_Tool::PipeInter(F1, F2, LInt1, LInt2, mySide);
    }
    else
    {
      BRepOffset_Tool::Inter3D(F1, F2, LInt1, LInt2, mySide, NullEdge, NullFace, NullFace);
    }
  }
  Store(F1, F2, LInt1, LInt2);
}

//=================================================================================================

void BRepOffset_Inter3d::ContextInter(const TopoDS_Face& theContextFace,
                                      const TopoDS_Face& theOffsetFace)
{
  if (IsDone(theContextFace, theOffsetFace))
  {
    return;
  }
  TopoDS_Face aBig;
  BRepOffset_Tool::EnLargeFace(theContextFace, aBig, false);
  NCollection_List<TopoDS_Shape> aLInt1, aLInt2;
  TopoDS_Edge                    aNullEdge;
  TopoDS_Face                    aNullFace;
  BRepOffset_Tool::Inter3D(aBig, theOffsetFace, aLInt1, aLInt2, mySide, aNullEdge, aNullFace, aNullFace);
  BRep_Builder aBB;
  for (NCollection_List<TopoDS_Shape>::Iterator it(aLInt1); it.More(); it.Next())
  {
    const TopoDS_Edge& anE = TopoDS::Edge(it.Value());
    double             aF, aL;
    if (BRep_Tool::CurveOnSurface(anE, theContextFace, aF, aL).IsNull())
    {
      const occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(anE, aBig, aF, aL);
      if (!aC2d.IsNull())
      {
        aBB.UpdateEdge(anE, aC2d, theContextFace, BRep_Tool::Tolerance(anE));
      }
    }
  }
  Store(theContextFace, theOffsetFace, aLInt1, aLInt2);
}

//=================================================================================================

void BRepOffset_Inter3d::ConnexIntByArc(const NCollection_List<TopoDS_Shape>& /*SetOfFaces*/,
                                        const TopoDS_Shape&          ShapeInit,
                                        const BRepOffset_Analyse&    Analyse,
                                        const BRepAlgo_Image&        InitOffsetFace,
                                        const Message_ProgressRange& theRange)
{
  ChFiDS_TypeOfConcavity OT = ChFiDS_Concave;
  if (mySide == TopAbs_OUT)
  {
    OT = ChFiDS_Convex;
  }
  TopExp_Explorer                Exp(ShapeInit, TopAbs_EDGE);
  NCollection_List<TopoDS_Shape> LInt1, LInt2;
  TopoDS_Face                    F1, F2;
  TopoDS_Edge                    NullEdge;
  TopoDS_Face                    NullFace;
  Message_ProgressScope          aPSOuter(theRange, nullptr, 2);
  Message_ProgressScope          aPSIntF(aPSOuter.Next(), "Intersecting offset faces", 1, true);
  //---------------------------------------------------------------------
  // etape 1 : Intersection of faces // corresponding to the initial faces
  //           separated by a concave edge if offset > 0, otherwise convex.
  //---------------------------------------------------------------------
  for (; Exp.More(); Exp.Next(), aPSIntF.Next())
  {
    if (!aPSIntF.More())
    {
      return;
    }
    const TopoDS_Edge&                           E = TopoDS::Edge(Exp.Current());
    const NCollection_List<BRepOffset_Interval>& L = Analyse.Type(E);
    if (!L.IsEmpty() && L.First().Type() == OT)
    {
      SHOW_TOPO_SHAPE(E, "InterE");
      //-----------------------------------------------------------
      // edge is of the proper type , return adjacent faces.
      //-----------------------------------------------------------
      const NCollection_List<TopoDS_Shape>& Anc = Analyse.Ancestors(E);
      if (Anc.Extent() == 2)
      {

        const TopoDS_Face& InitF1 = TopoDS::Face(Anc.First());
        const TopoDS_Face& InitF2 = TopoDS::Face(Anc.Last());
        F1                        = TopoDS::Face(InitOffsetFace.Image(InitF1).First());
        F2                        = TopoDS::Face(InitOffsetFace.Image(InitF2).First());
        if (!IsDone(F1, F2))
        {
          // Every edge of the proper type the two faces share, and the
          // section's piece near each: a cylinder's side meets the plane of
          // its end, cut by a groove across it, in two arcs, and each side of
          // the groove at each end of it. The piece nearest the first was all
          // the pair was given, and the side of the thickness made of the
          // cylinder had nothing to close it at the other.
          NCollection_List<TopoDS_Shape>                         aRefEdges;
          NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aRefMap;
          for (TopExp_Explorer aExpE(InitF1, TopAbs_EDGE); aExpE.More(); aExpE.Next())
          {
            const TopoDS_Edge&                           aE    = TopoDS::Edge(aExpE.Current());
            const NCollection_List<TopoDS_Shape>&        aAncE = Analyse.Ancestors(aE);
            const NCollection_List<BRepOffset_Interval>& aLE   = Analyse.Type(aE);
            if (aAncE.Extent() == 2 && !aLE.IsEmpty() && aLE.First().Type() == OT
                && (aAncE.First().IsSame(InitF2) || aAncE.Last().IsSame(InitF2)) && aRefMap.Add(aE))
            {
              aRefEdges.Append(aE);
            }
          }
          if (aRefEdges.Extent() > 1)
          {
            BRepOffset_Tool::Inter3D(F1, F2, LInt1, LInt2, mySide, aRefEdges, InitF1, InitF2);
          }
          else
          {
            BRepOffset_Tool::Inter3D(F1, F2, LInt1, LInt2, mySide, E, InitF1, InitF2);
          }
          SHOW_TOPO_SHAPE(InitF1, "InterInitF1");
          SHOW_TOPO_SHAPE(InitF2, "InterInitF2");
          SHOW_TOPO_SHAPE(F1, "InterF1", LInt1);
          SHOW_TOPO_SHAPE(F2, "InterF2", LInt2);
          Store(F1, F2, LInt1, LInt2);
        }
      }
    }
    else if (L.IsEmpty())
    {
      SHOW_TOPO_SHAPE(E, "NoInterE");
    }
    else
    {
      const char* name = "NoInterE_Unknown";
      switch (L.First().Type())
      {
        case ChFiDS_Concave:
          name = "NoInterE_Concave";
          break;
        case ChFiDS_Convex:
          name = "NoInterE_Convex";
          break;
        case ChFiDS_Tangential:
          name = "NoInterE_Tangential";
          break;
        case ChFiDS_FreeBound:
          name = "NoInterE_FreeBound";
          break;
        case ChFiDS_Other:
          name = "NoInterE_Other";
          break;
        case ChFiDS_Mixed:
          name = "NoInterE_Mixed";
          break;
      }
      SHOW_TOPO_SHAPE(E, name);
      const NCollection_List<TopoDS_Shape>& Anc = Analyse.Ancestors(E);
      if (Anc.Extent() == 2)
      {
        const TopoDS_Face& InitF1 = TopoDS::Face(Anc.First());
        const TopoDS_Face& InitF2 = TopoDS::Face(Anc.Last());
        SHOW_TOPO_SHAPE(InitF1, "NoInterF1_");
        SHOW_TOPO_SHAPE(InitF2, "NoInterF2_");
      }
    }
  }
  //---------------------------------------------------------------------
  // etape 2 : Intersections of tubes sharing a vertex without sphere with:
  //           - tubes on each other edge sharing the vertex
  //           - faces containing an edge connected to vertex that has no tubes.
  //---------------------------------------------------------------------
  TopoDS_Vertex                            V[2];
  NCollection_List<TopoDS_Shape>::Iterator it;
  Message_ProgressScope                    aPSIntT(aPSOuter.Next(), "Intersecting tubes", 1, true);
  for (Exp.Init(ShapeInit, TopAbs_EDGE); Exp.More(); Exp.Next(), aPSIntT.Next())
  {
    if (!aPSIntT.More())
    {
      return;
    }
    const TopoDS_Edge& E1 = TopoDS::Edge(Exp.Current());
    if (InitOffsetFace.HasImage(E1))
    {
      //---------------------------
      // E1 generated a tube.
      //---------------------------
      F1 = TopoDS::Face(InitOffsetFace.Image(E1).First());
      TopExp::Vertices(E1, V[0], V[1]);
      const NCollection_List<TopoDS_Shape>& AncE1 = Analyse.Ancestors(E1);

      for (int i = 0; i < 2; i++)
      {
        if (!InitOffsetFace.HasImage(V[i]))
        {
          //-----------------------------
          // the vertex has no sphere.
          //-----------------------------
          const NCollection_List<TopoDS_Shape>& Anc = Analyse.Ancestors(V[i]);
          NCollection_List<TopoDS_Shape>        TangOnV;
          Analyse.TangentEdges(E1, V[i], TangOnV);
          NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> MTEV;
          for (it.Initialize(TangOnV); it.More(); it.Next())
          {
            MTEV.Add(it.Value());
          }
          for (it.Initialize(Anc); it.More(); it.Next())
          {
            const TopoDS_Edge& E2 = TopoDS::Edge(it.Value());
            //  Modified by skv - Fri Jan 16 16:27:54 2004 OCC4455 Begin
            //            if (E1.IsSame(E2) || MTEV.Contains(E2)) continue;
            bool isToSkip = false;

            if (!E1.IsSame(E2))
            {
              const NCollection_List<BRepOffset_Interval>& aL = Analyse.Type(E2);

              isToSkip =
                (MTEV.Contains(E2) && (aL.IsEmpty() || (!aL.IsEmpty() && aL.First().Type() != OT)));
            }

            if (E1.IsSame(E2) || isToSkip)
            {
              continue;
            }
            //  Modified by skv - Fri Jan 16 16:27:54 2004 OCC4455 End
            if (InitOffsetFace.HasImage(E2))
            {
              //-----------------------------
              // E2 generated a tube.
              //-----------------------------
              F2 = TopoDS::Face(InitOffsetFace.Image(E2).First());
              if (!IsDone(F1, F2))
              {
                //---------------------------------------------------------------------
                // Intersection tube/tube if the edges are not tangent (AFINIR).
                //----------------------------------------------------------------------
                BRepOffset_Tool::PipeInter(F1, F2, LInt1, LInt2, mySide);
                Store(F1, F2, LInt1, LInt2);
              }
            }
            else
            {
              //-------------------------------------------------------
              // Intersection of the tube of E1 with faces //
              // to face containing E2 if they are not tangent
              // to the tube or if E2 is not a tangent edge.
              //-------------------------------------------------------
              const NCollection_List<BRepOffset_Interval>& L = Analyse.Type(E2);
              if (!L.IsEmpty() && L.First().Type() == ChFiDS_Tangential)
              {
                continue;
              }
              const NCollection_List<TopoDS_Shape>& AncE2        = Analyse.Ancestors(E2);
              bool                                  TangentFaces = false;
              if (AncE2.Extent() == 2)
              {
                TopoDS_Face InitF2 = TopoDS::Face(AncE2.First());
                TangentFaces       = (InitF2.IsSame(AncE1.First()) || InitF2.IsSame(AncE1.Last()));
                if (!TangentFaces)
                {
                  F2 = TopoDS::Face(InitOffsetFace.Image(InitF2).First());
                  if (!IsDone(F1, F2))
                  {
                    BRepOffset_Tool::Inter3D(F1,
                                             F2,
                                             LInt1,
                                             LInt2,
                                             mySide,
                                             NullEdge,
                                             NullFace,
                                             NullFace);
                    SHOW_TOPO_SHAPE(F1, "Inter1F1_", LInt1);
                    SHOW_TOPO_SHAPE(F2, "Inter1F1_", LInt2);
                    Store(F1, F2, LInt1, LInt2);
                  }
                }
                InitF2       = TopoDS::Face(AncE2.Last());
                TangentFaces = (InitF2.IsSame(AncE1.First()) || InitF2.IsSame(AncE1.Last()));
                if (!TangentFaces)
                {
                  F2 = TopoDS::Face(InitOffsetFace.Image(InitF2).First());
                  if (!IsDone(F1, F2))
                  {
                    BRepOffset_Tool::Inter3D(F1,
                                             F2,
                                             LInt1,
                                             LInt2,
                                             mySide,
                                             NullEdge,
                                             NullFace,
                                             NullFace);
                    SHOW_TOPO_SHAPE(F1, "Inter2F1_", LInt1);
                    SHOW_TOPO_SHAPE(F2, "Inter2F1_", LInt2);
                    Store(F1, F2, LInt1, LInt2);
                  }
                }
              }
            }
          }
        }
      }
    }
  }
}

//=================================================================================================

// Whether two faces lie on one plane.
static bool OnOnePlane(const TopoDS_Face& theF1, const TopoDS_Face& theF2)
{
  BRepAdaptor_Surface aS1(theF1, false), aS2(theF2, false);
  if (aS1.GetType() != GeomAbs_Plane || aS2.GetType() != GeomAbs_Plane)
  {
    return false;
  }
  const gp_Pln aP1 = aS1.Plane(), aP2 = aS2.Plane();
  return aP1.Axis().Direction().IsParallel(aP2.Axis().Direction(), Precision::Angular())
         && aP1.Distance(aP2.Location()) <= Precision::Confusion();
}

// Whether two faces on one plane face the same way.
static bool FaceTheSameWay(const TopoDS_Face& theF1, const TopoDS_Face& theF2)
{
  BRepAdaptor_Surface aS1(theF1, false), aS2(theF2, false);
  const bool isSameDir = aS1.Plane().Axis().Direction().Dot(aS2.Plane().Axis().Direction()) > 0.;
  const bool isSameOri = (theF1.Orientation() == TopAbs_REVERSED)
                         == (theF2.Orientation() == TopAbs_REVERSED);
  return isSameDir == isSameOri;
}

// Of <theEdges>, the one nearest the section edge <theSection>: the least
// distance from points along each to the section's curve over its range.
static TopoDS_Shape NearestEdge(const TopoDS_Shape&                   theSection,
                                const NCollection_List<TopoDS_Shape>& theEdges)
{
  BRepAdaptor_Curve aSC(TopoDS::Edge(theSection));
  const double      aF = aSC.FirstParameter(), aL = aSC.LastParameter();
  TopoDS_Shape      aBest;
  double            aBestD = RealLast();
  for (NCollection_List<TopoDS_Shape>::Iterator it(theEdges); it.More(); it.Next())
  {
    const TopoDS_Edge& aE = TopoDS::Edge(it.Value());
    if (BRep_Tool::Degenerated(aE))
    {
      continue;
    }
    BRepAdaptor_Curve aRC(aE);
    double            aD = RealLast();
    for (int j = 0; j <= 4; ++j)
    {
      const gp_Pnt aP =
        aRC.Value(aRC.FirstParameter() + (aRC.LastParameter() - aRC.FirstParameter()) * j / 4.);
      Extrema_ExtPC anExt(aP, aSC, aF, aL);
      if (anExt.IsDone())
      {
        for (int k = 1; k <= anExt.NbExt(); ++k)
        {
          aD = std::min(aD, anExt.SquareDistance(k));
        }
      }
      aD = std::min(aD, std::min(aP.SquareDistance(aSC.Value(aF)), aP.SquareDistance(aSC.Value(aL))));
    }
    if (aD < aBestD)
    {
      aBestD = aD;
      aBest  = aE;
    }
  }
  return aBest;
}

void BRepOffset_Inter3d::ConnexIntByInt(
  const TopoDS_Shape&                                                                  SI,
  const NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& MapSF,
  const BRepOffset_Analyse&                                                            Analyse,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&            MES,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&            Build,
  NCollection_List<TopoDS_Shape>&                                                      Failed,
  const Message_ProgressRange&                                                         theRange,
  const bool                                                                           bIsPlanar)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> VEmap;
  TopoDS_Face                                                   F1, F2, OF1, OF2, NF1, NF2;
  TopAbs_State                                                  CurSide = mySide;
  BRep_Builder                                                  B;
  bool                                                          bEdge;
  int                                                           i, aNb = 0;
  NCollection_List<TopoDS_Shape>::Iterator                      it, it1, itF1, itF2;
  //
  TopExp::MapShapes(SI, TopAbs_EDGE, VEmap);
  // The edges of the faces closing a removed face's tangent edge
  // (BRepOffset_Analyse::TreatTangentCaps) join them to their neighbours.
  for (NCollection_List<TopoDS_Shape>::Iterator itNF(Analyse.NewFaces()); itNF.More(); itNF.Next())
  {
    TopExp::MapShapes(itNF.Value(), TopAbs_EDGE, VEmap);
  }
  // Take the vertices for treatment
  Message_ProgressScope aPSOuter(theRange, nullptr, 10);
  if (bIsPlanar)
  {
    aNb = VEmap.Extent();
    for (i = 1; i <= aNb; ++i)
    {
      const TopoDS_Edge& aE    = TopoDS::Edge(VEmap(i));
      TopoDS_Shape       aFGen = Analyse.Generated(aE);
      if (!aFGen.IsNull())
      {
        TopExp::MapShapes(aFGen, TopAbs_EDGE, VEmap);
      }
    }

    // Add vertices for treatment
    TopExp::MapShapes(SI, TopAbs_VERTEX, VEmap);

    for (NCollection_List<TopoDS_Shape>::Iterator itNF(Analyse.NewFaces()); itNF.More();
         itNF.Next())
    {
      TopExp::MapShapes(itNF.Value(), TopAbs_VERTEX, VEmap);
    }
  }
  // The ends of a tangent edge between two faces of one sphere closed by a
  // wall (KeepWallInItsBand), on any shape: the face at an end may meet the
  // kept face there alone -- the flat side of a half ball in two lunes, its
  // half beside the removed lune touching the kept one at the poles only --
  // and its offset is cut by the kept face's.
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aWallEnds;
  if (!bIsPlanar)
  {
    aNb = VEmap.Extent();
    for (NCollection_List<TopoDS_Shape>::Iterator itNF(Analyse.NewFaces()); itNF.More();
         itNF.Next())
    {
      if (!IsSphereCapWall(itNF.Value(), Analyse))
      {
        continue;
      }
      for (TopExp_Explorer anExpV(SI, TopAbs_VERTEX); anExpV.More(); anExpV.Next())
      {
        const TopoDS_Shape& aV = anExpV.Current();
        if (aWallEnds.Contains(aV) || !Analyse.HasAncestor(aV))
        {
          continue;
        }
        for (it.Initialize(Analyse.Ancestors(aV)); it.More(); it.Next())
        {
          if (Analyse.HasAncestor(it.Value())
              && Analyse.Ancestors(it.Value()).First().IsSame(itNF.Value()))
          {
            aWallEnds.Add(aV);
            VEmap.Add(aV);
            break;
          }
        }
      }
    }
  }
  //
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aDMVLF1, aDMVLF2, aDMIntFF;
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aDMIntE;
  //
  if (bIsPlanar || !aWallEnds.IsEmpty())
  {
    // Find internal edges in the faces to skip them while preparing faces
    // for intersection through vertices
    NCollection_DataMap<TopoDS_Shape,
                        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>,
                        TopTools_ShapeMapHasher>
      aDMFEI;
    {
      for (TopExp_Explorer expF(SI, TopAbs_FACE); expF.More(); expF.Next())
      {
        const TopoDS_Shape& aFx = expF.Current();

        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aMEI;
        for (TopExp_Explorer expE(aFx, TopAbs_EDGE); expE.More(); expE.Next())
        {
          const TopoDS_Shape& aEx = expE.Current();
          if (aEx.Orientation() != TopAbs_FORWARD && aEx.Orientation() != TopAbs_REVERSED)
          {
            aMEI.Add(aEx);
          }
        }
        if (!aMEI.IsEmpty())
        {
          aDMFEI.Bind(aFx, aMEI);
        }
      }
    }

    // Analyze faces connected through vertices
    for (i = aNb + 1, aNb = VEmap.Extent(); i <= aNb; ++i)
    {
      if (!aPSOuter.More())
      {
        return;
      }
      const TopoDS_Shape& aS = VEmap(i);
      if (aS.ShapeType() != TopAbs_VERTEX)
      {
        continue;
      }

      // Find faces connected to the vertex
      NCollection_List<TopoDS_Shape> aLF;
      {
        const NCollection_List<TopoDS_Shape>& aLE = Analyse.Ancestors(aS);
        for (NCollection_List<TopoDS_Shape>::Iterator itLE(aLE); itLE.More(); itLE.Next())
        {
          // The end of a removed face's tangent edge also lists the edges of
          // its closure on the face at that end (TreatTangentCaps, for
          // BRepOffset_Inter2d), which do not reach it. Their faces do not
          // meet at the vertex: taken for faces that do, the wall and the
          // face at the end were intersected here as well as through their
          // edge, and their one section became two edges.
          bool isAtVertex = false;
          for (TopoDS_Iterator aItV(itLE.Value()); aItV.More() && !isAtVertex; aItV.Next())
          {
            isAtVertex = aS.IsSame(aItV.Value());
          }
          if (!isAtVertex)
          {
            continue;
          }
          const NCollection_List<TopoDS_Shape>& aLEA = Analyse.Ancestors(itLE.Value());
          for (NCollection_List<TopoDS_Shape>::Iterator itLEA(aLEA); itLEA.More(); itLEA.Next())
          {
            if (!aLF.Contains(itLEA.Value()))
            {
              aLF.Append(itLEA.Value());
            }
          }
        }
      }

      if (aLF.Extent() < 2)
      {
        continue;
      }

      // build lists of faces connected to the same vertex by looking for
      // the pairs in which the vertex is alone (not connected to shared edges)
      NCollection_List<TopoDS_Shape> aLF1, aLF2;

      it.Initialize(aLF);
      for (; it.More(); it.Next())
      {
        const TopoDS_Shape& aFV1 = it.Value();

        // get edges of first face connected to current vertex
        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>        aME;
        const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>* pF1Internal =
          aDMFEI.Seek(aFV1);
        const NCollection_List<TopoDS_Shape>* pLE1 = Analyse.Descendants(aFV1);
        if (!pLE1)
        {
          continue;
        }
        NCollection_List<TopoDS_Shape>::Iterator itLE1(*pLE1);
        for (; itLE1.More(); itLE1.Next())
        {
          const TopoDS_Shape& aE = itLE1.Value();
          if (pF1Internal && pF1Internal->Contains(aE))
          {
            break;
          }

          for (TopoDS_Iterator aItV(aE); aItV.More(); aItV.Next())
          {
            if (aS.IsSame(aItV.Value()))
            {
              aME.Add(aE);
              break;
            }
          }
        }
        if (itLE1.More())
        {
          continue;
        }

        // get to the next face in the list
        it1 = it;
        for (it1.Next(); it1.More(); it1.Next())
        {
          const TopoDS_Face& aFV2 = TopoDS::Face(it1.Value());

          const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>* pF2Internal =
            aDMFEI.Seek(aFV2);

          const NCollection_List<TopoDS_Shape>* pLE2 = Analyse.Descendants(aFV2);
          if (!pLE2)
          {
            continue;
          }
          NCollection_List<TopoDS_Shape>::Iterator itLE2(*pLE2);
          for (; itLE2.More(); itLE2.Next())
          {
            const TopoDS_Shape& aEV2 = itLE2.Value();
            if (!aME.Contains(aEV2))
            {
              continue;
            }

            if (pF2Internal && pF2Internal->Contains(aEV2))
            {
              // Avoid intersection of faces connected by internal edge
              break;
            }

            if (Analyse.HasAncestor(aEV2) && Analyse.Ancestors(aEV2).Extent() == 2)
            {
              // Faces will be intersected through the edge
              break;
            }
          }

          if (!itLE2.More())
          {
            // Two faces meeting at the vertex alone are intersected there --
            // unless one of them only carries on, in its own plane, a face
            // the other already meets along an edge at the vertex: a box
            // fused of two and not refined, every face across the joint in
            // two coplanar pieces. Their offsets lie on one plane, the
            // section is the one through that edge again, and with both the
            // face had two edges on one line, one of them running on past
            // the joint: no wire closed, and the face was never built.
            auto carriesOn = [&](const TopoDS_Shape& theA, const TopoDS_Shape& theB) {
              const NCollection_List<TopoDS_Shape>* pLEA = Analyse.Descendants(theA);
              if (!pLEA || !MapSF.IsBound(theB))
              {
                return false;
              }
              const TopoDS_Face aOB = TopoDS::Face(MapSF(theB).Face());
              for (NCollection_List<TopoDS_Shape>::Iterator itC(aLF); itC.More(); itC.Next())
              {
                const TopoDS_Shape& aFC = itC.Value();
                if (aFC.IsSame(theA) || aFC.IsSame(theB) || !MapSF.IsBound(aFC))
                {
                  continue;
                }
                const NCollection_List<TopoDS_Shape>* pLEC = Analyse.Descendants(aFC);
                if (!pLEC)
                {
                  continue;
                }
                bool isShared = false;
                for (NCollection_List<TopoDS_Shape>::Iterator itEA(*pLEA);
                     itEA.More() && !isShared;
                     itEA.Next())
                {
                  const TopoDS_Shape& aEA = itEA.Value();
                  if (!pLEC->Contains(aEA) || !Analyse.HasAncestor(aEA)
                      || Analyse.Ancestors(aEA).Extent() != 2)
                  {
                    continue;
                  }
                  for (TopoDS_Iterator aItV(aEA); aItV.More() && !isShared; aItV.Next())
                  {
                    isShared = aS.IsSame(aItV.Value());
                  }
                }
                if (isShared && OnOnePlane(TopoDS::Face(MapSF(aFC).Face()), aOB))
                {
                  return true;
                }
              }
              return false;
            };
            // At the end of a wall on a sphere the face has no other way to
            // the kept face's section: it takes it from the face it carries
            // on (below, as a face on that plane).
            // This too is for the loops. Where BuildSplitsOfExtendedFaces
            // makes the pieces every pair that meets is intersected: a U
            // whose faces are split, six of them moved by 3 and by 2 (OCCT's
            // shape_type_i_c_multi B9), was not made without the section
            // left out here.
            if (!BRepOffset_IsBySplits() && !aWallEnds.Contains(aS)
                && (carriesOn(aFV1, aFV2) || carriesOn(aFV2, aFV1)))
            {
              continue;
            }
            aLF1.Append(aFV1);
            aLF2.Append(aFV2);
          }
        }
      }
      //
      if (aLF1.Extent())
      {
        aDMVLF1.Bind(aS, aLF1);
        aDMVLF2.Bind(aS, aLF2);
      }
    }
  }
  //
  // Edges given their own pieces of a section made for another edge the
  // same two faces share.
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aOwnPieces;
  aNb = VEmap.Extent();
  Message_ProgressScope aPSInter(aPSOuter.Next(8), "Intersecting offset faces", aNb);
  for (i = 1; i <= aNb; ++i, aPSInter.Next())
  {
    if (!aPSInter.More())
    {
      return;
    }
    const TopoDS_Shape& aS = VEmap(i);
    //
    TopoDS_Edge                    E;
    NCollection_List<TopoDS_Shape> aLF1, aLF2;
    //
    bEdge = (aS.ShapeType() == TopAbs_EDGE);
    if (bEdge)
    {
      // faces connected by the edge
      E = *(TopoDS_Edge*)&aS;
      //
      const NCollection_List<BRepOffset_Interval>& L = Analyse.Type(E);
      if (L.IsEmpty())
      {
        continue;
      }
      //
      ChFiDS_TypeOfConcavity OT = L.First().Type();
      if (OT != ChFiDS_Convex && OT != ChFiDS_Concave)
      {
        continue;
      }
      //
      if (OT == ChFiDS_Concave)
      {
        CurSide = TopAbs_IN;
      }
      else
      {
        CurSide = TopAbs_OUT;
      }
      //-----------------------------------------------------------
      // edge is of the proper type, return adjacent faces.
      //-----------------------------------------------------------
      const NCollection_List<TopoDS_Shape>& Anc = Analyse.Ancestors(E);
      if (Anc.Extent() != 2)
      {
        continue;
      }
      //
      F1 = TopoDS::Face(Anc.First());
      F2 = TopoDS::Face(Anc.Last());
      //
      aLF1.Append(F1);
      aLF2.Append(F2);
    }
    else
    {
      if (!aDMVLF1.IsBound(aS))
      {
        continue;
      }
      //
      aLF1 = aDMVLF1.Find(aS);
      aLF2 = aDMVLF2.Find(aS);
      //
      CurSide = mySide;
    }
    //
    itF1.Initialize(aLF1);
    itF2.Initialize(aLF2);
    for (; itF1.More() && itF2.More(); itF1.Next(), itF2.Next())
    {
      F1 = TopoDS::Face(itF1.Value());
      F2 = TopoDS::Face(itF2.Value());
      //
      OF1 = TopoDS::Face(MapSF(F1).Face());
      OF2 = TopoDS::Face(MapSF(F2).Face());
      if (!MES.IsBound(OF1))
      {
        bool enlargeU      = true;
        bool enlargeVfirst = true, enlargeVlast = true;
        BRepOffset_Tool::CheckBounds(F1, Analyse, enlargeU, enlargeVfirst, enlargeVlast);
        BRepOffset_Tool::EnLargeFace(OF1, NF1, true, true, enlargeU, enlargeVfirst, enlargeVlast, 3);
        KeepWallInItsBand(F1, Analyse, NF1);
        MES.Bind(OF1, NF1);
      }
      else
      {
        NF1 = TopoDS::Face(MES(OF1));
      }
      //
      if (!MES.IsBound(OF2))
      {
        bool enlargeU      = true;
        bool enlargeVfirst = true, enlargeVlast = true;
        BRepOffset_Tool::CheckBounds(F2, Analyse, enlargeU, enlargeVfirst, enlargeVlast);
        BRepOffset_Tool::EnLargeFace(OF2, NF2, true, true, enlargeU, enlargeVfirst, enlargeVlast, 3);
        KeepWallInItsBand(F2, Analyse, NF2);
        MES.Bind(OF2, NF2);
      }
      else
      {
        NF2 = TopoDS::Face(MES(OF2));
      }
      //
      if (!bEdge && !IsDone(NF1, NF2) && !BRepOffset_IsBySplits())
      {
        // Two faces meeting at a vertex alone, one of them on the plane of a
        // face the other is cut by already: their section is that edge, and
        // the face takes it rather than a second edge on the same line -- a
        // box fused of two, one piece of its top removed: the closure of the
        // removed piece's tangent edge runs a thickness into it, and the
        // side beside it meets the other piece of the top there, on the line
        // where the side beyond the joint meets that piece.
        // That is for the loops. Where BuildSplitsOfExtendedFaces makes the
        // pieces every pair is intersected itself: a box's top in nine
        // coplanar faces, eight moved out by 1 and the middle one told to
        // stay, lost its pocket by the edge taken here -- 600 for 596.
        NCollection_List<TopoDS_Shape> aLShared;
        TopoDS_Face                    aTaker;
        for (int k = 0; k < 2 && aLShared.IsEmpty(); ++k)
        {
          const TopoDS_Face& aFP = k == 0 ? NF1 : NF2;
          const TopoDS_Face& aFQ = k == 0 ? NF2 : NF1;
          for (it.Initialize(myAsDes->Descendant(aFQ)); it.More(); it.Next())
          {
            const TopoDS_Shape& aNE = it.Value();
            if (aNE.ShapeType() != TopAbs_EDGE || !myAsDes->HasAscendant(aNE))
            {
              continue;
            }
            for (it1.Initialize(myAsDes->Ascendant(aNE)); it1.More(); it1.Next())
            {
              const TopoDS_Shape& aFX = it1.Value();
              if (aFX.ShapeType() != TopAbs_FACE || aFX.IsSame(aFQ) || aFX.IsSame(aFP)
                  || !OnOnePlane(TopoDS::Face(aFX), aFP)
                  || !FaceTheSameWay(TopoDS::Face(aFX), aFP))
              {
                continue;
              }
              // The edge as the face on the same plane holds it.
              for (NCollection_List<TopoDS_Shape>::Iterator itX(myAsDes->Descendant(aFX));
                   itX.More();
                   itX.Next())
              {
                if (itX.Value().IsSame(aNE))
                {
                  aLShared.Append(itX.Value());
                  aTaker = aFP;
                  break;
                }
              }
              break;
            }
          }
        }
        if (!aLShared.IsEmpty())
        {
          SHOW_TOPO_SHAPE(aTaker, "InterSharedOnPlane", aLShared);
          myTouched.Add(aTaker);
          myAsDes->Add(aTaker, aLShared);
          SetDone(NF1, NF2);
          TopoDS_Compound C;
          B.MakeCompound(C);
          if (Build.IsBound(aS))
          {
            for (TopExp_Explorer aExp(Build(aS), TopAbs_EDGE); aExp.More(); aExp.Next())
            {
              B.Add(C, aExp.Current());
            }
          }
          for (it.Initialize(aLShared); it.More(); it.Next())
          {
            B.Add(C, it.Value());
          }
          Build.Bind(aS, C);
          continue;
        }
      }
      // Both ends of a wall on a sphere (KeepWallInItsBand) may meet one
      // face, the flat side of a half ball in two lunes: the section there
      // is a piece at each end, and each end takes its own.
      if (!IsDone(NF1, NF2)
          || (bEdge && (IsSphereCapWall(F1, Analyse) || IsSphereCapWall(F2, Analyse))))
      {
        NCollection_List<TopoDS_Shape> LInt1, LInt2;
        // Every edge of the same type the two faces share, and the piece of
        // the section near each, as ConnexIntByArc gives them: a cylinder's
        // side and the wall of a step cut off it, or a groove across its end,
        // meet in two edges apart, and the pair is intersected once. (The
        // wall on a sphere above takes its ends one by one.)
        NCollection_List<TopoDS_Shape> aRefEdges;
        if (bEdge && !IsSphereCapWall(F1, Analyse) && !IsSphereCapWall(F2, Analyse))
        {
          const ChFiDS_TypeOfConcavity aOT = Analyse.Type(E).First().Type();
          NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aRefMap;
          for (TopExp_Explorer aExpE(F1, TopAbs_EDGE); aExpE.More(); aExpE.Next())
          {
            const TopoDS_Edge&                           aE    = TopoDS::Edge(aExpE.Current());
            const NCollection_List<TopoDS_Shape>&        aAncE = Analyse.Ancestors(aE);
            const NCollection_List<BRepOffset_Interval>& aLE   = Analyse.Type(aE);
            if (aAncE.Extent() == 2 && !aLE.IsEmpty() && aLE.First().Type() == aOT
                && (aAncE.First().IsSame(F2) || aAncE.Last().IsSame(F2)) && aRefMap.Add(aE))
            {
              aRefEdges.Append(aE);
            }
          }
        }
        if (aRefEdges.Extent() > 1)
        {
          BRepOffset_Tool::Inter3D(NF1, NF2, LInt1, LInt2, CurSide, aRefEdges, F1, F2);
        }
        else
        {
          BRepOffset_Tool::Inter3D(NF1, NF2, LInt1, LInt2, CurSide, E, F1, F2);
        }
        SetDone(NF1, NF2);
        BRepOffset_Tool::StartSectionsFarFrom(bEdge ? TopoDS_Shape(E) : aS, NF1, NF2, LInt1, LInt2);
        if (!LInt1.IsEmpty())
        {
          Store(NF1, NF2, LInt1, LInt2);
          //
          TopoDS_Compound C;
          B.MakeCompound(C);
          //
          if (Build.IsBound(aS))
          {
            const TopoDS_Shape& aSE = Build(aS);
            TopExp_Explorer     aExp(aSE, TopAbs_EDGE);
            for (; aExp.More(); aExp.Next())
            {
              const TopoDS_Shape& aNE = aExp.Current();
              B.Add(C, aNE);
            }
          }
          //
          // With several edges shared, each takes the pieces nearest it, not
          // all of them: the edges' images are what the faces' new edges are
          // cut by (BRepOffset_Inter2d::ConnexIntByInt), and the side's offset
          // cut by the far piece at both ends of the step loses its half.
          NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> anOwner;
          if (aRefEdges.Extent() > 1)
          {
            for (it.Initialize(LInt1); it.More(); it.Next())
            {
              const TopoDS_Shape aN = NearestEdge(it.Value(), aRefEdges);
              anOwner.Bind(it.Value(), aN.IsNull() ? aS : aN);
            }
            // A section in one piece, the whole circle two arcs lie on, is
            // all of theirs: shared out only if each edge has a piece.
            NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aHas;
            for (NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator
                   itW(anOwner);
                 itW.More();
                 itW.Next())
            {
              aHas.Add(itW.Value());
            }
            if (aHas.Extent() < aRefEdges.Extent())
            {
              anOwner.Clear();
            }
          }
          NCollection_List<TopoDS_Shape> anOwners;
          anOwners.Append(aS);
          for (NCollection_List<TopoDS_Shape>::Iterator itR(aRefEdges); itR.More(); itR.Next())
          {
            bool isOwner = false;
            for (it.Initialize(LInt1); it.More() && !isOwner; it.Next())
            {
              isOwner = anOwner.IsBound(it.Value()) && anOwner(it.Value()).IsSame(itR.Value());
            }
            if (isOwner && !itR.Value().IsSame(aS))
            {
              anOwners.Append(itR.Value());
              aOwnPieces.Add(itR.Value());
            }
          }
          for (NCollection_List<TopoDS_Shape>::Iterator itO(anOwners); itO.More(); itO.Next())
          {
            const TopoDS_Shape& aO = itO.Value();
            TopoDS_Compound     aC;
            B.MakeCompound(aC);
            if (!aO.IsSame(aS))
            {
              if (Build.IsBound(aO))
              {
                for (TopExp_Explorer aExp(Build(aO), TopAbs_EDGE); aExp.More(); aExp.Next())
                {
                  B.Add(aC, aExp.Current());
                }
              }
            }
            TopoDS_Compound& aCO = aO.IsSame(aS) ? C : aC;
            for (it.Initialize(LInt1); it.More(); it.Next())
            {
              const TopoDS_Shape& aNE = it.Value();
              if (anOwner.IsBound(aNE) ? !anOwner(aNE).IsSame(aO) : !aO.IsSame(aS))
              {
                continue;
              }
              B.Add(aCO, aNE);
              //
              // keep connection from new edge to shape from which it was created
              NCollection_List<TopoDS_Shape>* pLS =
                &aDMIntE(aDMIntE.Add(aNE, NCollection_List<TopoDS_Shape>()));
              pLS->Append(aO);
              // keep connection to faces created the edge as well
              NCollection_List<TopoDS_Shape>* pLFF = aDMIntFF.ChangeSeek(aNE);
              if (!pLFF)
              {
                pLFF = aDMIntFF.Bound(aNE, NCollection_List<TopoDS_Shape>());
                pLFF->Append(F1);
                pLFF->Append(F2);
              }
            }
            SHOW_TOPO_SHAPE(aO, "OwnPiecesOf");
            SHOW_TOPO_SHAPE(aCO, "OwnPieces");
            Build.Bind(aO, aCO);
          }
        }
        else
        {
          Failed.Append(aS);
        }
      }
      else
      { // IsDone(NF1,NF2)
        // An edge given its own pieces with the first of the pair's edges.
        if (aOwnPieces.Contains(aS))
        {
          continue;
        }
        //  Modified by skv - Fri Dec 26 12:20:13 2003 OCC4455 Begin
        const NCollection_List<TopoDS_Shape>& aLInt1 = myAsDes->Descendant(NF1);
        const NCollection_List<TopoDS_Shape>& aLInt2 = myAsDes->Descendant(NF2);

        if (!aLInt1.IsEmpty())
        {
          TopoDS_Compound C;
          B.MakeCompound(C);
          //
          if (Build.IsBound(aS))
          {
            const TopoDS_Shape& aSE = Build(aS);
            TopExp_Explorer     aExp(aSE, TopAbs_EDGE);
            for (; aExp.More(); aExp.Next())
            {
              const TopoDS_Shape& aNE = aExp.Current();
              B.Add(C, aNE);
            }
          }
          //
          for (it.Initialize(aLInt1); it.More(); it.Next())
          {
            const TopoDS_Shape& anE1 = it.Value();
            //
            for (it1.Initialize(aLInt2); it1.More(); it1.Next())
            {
              const TopoDS_Shape& anE2 = it1.Value();
              if (anE1.IsSame(anE2))
              {
                B.Add(C, anE1);
                //
                NCollection_List<TopoDS_Shape>* pLS = aDMIntE.ChangeSeek(anE1);
                if (pLS)
                {
                  pLS->Append(aS);
                }
              }
            }
          }
          Build.Bind(aS, C);
        }
        else
        {
          Failed.Append(aS);
        }
      }
    }
    //  Modified by skv - Fri Dec 26 12:20:14 2003 OCC4455 End
  }
  //
  // create unique intersection for each localized shared part
  aNb = aDMIntE.Extent();
  Message_ProgressScope aPSPostTreat(aPSOuter.Next(2), "Creating unique intersection", aNb);
  for (i = 1; i <= aNb; ++i, aPSPostTreat.Next())
  {
    if (!aPSPostTreat.More())
    {
      return;
    }
    const NCollection_List<TopoDS_Shape>& aLS = aDMIntE(i);
    if (aLS.Extent() < 2)
    {
      continue;
    }
    //
    // intersection edge
    const TopoDS_Edge& aE = TopoDS::Edge(aDMIntE.FindKey(i));
    // faces created the edge
    const NCollection_List<TopoDS_Shape>& aLFF = aDMIntFF.Find(aE);
    const TopoDS_Shape&                   aF1  = aLFF.First();
    const TopoDS_Shape&                   aF2  = aLFF.Last();

    // Build really localized blocks from the original shapes in <aLS>:
    // 1. Find edges from original faces connected to two or more shapes in <aLS>;
    // 2. Make connexity blocks from edges in <aLS> and found connection edges;
    // 3. Check if the vertices from <aLS> are not connected by these connection edges:
    //    a. If so - add these vertices to Connexity Block containing the corresponding
    //       connexity edge;
    //    b. If not - add this vertex to list of connexity blocks
    // 4. Create unique intersection edge for each connexity block

    // list of vertices
    NCollection_List<TopoDS_Shape> aLV;
    // compound of edges to build connexity blocks
    TopoDS_Compound aCE;
    B.MakeCompound(aCE);
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aMS;
    NCollection_List<TopoDS_Shape>::Iterator               aItLS(aLS);
    for (; aItLS.More(); aItLS.Next())
    {
      const TopoDS_Shape& aS = aItLS.Value();
      aMS.Add(aS);
      if (aS.ShapeType() == TopAbs_EDGE)
      {
        B.Add(aCE, aS);
      }
      else
      {
        aLV.Append(aS);
      }
    }
    //
    // look for additional edges to connect the shared parts
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aMEConnection;
    for (int j = 0; j < 2; ++j)
    {
      const TopoDS_Shape& aF = !j ? aF1 : aF2;
      //
      TopExp_Explorer aExp(aF, TopAbs_EDGE);
      for (; aExp.More(); aExp.Next())
      {
        const TopoDS_Shape& aEF = aExp.Current();
        if (aMS.Contains(aEF) || aMEConnection.Contains(aEF))
        {
          continue;
        }
        //
        TopoDS_Vertex aV1, aV2;
        TopExp::Vertices(TopoDS::Edge(aEF), aV1, aV2);
        //
        // find parts to which the edge is connected
        int iCounter = 0;
        aItLS.Initialize(aLS);
        for (; aItLS.More(); aItLS.Next())
        {
          const TopoDS_Shape& aS = aItLS.Value();
          // iterator is not suitable here, because aS may be a vertex
          TopExp_Explorer aExpV(aS, TopAbs_VERTEX);
          for (; aExpV.More(); aExpV.Next())
          {
            const TopoDS_Shape& aV = aExpV.Current();
            if (aV.IsSame(aV1) || aV.IsSame(aV2))
            {
              ++iCounter;
              break;
            }
          }
        }
        //
        if (iCounter >= 2)
        {
          B.Add(aCE, aEF);
          aMEConnection.Add(aEF);
        }
      }
    }
    //
    NCollection_List<TopoDS_Shape> aLCBE;
    BOPTools_AlgoTools::MakeConnexityBlocks(aCE, TopAbs_VERTEX, TopAbs_EDGE, aLCBE);
    //
    // create connexity blocks for alone vertices
    NCollection_List<TopoDS_Shape>           aLCBV;
    NCollection_List<TopoDS_Shape>::Iterator aItLV(aLV);
    for (; aItLV.More(); aItLV.Next())
    {
      const TopoDS_Shape& aV = aItLV.Value();
      // check if this vertex is contained in some connexity block of edges
      NCollection_List<TopoDS_Shape>::Iterator aItLCB(aLCBE);
      for (; aItLCB.More(); aItLCB.Next())
      {
        TopoDS_Shape&   aCB = aItLCB.ChangeValue();
        TopExp_Explorer aExpV(aCB, TopAbs_VERTEX);
        for (; aExpV.More(); aExpV.Next())
        {
          if (aV.IsSame(aExpV.Current()))
          {
            B.Add(aCB, aV);
            break;
          }
        }
        if (aExpV.More())
        {
          break;
        }
      }
      //
      if (!aItLCB.More())
      {
        TopoDS_Compound aCV;
        B.MakeCompound(aCV);
        B.Add(aCV, aV);
        aLCBV.Append(aCV);
      }
    }
    //
    aLCBE.Append(aLCBV);
    //
    if (aLCBE.Extent() == 1)
    {
      continue;
    }
    //
    const TopoDS_Shape& aNF1 = MES(MapSF(aF1).Face());
    const TopoDS_Shape& aNF2 = MES(MapSF(aF2).Face());
    //
    NCollection_List<TopoDS_Shape>::Iterator aItLCB(aLCBE);
    for (aItLCB.Next(); aItLCB.More(); aItLCB.Next())
    {
      // make new edge with different tedge instance
      TopoDS_Edge   aNewEdge;
      TopoDS_Vertex aV1, aV2;
      double        aT1, aT2;
      //
      TopExp::Vertices(aE, aV1, aV2);
      BRep_Tool::Range(aE, aT1, aT2);
      //
      BOPTools_AlgoTools::MakeSplitEdge(aE, aV1, aT1, aV2, aT2, aNewEdge);
      //
      myAsDes->Add(aNF1, aNewEdge);
      myAsDes->Add(aNF2, aNewEdge);
      //
      const TopoDS_Shape& aCB = aItLCB.Value();
      TopoDS_Iterator     aItCB(aCB);
      for (; aItCB.More(); aItCB.Next())
      {
        const TopoDS_Shape& aS = aItCB.Value();
        if (aMEConnection.Contains(aS))
        {
          continue;
        }
        TopoDS_Shape& aCI = Build.ChangeFind(aS);
        //
        TopoDS_Compound aNewCI;
        B.MakeCompound(aNewCI);
        TopExp_Explorer aExp(aCI, TopAbs_EDGE);
        for (; aExp.More(); aExp.Next())
        {
          const TopoDS_Shape& aSx = aExp.Current();
          if (!aSx.IsSame(aE))
          {
            B.Add(aNewCI, aSx);
          }
        }
        B.Add(aNewCI, aNewEdge);
        aCI = aNewCI;
      }
    }
  }
}

//=================================================================================================

// Whether two edges run the same way, each as its orientation has it: their
// tangents where they come nearest each other.
// Not the tangent of <theE> at its middle against that of <theRef> at the
// extremum nearest to it: a section can be most of a circle of which the
// reference follows a part, its middle then lies across the circle from the
// reference, and the extremum found there is the farthest point, where the
// two run opposite ways. How the circle is cut, and so where its middle
// falls, depends on how the shape lies in space: half of a sphere's cap,
// its bottom removed inward with the Intersection join, was 22.043 as made
// and a valid solid of 11.598 turned by 40 degrees.
static bool RunTheSameWay(const TopoDS_Edge& theE, const TopoDS_Edge& theRef)
{
  BRepAdaptor_Curve aC(theE), aRef(theRef);
  const int         aNb   = 32;
  double            aBest = RealLast();
  double            aTE   = (aC.FirstParameter() + aC.LastParameter()) / 2.;
  double            aTR   = (aRef.FirstParameter() + aRef.LastParameter()) / 2.;
  std::vector<gp_Pnt> aRefPnts;
  for (int j = 0; j <= aNb; ++j)
  {
    aRefPnts.push_back(aRef.Value(aRef.FirstParameter()
                                  + (aRef.LastParameter() - aRef.FirstParameter()) * j / aNb));
  }
  for (int i = 0; i <= aNb; ++i)
  {
    const double aT = aC.FirstParameter() + (aC.LastParameter() - aC.FirstParameter()) * i / aNb;
    const gp_Pnt aP = aC.Value(aT);
    for (int j = 0; j <= aNb; ++j)
    {
      const double aD2 = aP.SquareDistance(aRefPnts[j]);
      if (aD2 < aBest)
      {
        aBest = aD2;
        aTE   = aT;
        aTR   = aRef.FirstParameter() + (aRef.LastParameter() - aRef.FirstParameter()) * j / aNb;
      }
    }
  }
  gp_Pnt aP, aPR;
  gp_Vec aD, aDR;
  aC.D1(aTE, aP, aD);
  aRef.D1(aTR, aPR, aDR);
  if (theE.Orientation() == TopAbs_REVERSED)
  {
    aD.Reverse();
  }
  if (theRef.Orientation() == TopAbs_REVERSED)
  {
    aDR.Reverse();
  }
  return aD.Dot(aDR) >= 0.;
}

//=======================================================================
// function : MapFreeBounds
// purpose  : The edges of the removed faces that no other face shares: the
//            boundary of an open shell (the analysis knows the faces that
//            stay only). Such an edge bounds no material, so it has no place
//            in a removed face's loop; stretched and kept there, the loop
//            closed it into a wire round everything else, and the nesting of
//            the wires came out a step off -- a pocket's wall and floor, as
//            an open shell with the top beside it: the top's piece between
//            the rim and the offset rim was never built.
//=======================================================================
static void MapFreeBounds(
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theContextFaces,
  const BRepOffset_Analyse&                                            theAnalyse,
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>&              theFree)
{
  NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> aCount;
  for (int i = 1; i <= theContextFaces.Extent(); ++i)
  {
    const TopoDS_Face&                                     aF = TopoDS::Face(theContextFaces(i));
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
    for (TopExp_Explorer anExp(aF, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const TopoDS_Edge& anE = TopoDS::Edge(anExp.Current());
      if (!aSeen.Add(anE))
      {
        continue;
      }
      if (BRep_Tool::IsClosed(anE, aF) || BRep_Tool::Degenerated(anE))
      {
        aCount.Bind(anE, 2);
        continue;
      }
      if (int* aN = aCount.ChangeSeek(anE))
      {
        ++*aN;
      }
      else
      {
        aCount.Bind(anE, 1);
      }
    }
  }
  for (NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher>::Iterator anIt(aCount);
       anIt.More();
       anIt.Next())
  {
    if (anIt.Value() == 1 && !theAnalyse.HasAncestor(anIt.Key()))
    {
      theFree.Add(anIt.Key());
    }
  }
}

namespace
{
struct TurnShare
{
  double        First, Last;
  TopoDS_Vertex V1, V2;
};
} // namespace

static void ShareArcs(
  const NCollection_IndexedDataMap<TopoDS_Shape,
                                   NCollection_List<TopoDS_Shape>,
                                   TopTools_ShapeMapHasher>&                       aByFace,
  NCollection_DataMap<TopoDS_Shape, TurnShare, TopTools_ShapeMapHasher>&           theShares,
  const NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>* theCapOf = nullptr);

//=======================================================================
// function : ShareSection
// purpose  : A cap's section with an offset face that is one closed edge --
//            the whole circle the offsets of the caps' arcs lie on (a groove
//            across a cylinder's end, both sides of it removed) -- given out
//            to <theOwners>, the cap's edges on that face: each the piece of
//            the circle from the gap before its arc to the gap after it
//            (ShareArcs), ending on the vertices the caps beyond take too.
//            Given whole, the circle lay on the other caps' pieces and the
//            offset face's loops took the slivers between them.
//=======================================================================
static bool ShareSection(
  const TopoDS_Edge&                                                                   theSec,
  const NCollection_List<TopoDS_Shape>&                                                theOwners,
  const TopoDS_Shape&                                                                  theF,
  const NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theMapSF,
  const NCollection_DataMap<TopoDS_Shape, TurnShare, TopTools_ShapeMapHasher>&         theShares,
  NCollection_List<TopoDS_Shape>&                                                      thePieces)
{
  double                        aF, aL;
  const occ::handle<Geom_Curve> aC = BRep_Tool::Curve(theSec, aF, aL);
  if (aC.IsNull() || !aC->IsPeriodic() || theOwners.IsEmpty())
  {
    return false;
  }
  const double aP     = aC->Period();
  const double aTolPC = GeomAdaptor_Curve(aC).Resolution(BRep_Tool::Tolerance(theSec) + 1.e-7);
  if (std::abs(aL - aF - aP) > aTolPC)
  {
    return false;
  }
  auto aMod = [aP](double theU) {
    double aU = std::fmod(theU, aP);
    return aU < 0. ? aU + aP : aU;
  };
  auto aParam = [&aC](const gp_Pnt& theP, double& theU) {
    GeomAPI_ProjectPointOnCurve aProj(theP, aC);
    if (aProj.NbPoints() == 0)
    {
      return false;
    }
    theU = aProj.LowerDistanceParameter();
    return true;
  };
  NCollection_List<TopoDS_Shape> aPieces;
  for (NCollection_List<TopoDS_Shape>::Iterator it(theOwners); it.More(); it.Next())
  {
    const TopoDS_Shape aOE  = theMapSF(theF).Generated(it.Value());
    const TurnShare*   aShr = aOE.IsNull() ? nullptr : theShares.Seek(aOE);
    if (aShr == nullptr)
    {
      return false;
    }
    BRepAdaptor_Curve aCO(TopoDS::Edge(aOE));
    double            u1, u2, um;
    if (!aParam(BRep_Tool::Pnt(aShr->V1), u1) || !aParam(BRep_Tool::Pnt(aShr->V2), u2)
        || !aParam(aCO.Value(0.5 * (aCO.FirstParameter() + aCO.LastParameter())), um))
    {
      return false;
    }
    // The piece holding the arc's middle, the way the section runs.
    TopoDS_Vertex aV1 = aShr->V1, aV2 = aShr->V2;
    double        aS  = aF + aMod(u1 - aF), aLen = aMod(u2 - u1);
    if (aMod(um - u1) > aLen)
    {
      std::swap(aV1, aV2);
      aS   = aF + aMod(u2 - aF);
      aLen = aMod(u1 - u2);
    }
    if (aLen < aTolPC)
    {
      return false;
    }
    TopoDS_Edge aNE = TopoDS::Edge(theSec.EmptyCopied().Oriented(TopAbs_FORWARD));
    BRep_Builder aBB;
    aBB.Range(aNE, aS, aS + aLen);
    aBB.Add(aNE, aV1.Oriented(TopAbs_FORWARD));
    aBB.Add(aNE, aV2.Oriented(TopAbs_REVERSED));
    aBB.UpdateVertex(aV1, aS, aNE, BRep_Tool::Tolerance(aV1));
    aBB.UpdateVertex(aV2, aS + aLen, aNE, BRep_Tool::Tolerance(aV2));
    aPieces.Append(aNE);
  }
  thePieces = aPieces;
  return true;
}

//=================================================================================================

void BRepOffset_Inter3d::ContextIntByInt(
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& ContextFaces,
  const bool                                                           _ExtentContext,
  const NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& MapSF,
  const BRepOffset_Analyse&                                                            Analyse,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&            MES,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&            Build,
  NCollection_List<TopoDS_Shape>&                                                      Failed,
  const Message_ProgressRange&                                                         theRange,
  const bool                                                                           bIsPlanar)
{
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> MV;
  TopExp_Explorer                                        exp;
  TopoDS_Face                                            OF, NF, WCF;
  TopoDS_Edge                                            OE;
  TopoDS_Compound                                        C;
  BRep_Builder                                           B;
  NCollection_List<TopoDS_Shape>::Iterator               it, itF;
  int                                                    i, j, aNb, aNbVE;
  bool                                                   bEdge;

  // Not extent context (used to be the case for inward offset) does not work,
  // so force it to true
  (void)_ExtentContext;
  bool ExtentContext = true;

  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aFree;
  MapFreeBounds(ContextFaces, Analyse, aFree);

  // The offsets of the caps' arcs, by the offset face they lie on, shared
  // out as ContextIntByArc shares them (ShareTurns).
  NCollection_DataMap<TopoDS_Shape, TurnShare, TopTools_ShapeMapHasher> aShares;
  {
    NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
                                                           aByFace;
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>                   aSeen;
    NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aCapOf;
    for (i = 1; i <= ContextFaces.Extent(); ++i)
    {
      const TopoDS_Face& aCF = TopoDS::Face(ContextFaces(i));
      for (exp.Init(aCF, TopAbs_EDGE); exp.More(); exp.Next())
      {
        const TopoDS_Edge& aE = TopoDS::Edge(exp.Current());
        if (!Analyse.HasAncestor(aE) || !Analyse.EdgeReplacement(aCF, aE).IsSame(aE))
        {
          continue;
        }
        const TopoDS_Shape& aF = Analyse.Ancestors(aE).First();
        if (!MapSF.IsBound(aF))
        {
          continue;
        }
        const TopoDS_Shape aOE = MapSF(aF).Generated(aE);
        if (aOE.IsNull() || aOE.ShapeType() != TopAbs_EDGE || !aSeen.Add(aOE))
        {
          continue;
        }
        TopoDS_Vertex aV1, aV2;
        TopExp::Vertices(TopoDS::Edge(aOE), aV1, aV2);
        if (aV1.IsNull() || aV2.IsNull() || aV1.IsSame(aV2)
            || !BRepAdaptor_Curve(TopoDS::Edge(aOE)).IsPeriodic())
        {
          continue;
        }
        const TopoDS_Shape& aOF = MapSF(aF).Face();
        if (!aByFace.Contains(aOF))
        {
          aByFace.Add(aOF, NCollection_List<TopoDS_Shape>());
        }
        aByFace.ChangeFromKey(aOF).Append(aOE);
        aCapOf.Bind(aOE, aCF);
      }
    }
    ShareArcs(aByFace, aShares, &aCapOf);
  }

  aNb = ContextFaces.Extent();
  for (i = 1; i <= aNb; i++)
  {
    const TopoDS_Face& CF = TopoDS::Face(ContextFaces(i));
    myTouched.Add(CF);
    if (ExtentContext)
    {
      // Taken round as far as the Arc join's stop face is
      // (BRepOffset_Tool::ExtentFace): #521's cylinder removed.
      BRepOffset_Tool::EnLargeFace(CF, NF, false, false, true, true, true, 3);
      MES.Bind(CF, NF);
    }
  }
  TopAbs_State Side = TopAbs_OUT;

  Message_ProgressScope aPS(theRange, "Intersecting with deepening faces", aNb);
  for (i = 1; i <= aNb; i++, aPS.Next())
  {
    if (!aPS.More())
    {
      return;
    }
    const TopoDS_Face& CF = TopoDS::Face(ContextFaces(i));
    if (ExtentContext)
    {
      WCF = TopoDS::Face(MES(CF));
    }
    else
    {
      WCF = CF;
    }

    // SHOW_TOPO_SHAPE(CF, "CF");
    // SHOW_TOPO_SHAPE(WCF, "WCF");

    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> VEmap;
    TopExp::MapShapes(CF.Oriented(TopAbs_FORWARD), TopAbs_EDGE, VEmap);
    //
    if (bIsPlanar)
    {
      TopExp::MapShapes(CF.Oriented(TopAbs_FORWARD), TopAbs_VERTEX, VEmap);
    }
    //
    aNbVE = VEmap.Extent();
    for (j = 1; j <= aNbVE; ++j)
    {
      const TopoDS_Shape& aS = VEmap(j);
      // SHOW_TOPO_SHAPE(WCF, "VEmap");
      //
      bEdge = (aS.ShapeType() == TopAbs_EDGE);
      //
      TopoDS_Edge                    E;
      NCollection_List<TopoDS_Shape> Anc;
      //
      if (bEdge)
      {
        // faces connected by the edge
        //
        E = *(TopoDS_Edge*)&aS;
        // A tangent edge closed by a wall (TreatTangentCaps): the cap is cut
        // by the wall, along the wall's edge on it, not by the kept face's
        // offset, which runs parallel to it.
        const TopoDS_Edge& aEW = Analyse.EdgeReplacement(CF, E);
        if (!aEW.IsSame(E) && Analyse.HasAncestor(aEW))
        {
          const TopoDS_Face aWall = TopoDS::Face(Analyse.Ancestors(aEW).First());
          OF                       = TopoDS::Face(MapSF(aWall).Face());
          if (!MES.IsBound(OF))
          {
            BRepOffset_Tool::EnLargeFace(OF, NF, true, true, true, true, true, 3);
            KeepWallInItsBand(aWall, Analyse, NF);
            MES.Bind(OF, NF);
          }
          else
          {
            NF = TopoDS::Face(MES(OF));
          }
          if (!IsDone(NF, CF))
          {
            NCollection_List<TopoDS_Shape> LInt1, LInt2;
            BRepOffset_Tool::Inter3D(WCF, NF, LInt1, LInt2, Side, aEW, CF, aWall);
            SetDone(NF, CF);
            SHOW_TOPO_SHAPE(CF, "CapClosureCut", LInt1);
            if (!LInt1.IsEmpty())
            {
              Store(CF, NF, LInt1, LInt2);
              if (LInt1.Extent() == 1)
              {
                Build.Bind(aEW, LInt1.First());
              }
              else
              {
                B.MakeCompound(C);
                for (it.Initialize(LInt1); it.More(); it.Next())
                {
                  B.Add(C, it.Value());
                }
                Build.Bind(aEW, C);
              }
            }
            else
            {
              Failed.Append(aEW);
            }
          }
          continue;
        }
        if (!Analyse.HasAncestor(E))
        {
          if (aFree.Contains(E))
          {
            continue;
          }
          //----------------------------------------------------------------
          // the edges of faces of context that are not in the initial shape
          // can appear in the result.
          //----------------------------------------------------------------
          if (!ExtentContext)
          {
            myAsDes->Add(CF, E);
            SHOW_TOPO_SHAPE(E, "NoExtentE");
            myNewEdges.Add(E);
          }
          else
          {
            if (!MES.IsBound(E))
            {
              TopoDS_Edge NE;
              double      f, l, Tol;
              BRep_Tool::Range(E, f, l);
              Tol = BRep_Tool::Tolerance(E);
              ExtentEdge(CF, E, NE);
              TopoDS_Vertex V1, V2;
              TopExp::Vertices(E, V1, V2);
              NE.Orientation(TopAbs_FORWARD);
              if (E.Orientation() == TopAbs_REVERSED)
              {
                myAsDes->Add(NE, V1.Oriented(TopAbs_REVERSED));
                myAsDes->Add(NE, V2.Oriented(TopAbs_FORWARD));
              }
              else
              {
                myAsDes->Add(NE, V1);
                myAsDes->Add(NE, V2);
              }
              TopoDS_Shape aLocalShape = V1.Oriented(TopAbs_INTERNAL);
              B.UpdateVertex(TopoDS::Vertex(aLocalShape), f, NE, Tol);
              B.Add(NE, aLocalShape);
              aLocalShape = V2.Oriented(TopAbs_INTERNAL);
              B.UpdateVertex(TopoDS::Vertex(aLocalShape), l, NE, Tol);
              B.Add(NE, aLocalShape);
              //            B.UpdateVertex(TopoDS::Vertex(V1.Oriented(TopAbs_INTERNAL)),f,NE,Tol);
              //            B.UpdateVertex(TopoDS::Vertex(V2.Oriented(TopAbs_INTERNAL)),l,NE,Tol);
              NE.Orientation(E.Orientation());
              myAsDes->Add(CF, NE);
              myNewEdges.Add(NE);
              MES.Bind(E, NE);
              SHOW_TOPO_SHAPE(NE, "ExtentNE");
            }
            else
            {
              TopoDS_Shape NE          = MES(E);
              TopoDS_Shape aLocalShape = NE.Oriented(E.Orientation());
              myAsDes->Add(CF, aLocalShape);
              //            myAsDes->Add(CF,NE.Oriented(E.Orientation()));
              SHOW_TOPO_SHAPE(NE, "ExtentBE");
            }
            // A seam bounds CF on both sides; the map of CF's edges holds
            // it once, where an explorer -- ContextIntByArc's -- meets it
            // once each way. Given once, the loop on CF built no band and
            // kept the whole face (a cylinder's cap outward, its side
            // removed, the Intersection join).
            if (BRep_Tool::IsClosed(E, CF))
            {
              myAsDes->Add(CF, MES(E).Oriented(TopAbs::Reverse(E.Orientation())));
            }
          }
          continue;
        }
        Anc = Analyse.Ancestors(E);
      }
      else
      {
        // faces connected by the vertex
        //
        if (!Analyse.HasAncestor(aS))
        {
          continue;
        }
        //
        const NCollection_List<TopoDS_Shape>& aLE = Analyse.Ancestors(aS);
        it.Initialize(aLE);
        for (; it.More(); it.Next())
        {
          const TopoDS_Edge& aE = *(TopoDS_Edge*)&it.Value();
          //
          if (BRep_Tool::Degenerated(aE))
          {
            continue;
          }
          //
          if (VEmap.Contains(aE))
          {
            continue;
          }
          //
          const NCollection_List<TopoDS_Shape>& aLF = Analyse.Ancestors(aE);
          // SHOW_TOPO_SHAPE(aE, "aE", aLF);
          itF.Initialize(aLF);
          for (; itF.More(); itF.Next())
          {
            const TopoDS_Shape& aF   = itF.Value();
            bool                bAdd = true;
            exp.Init(aF, TopAbs_EDGE);
            for (; exp.More() && bAdd; exp.Next())
            {
              const TopoDS_Shape& aEF = exp.Current();
              bAdd                    = !VEmap.Contains(aEF);
            }
            if (bAdd)
            {
              Anc.Append(aF);
            }
          }
        }
      }
      //
      itF.Initialize(Anc);
      for (; itF.More(); itF.Next())
      {
        const TopoDS_Face& F     = TopoDS::Face(itF.Value());
        OF                       = TopoDS::Face(MapSF(F).Face());
        TopoDS_Shape aLocalShape = MapSF(F).Generated(E);
        OE                       = TopoDS::Edge(aLocalShape);
        //      OE = TopoDS::Edge(MapSF(F).Generated(E));
        if (!MES.IsBound(OF))
        {
          BRepOffset_Tool::EnLargeFace(OF, NF, true, true, true, true, true, 3);
          KeepWallInItsBand(F, Analyse, NF);
          MES.Bind(OF, NF);
          // SHOW_TOPO_SHAPE(OF, "OF");
          // SHOW_TOPO_SHAPE(NF, "NF");
        }
        else
        {
          NF = TopoDS::Face(MES(OF));
          // SHOW_TOPO_SHAPE(OF, "OF2");
          // SHOW_TOPO_SHAPE(NF, "NF2");
        }
        if (!IsDone(NF, CF))
        {
          NCollection_List<TopoDS_Shape> LInt1, LInt2;
          NCollection_List<TopoDS_Shape> LOE;
          LOE.Append(OE);
          // Every edge the removed face shares with F, and the piece of the
          // section near each, as ConnexIntByInt takes them: a step's wall
          // removed meets the cylinder's side at both its ends, and the side's
          // offset was cut by the removed wall at one only.
          NCollection_List<TopoDS_Shape> aRefEdges;
          if (bEdge)
          {
            NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aRefMap;
            for (TopExp_Explorer aExpE(CF, TopAbs_EDGE); aExpE.More(); aExpE.Next())
            {
              const TopoDS_Edge& aE = TopoDS::Edge(aExpE.Current());
              if (BRep_Tool::Degenerated(aE) || !Analyse.HasAncestor(aE) || aRefMap.Contains(aE))
              {
                continue;
              }
              for (NCollection_List<TopoDS_Shape>::Iterator itA(Analyse.Ancestors(aE)); itA.More();
                   itA.Next())
              {
                if (itA.Value().IsSame(F))
                {
                  aRefMap.Add(aE);
                  aRefEdges.Append(aE);
                  break;
                }
              }
            }
          }
          {
            // inward a tie of two sections goes to the removed face itself
            BRepOffset_SectionTieScope aTieScope(BRepOffset_IsRemovedCutInward() ? CF
                                                                                 : TopoDS_Face());
            if (aRefEdges.Extent() > 1)
            {
              BRepOffset_Tool::Inter3D(WCF, NF, LInt1, LInt2, Side, aRefEdges, CF, F);
            }
            else
            {
              BRepOffset_Tool::Inter3D(WCF, NF, LInt1, LInt2, Side, E, CF, F);
            }
          }
          SetDone(NF, CF);
          BRepOffset_Tool::StartSectionsFarFrom(bEdge ? TopoDS_Shape(E) : aS, WCF, NF, LInt1, LInt2);
          // (a section back along the face that stays is none the wall ends
          // at: BRepOffset_SectionTie.pxx)
          if (bEdge && BRepOffset_IsWatchingCutBack() && BRepOffset_IsRemovedCutInward()
              && !BRepOffset_IsLedOnBack()
              && BRepOffset_IsCutBackAlong(TopoDS::Edge(E), F, CF, LInt1, myTol))
          {
            BRepOffset_IsLedOnBack() = true;
          }
          // A whole circle the arcs of other caps lie on too: each edge of
          // the cap its share of it.
          if (bEdge && LInt1.Extent() == 1 && !aShares.IsEmpty())
          {
            NCollection_List<TopoDS_Shape> aOwners, aPieces;
            if (aRefEdges.Extent() > 1)
            {
              aOwners = aRefEdges;
            }
            else
            {
              aOwners.Append(E);
            }
            if (ShareSection(TopoDS::Edge(LInt1.First()), aOwners, F, MapSF, aShares, aPieces))
            {
              const TopAbs_Orientation aO1 = LInt1.First().Orientation();
              const TopAbs_Orientation aO2 = LInt2.First().Orientation();
              LInt1.Clear();
              LInt2.Clear();
              for (it.Initialize(aPieces); it.More(); it.Next())
              {
                LInt1.Append(it.Value().Oriented(aO1));
                LInt2.Append(it.Value().Oriented(aO2));
              }
              SHOW_TOPO_SHAPE(CF, "ContextSectionShared", LInt1);
            }
          }
          // Each piece to the edge it is nearest, if every edge has one.
          NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> anOwner;
          if (aRefEdges.Extent() > 1)
          {
            NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aHas;
            for (it.Initialize(LInt1); it.More(); it.Next())
            {
              const TopoDS_Shape aN = NearestEdge(it.Value(), aRefEdges);
              anOwner.Bind(it.Value(), aN.IsNull() ? TopoDS_Shape(E) : aN);
              aHas.Add(anOwner(it.Value()));
            }
            if (aHas.Extent() < aRefEdges.Extent())
            {
              anOwner.Clear();
            }
          }
          // The section is oriented as if the removed face met the offset
          // one at a convex edge. At a concave one -- the floor of a blind
          // hole -- it comes out the wrong way round, and a band on the hole's
          // offset closed on two circles running the same way. The offset of
          // the removed face's edge, as its face holds it, runs the way the
          // section must: where they disagree, the section is turned.
          if (bEdge && !OE.IsNull())
          {
            const bool isRevFace = OF.Orientation() == TopAbs_REVERSED;
            NCollection_List<TopoDS_Shape>::Iterator anIt1(LInt1), anIt2(LInt2);
            for (; anIt1.More() && anIt2.More(); anIt1.Next(), anIt2.Next())
            {
              // The offset of the edge the piece is for.
              TopoDS_Shape anOEo = OE;
              if (const TopoDS_Shape* pO = anOwner.Seek(anIt1.Value()))
              {
                anOEo = MapSF(F).Generated(*pO);
              }
              TopoDS_Edge anOE;
              for (TopExp_Explorer anExpE(OF, TopAbs_EDGE); anExpE.More() && !anOEo.IsNull();
                   anExpE.Next())
              {
                if (anExpE.Current().IsSame(anOEo))
                {
                  anOE = TopoDS::Edge(anExpE.Current());
                  break;
                }
              }
              if (!anOE.IsNull() && RunTheSameWay(TopoDS::Edge(anIt2.Value()), anOE) == isRevFace)
              {
                anIt1.ChangeValue().Reverse();
                anIt2.ChangeValue().Reverse();
                SHOW_TOPO_SHAPE(anIt2.Value(), "ContextSectionTurned", anOE);
              }
            }
          }
          if (!LInt1.IsEmpty())
          {
            SHOW_TOPO_SHAPE(CF, "ExtentIntCF");
            SHOW_TOPO_SHAPE(OF, "ExtentIntF", LInt1);
            // SHOW_TOPO_SHAPE(NF, "IntNF", LInt2);
            Store(CF, NF, LInt1, LInt2);
            if (aRefEdges.Extent() > 1)
            {
              // Each edge its own pieces, added to what it has; all of them,
              // a whole circle two arcs lie on, when they are not shared out.
              for (NCollection_List<TopoDS_Shape>::Iterator itR(aRefEdges); itR.More(); itR.Next())
              {
                const TopoDS_Shape& aO = itR.Value();
                TopoDS_Compound     aCO;
                B.MakeCompound(aCO);
                if (Build.IsBound(aO))
                {
                  for (exp.Init(Build(aO), TopAbs_EDGE); exp.More(); exp.Next())
                  {
                    B.Add(aCO, exp.Current());
                  }
                }
                for (it.Initialize(LInt1); it.More(); it.Next())
                {
                  if (anOwner.IsEmpty() || anOwner(it.Value()).IsSame(aO))
                  {
                    B.Add(aCO, it.Value());
                  }
                }
                SHOW_TOPO_SHAPE(aO, "ContextOwnPiecesOf");
                SHOW_TOPO_SHAPE(aCO, "ContextOwnPieces");
                Build.Bind(aO, aCO);
              }
            }
            else if ((LInt1.Extent() == 1) && !Build.IsBound(aS))
            {
              Build.Bind(aS, LInt1.First());
            }
            else
            {
              B.MakeCompound(C);
              if (Build.IsBound(aS))
              {
                const TopoDS_Shape& aSE = Build(aS);
                exp.Init(aSE, TopAbs_EDGE);
                for (; exp.More(); exp.Next())
                {
                  const TopoDS_Shape& aNE = exp.Current();
                  B.Add(C, aNE);
                }
              }
              //
              for (it.Initialize(LInt1); it.More(); it.Next())
              {
                B.Add(C, it.Value());
              }
              Build.Bind(aS, C);
            }
          }
          else
          {
            Failed.Append(aS);
          }
        }
      }
    }
  }
}

//=======================================================================
// function : ShareTurns
// purpose  : The offsets of the caps' edges that ExtentEdge stretches round
//            their whole periodic curve: two caps on one plane, each with an
//            arc of one cylinder -- a groove across a cylinder's end, the end
//            removed on both sides of it. The two arcs' offsets lie on one
//            circle of the cylinder's offset, each was stretched to the whole
//            circle, the two lay on each other, and the offset's loops were
//            made of the slivers between them: its side was cut off below the
//            groove and the thickness was refused. Arcs of one circle on one
//            offset face share it: each is stretched to the middle of the gap
//            on either side of it, to a vertex the arc beyond takes too.
//            <theShares> gets, for each such offset edge, its stretched range
//            on its own curve and the vertices at its new ends.
//=======================================================================
static void ShareTurns(
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>&   theContextFaces,
  const BRepOffset_Analyse&                                              theAnalyse,
  const BRepAlgo_Image&                                                  theInitOffsetFace,
  const BRepAlgo_Image&                                                  theInitOffsetEdge,
  NCollection_DataMap<TopoDS_Shape, TurnShare, TopTools_ShapeMapHasher>& theShares)
{
  // The offset edges stretched round, by the offset face they lie on.
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
                                                         aByFace;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
  for (int j = 1; j <= theContextFaces.Extent(); ++j)
  {
    for (TopExp_Explorer aExp(theContextFaces(j), TopAbs_EDGE); aExp.More(); aExp.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aExp.Current());
      if (!theAnalyse.HasAncestor(aE) || theInitOffsetFace.HasImage(aE)
          || !theInitOffsetEdge.HasImage(aE))
      {
        continue;
      }
      const TopoDS_Shape& aSI = theAnalyse.Ancestors(aE).First();
      if (!theInitOffsetFace.HasImage(aSI))
      {
        continue;
      }
      const TopoDS_Shape& aOF = theInitOffsetFace.Image(aSI).First();
      const TopoDS_Edge   aOE = TopoDS::Edge(theInitOffsetEdge.Image(aE).First());
      TopoDS_Vertex       aV1, aV2;
      TopExp::Vertices(aOE, aV1, aV2);
      if (aV1.IsNull() || aV2.IsNull() || aV1.IsSame(aV2) || theInitOffsetEdge.HasImage(aV1)
          || theInitOffsetEdge.HasImage(aV2) || !aSeen.Add(aOE))
      {
        continue;
      }
      BRepAdaptor_Curve aC(aOE);
      if (!aC.IsPeriodic())
      {
        continue;
      }
      if (!aByFace.Contains(aOF))
      {
        aByFace.Add(aOF, NCollection_List<TopoDS_Shape>());
      }
      aByFace.ChangeFromKey(aOF).Append(aOE);
    }
  }
  ShareArcs(aByFace, theShares);
}

//=======================================================================
// function : ShareArcs
// purpose  : ShareTurns' sharing, over the offset edges of the caps' edges
//            by the offset face they lie on: arcs of one circle each
//            stretched to the middle of the gaps either side of it.
//=======================================================================
static void ShareArcs(
  const NCollection_IndexedDataMap<TopoDS_Shape,
                                   NCollection_List<TopoDS_Shape>,
                                   TopTools_ShapeMapHasher>&                       aByFace,
  NCollection_DataMap<TopoDS_Shape, TurnShare, TopTools_ShapeMapHasher>&           theShares,
  const NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>* theCapOf)
{
  for (int i = 1; i <= aByFace.Extent(); ++i)
  {
    NCollection_List<TopoDS_Shape> aRest = aByFace(i);
    while (aRest.Extent() > 1)
    {
      // The arcs on the circle of the first.
      const TopoDS_Edge             aRef = TopoDS::Edge(aRest.First());
      double                        aRF, aRL;
      const occ::handle<Geom_Curve> aRC = BRep_Tool::Curve(aRef, aRF, aRL);
      if (aRC.IsNull() || !aRC->IsPeriodic())
      {
        aRest.RemoveFirst();
        continue;
      }
      const double aP   = aRC->Period();
      const double aTol = std::max(BRep_Tool::Tolerance(aRef), 1.e-5);
      auto         aMod = [aP](double theU) {
        double aU = std::fmod(theU, aP);
        return aU < 0. ? aU + aP : aU;
      };
      NCollection_List<TopoDS_Shape> aOn;
      std::vector<double>            aStart, aEnd; // on aRC, in its direction
      for (NCollection_List<TopoDS_Shape>::Iterator it(aRest); it.More();)
      {
        const TopoDS_Edge aOE = TopoDS::Edge(it.Value());
        BRepAdaptor_Curve aC(aOE);
        const double      aAt[3] = {0., 0.5, 1.};
        double            aU[3];
        bool              isOn = true;
        for (int k = 0; k < 3 && isOn; ++k)
        {
          const double aT =
            aC.FirstParameter() + (aC.LastParameter() - aC.FirstParameter()) * aAt[k];
          GeomAPI_ProjectPointOnCurve aProj(aC.Value(aT), aRC);
          isOn = aProj.NbPoints() > 0 && aProj.LowerDistance() <= aTol;
          if (isOn)
          {
            aU[k] = aProj.LowerDistanceParameter();
          }
        }
        if (!isOn)
        {
          it.Next();
          continue;
        }
        // The arc's way round on aRC: its middle between its ends going on.
        const double aS = aMod(aU[0]), aM = aMod(aU[1] - aS), aL = aMod(aU[2] - aS);
        if (aM < aL)
        {
          aStart.push_back(aS);
          aEnd.push_back(aS + aL);
        }
        else
        {
          aStart.push_back(aMod(aU[2]));
          aEnd.push_back(aMod(aU[2]) + aMod(aS - aU[2]));
        }
        aOn.Append(aOE);
        aRest.Remove(it);
      }
      if (aOn.Extent() < 2)
      {
        continue;
      }
      // The middle of the gap after each arc's end, a vertex there.
      const size_t               aN = aStart.size();
      std::vector<TopoDS_Vertex> aGapV(aN);
      std::vector<gp_Pnt>        aGapP(aN);
      bool                       isOverlap = false, isTouching = false;
      // Arcs that touch -- a cap's arc split by the cylinder's seam -- have a
      // gap of nothing between them, a hair either way round.
      const double aTolP = GeomAdaptor_Curve(aRC).Resolution(aTol);
      for (size_t a = 0; a < aN; ++a)
      {
        double aGap = aP;
        for (size_t b = 0; b < aN; ++b)
        {
          double aD = aMod(aStart[b] - aEnd[a]);
          if (aD > aP - aTolP)
          {
            aD = 0.;
          }
          if (b != a || aN == 1)
          {
            aGap = std::min(aGap, aD);
          }
          if (b != a && aMod(aStart[b] - aStart[a]) < aEnd[a] - aStart[a] - aTol)
          {
            isOverlap = true;
          }
        }
        isTouching = isTouching || aGap < aTolP;
        aGapP[a]   = aRC->Value(aEnd[a] + aGap / 2.);
        BRep_Builder().MakeVertex(aGapV[a], aGapP[a], aTol);
      }
      if (isOverlap)
      {
        continue;
      }
      // With <theCapOf>, a circle the arcs of two caps or more lie on, or of
      // one cap apart from each other -- a slot's ceiling removed, meeting
      // the side at either end of the slot, its section with the side the
      // whole circle -- but not one cap's arc that the seam splits, which
      // keeps the whole circle (the step cut off a cylinder, sec 37).
      if (theCapOf != nullptr)
      {
        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aCaps;
        for (NCollection_List<TopoDS_Shape>::Iterator it(aOn); it.More(); it.Next())
        {
          if (const TopoDS_Shape* aCap = theCapOf->Seek(it.Value()))
          {
            aCaps.Add(*aCap);
          }
        }
        if (aCaps.Extent() < 2 && isTouching)
        {
          continue;
        }
      }
      // Each arc from the gap before it to the gap after it, on its own curve.
      size_t a = 0;
      for (NCollection_List<TopoDS_Shape>::Iterator it(aOn); it.More(); it.Next(), ++a)
      {
        const TopoDS_Edge             aOE = TopoDS::Edge(it.Value());
        double                        aF, aL;
        const occ::handle<Geom_Curve> aC     = BRep_Tool::Curve(aOE, aF, aL);
        const double                  aPC    = aC->Period();
        double                        aBestB = aPC, aBestF = aPC;
        TurnShare                     aShare;
        for (size_t g = 0; g < aN; ++g)
        {
          GeomAPI_ProjectPointOnCurve aProj(aGapP[g], aC);
          if (aProj.NbPoints() == 0)
          {
            continue;
          }
          const double aU     = aProj.LowerDistanceParameter();
          double       aDB    = std::fmod(std::fmod(aF - aU, aPC) + aPC, aPC);
          double       aDF    = std::fmod(std::fmod(aU - aL, aPC) + aPC, aPC);
          const double aTolPC = GeomAdaptor_Curve(aC).Resolution(aTol);
          aDB                 = aDB > aPC - aTolPC ? 0. : aDB;
          aDF                 = aDF > aPC - aTolPC ? 0. : aDF;
          if (aDB < aBestB)
          {
            aBestB       = aDB;
            aShare.First = aF - aDB;
            aShare.V1    = aGapV[g];
          }
          if (aDF < aBestF)
          {
            aBestF      = aDF;
            aShare.Last = aL + aDF;
            aShare.V2   = aGapV[g];
          }
        }
        if (!aShare.V1.IsNull() && !aShare.V2.IsNull() && !aShare.V1.IsSame(aShare.V2))
        {
          theShares.Bind(aOE, aShare);
        }
      }
    }
  }
}

//=======================================================================
// function : CutAtCapEdgeCrossings
// purpose  : A tube closing a tangent edge <theE> of the cap <theCF>
//            (BRepOffset_MakeOffset::ToContext) has its edge on the cap,
//            <theOE>, a thickness off <theE> and square-ended at <theE>'s
//            ends. Where the face beside the cap there is square to <theE>
//            (a box's side) the cap's edge at that end runs through the
//            edge's end; where it is curved (#363's grooved cylinder, its
//            side round the groove's crown) the cap's edge bends in and
//            crosses <theOE> short of its end, and nothing put a vertex there:
//            the cap's loop, its own edges taken whole, left them hanging and
//            closed the cap over the opening. The crossings go on the section
//            <theNE> -- <theOE> stretched -- as its ends do, and the cap and
//            the tube are cut there; the loop then cuts the cap's edge at the
//            vertex, as where a section ends on it.
//=======================================================================
static void CutAtCapEdgeCrossings(const TopoDS_Face&                 theCF,
                                  const TopoDS_Edge&                 theE,
                                  const TopoDS_Edge&                 theOE,
                                  const TopoDS_Edge&                 theNE,
                                  const occ::handle<BRepAlgo_AsDes>& theAsDes)
{
  double                    aF, aL;
  occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(theOE, theCF, aF, aL);
  double                    aF3, aL3;
  occ::handle<Geom_Curve>   aC3d = BRep_Tool::Curve(theOE, aF3, aL3);
  if (aC2d.IsNull() || aC3d.IsNull())
  {
    return;
  }
  TopoDS_Vertex aV1, aV2, aO1, aO2;
  TopExp::Vertices(theE, aV1, aV2);
  TopExp::Vertices(theOE, aO1, aO2);
  if (aO1.IsNull() || aO2.IsNull())
  {
    return;
  }
  const double            aTolOE = BRep_Tool::Tolerance(theOE);
  double                  aNF, aNL;
  occ::handle<Geom_Curve> aNC = BRep_Tool::Curve(theNE, aNF, aNL);
  if (aNC.IsNull())
  {
    return;
  }
  BRep_Builder                                           aBB;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aDone;
  for (TopExp_Explorer anExp(theCF, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& aCE = TopoDS::Edge(anExp.Current());
    if (aCE.IsSame(theE) || BRep_Tool::Degenerated(aCE) || !aDone.Add(aCE))
    {
      continue;
    }
    TopoDS_Vertex aC1, aC2;
    TopExp::Vertices(aCE, aC1, aC2);
    if (!aC1.IsSame(aV1) && !aC1.IsSame(aV2) && !aC2.IsSame(aV1) && !aC2.IsSame(aV2))
    {
      continue;
    }
    double                    aCF, aCL;
    occ::handle<Geom2d_Curve> aCC2d = BRep_Tool::CurveOnSurface(aCE, theCF, aCF, aCL);
    double                    aCF3, aCL3;
    occ::handle<Geom_Curve>   aCC3d = BRep_Tool::Curve(aCE, aCF3, aCL3);
    if (aCC2d.IsNull() || aCC3d.IsNull())
    {
      continue;
    }
    Geom2dAPI_InterCurveCurve anInter(new Geom2d_TrimmedCurve(aC2d, aF, aL),
                                      new Geom2d_TrimmedCurve(aCC2d, aCF, aCL),
                                      Precision::PConfusion());
    const double aTolCE = BRep_Tool::Tolerance(aCE);
    for (int i = 1; i <= anInter.Intersector().NbPoints(); ++i)
    {
      const IntRes2d_IntersectionPoint& anIP = anInter.Intersector().Point(i);
      const gp_Pnt                      aP   = aC3d->Value(anIP.ParamOnFirst());
      const gp_Pnt                      aQ   = aCC3d->Value(anIP.ParamOnSecond());
      // not at the edge's ends: there the square-cut side's edge meets it
      if (aP.Distance(BRep_Tool::Pnt(aO1)) <= BRep_Tool::Tolerance(aO1) + aTolOE
          || aP.Distance(BRep_Tool::Pnt(aO2)) <= BRep_Tool::Tolerance(aO2) + aTolOE)
      {
        continue;
      }
      GeomAPI_ProjectPointOnCurve aProj(aP, aNC, aNF, aNL);
      if (aProj.NbPoints() == 0)
      {
        continue;
      }
      const double  aTol = std::max({aP.Distance(aQ), aTolOE, aTolCE, Precision::Confusion()});
      TopoDS_Vertex aV   = BRepLib_MakeVertex(aP);
      aBB.UpdateVertex(aV, aTol);
      TopoDS_Shape aLocalShape = aV.Oriented(TopAbs_INTERNAL);
      aBB.UpdateVertex(TopoDS::Vertex(aLocalShape), aProj.LowerDistanceParameter(), theNE, aTol);
      TopoDS_Edge aNE = theNE; // the same edge: a vertex added to it is the section's
      aBB.Add(aNE, aLocalShape);
      theAsDes->Add(theNE, aV);
      SHOW_TOPO_SHAPE(aV, "TubeEdgeCrossesCapEdge");
    }
  }
}

//=================================================================================================

void BRepOffset_Inter3d::ContextIntByArc(
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& ContextFaces,
  const bool                                                           _InSide,
  const BRepOffset_Analyse&                                            Analyse,
  const BRepAlgo_Image&                                                InitOffsetFace,
  BRepAlgo_Image&                                                      InitOffsetEdge,
  const Message_ProgressRange&                                         theRange)
{
  NCollection_List<TopoDS_Shape>                         LInt1, LInt2;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> MV;
  TopExp_Explorer                                        exp;
  TopoDS_Face                                            OF1, OF2;
  TopoDS_Edge                                            OE;
  BRep_Builder                                           B;
  TopoDS_Edge                                            NullEdge;
  TopoDS_Face                                            NullFace;
  int                                                    j;

  // Not extent context (used to be the case for inward offset, i.e. InSide is
  // true) does not work
  (void)_InSide;
  bool InSide = false;

  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aFree;
  MapFreeBounds(ContextFaces, Analyse, aFree);

  for (j = 1; j <= ContextFaces.Extent(); j++)
  {
    const TopoDS_Face& CF = TopoDS::Face(ContextFaces(j));
    myTouched.Add(CF);
  }

  NCollection_DataMap<TopoDS_Shape, TurnShare, TopTools_ShapeMapHasher> aShares;
  ShareTurns(ContextFaces, Analyse, InitOffsetFace, InitOffsetEdge, aShares);

  Message_ProgressScope aPS(theRange, "Intersecting with deepening faces", ContextFaces.Extent());
  for (j = 1; j <= ContextFaces.Extent(); j++, aPS.Next())
  {
    if (!aPS.More())
    {
      return;
    }
    const TopoDS_Face& CF = TopoDS::Face(ContextFaces(j));
    SHOW_TOPO_SHAPE(CF, "ContextFace");
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aCFEdges;
    TopExp::MapShapes(CF, TopAbs_EDGE, aCFEdges);
    for (exp.Init(CF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); exp.More(); exp.Next())
    {
      const TopoDS_Edge& E = TopoDS::Edge(exp.Current());
      SHOW_TOPO_SHAPE(E, "ContextEdge");
      if (!Analyse.HasAncestor(E))
      {
        if (aFree.Contains(E))
        {
          continue;
        }
        if (InSide)
        {
          SHOW_TOPO_SHAPE(E, "Inside");
          myAsDes->Add(CF, E);
        }
        else
        {
          TopoDS_Edge NE;
          if (!InitOffsetEdge.HasImage(E))
          {
            double f, l, Tol;
            BRep_Tool::Range(E, f, l);
            Tol = BRep_Tool::Tolerance(E);
            ExtentEdge(CF, E, NE);
            TopoDS_Vertex V1, V2;
            TopExp::Vertices(E, V1, V2);
            NE.Orientation(TopAbs_FORWARD);
            if (E.Orientation() == TopAbs_REVERSED)
            {
              myAsDes->Add(NE, V1.Oriented(TopAbs_REVERSED));
              myAsDes->Add(NE, V2.Oriented(TopAbs_FORWARD));
            }
            else
            {
              myAsDes->Add(NE, V1);
              myAsDes->Add(NE, V2);
            }
            TopoDS_Shape aLocalShape;
            aLocalShape = V1.Oriented(TopAbs_INTERNAL);
            B.UpdateVertex(TopoDS::Vertex(aLocalShape), f, NE, Tol);
            B.Add(NE, aLocalShape);
            aLocalShape = V2.Oriented(TopAbs_INTERNAL);
            B.UpdateVertex(TopoDS::Vertex(aLocalShape), l, NE, Tol);
            B.Add(NE, aLocalShape);
            //            B.UpdateVertex(TopoDS::Vertex(V1.Oriented(TopAbs_INTERNAL)),f,NE,Tol);
            //            B.UpdateVertex(TopoDS::Vertex(V2.Oriented(TopAbs_INTERNAL)),l,NE,Tol);
            NE.Orientation(E.Orientation());
            myAsDes->Add(CF, NE);
            SHOW_TOPO_SHAPE(NE, "ContextExtent");
            InitOffsetEdge.Bind(E, NE);
          }
          else
          {
            NE = TopoDS::Edge(InitOffsetEdge.Image(E).First());
            SHOW_TOPO_SHAPE(NE, "HasImage");
            myAsDes->Add(CF, NE.Oriented(E.Orientation()));
          }
        }
        continue;
      }
      SHOW_TOPO_SHAPE(E, "Ancestors", Analyse.Ancestors(E));
      OE.Nullify();
      //---------------------------------------------------
      // OF1 parallel facee generated by the ancestor of E.
      //---------------------------------------------------
      const TopoDS_Shape SI = Analyse.Ancestors(E).First();
      OF1                   = TopoDS::Face(InitOffsetFace.Image(SI).First());
      if (InitOffsetFace.HasImage(E))
      {
        // The tube closing a tangent edge (BRepOffset_MakeOffset::ToContext).
        OF1 = TopoDS::Face(InitOffsetFace.Image(E).First());
      }
      OE = TopoDS::Edge(InitOffsetEdge.Image(E).First());
      // A tube's edge on the cap, before it is stretched: the stretched copy
      // has no pcurve on the tube, and the section is oriented with this one.
      const bool        isTangentTube = InitOffsetFace.HasImage(E);
      const TopoDS_Edge anOEOnTube    = OE;
      SHOW_TOPO_SHAPE(E, "E");
      SHOW_TOPO_SHAPE(SI, "SI");
      SHOW_TOPO_SHAPE(OE, "OE");
      SHOW_TOPO_SHAPE(OF1, "OF1_");

      {
        TopoDS_Edge NE;
        double      f, l, Tol;
        BRep_Tool::Range(OE, f, l);
        Tol = BRep_Tool::Tolerance(OE);
        ExtentEdge(CF, OE, NE, true);
        TopoDS_Vertex V1, V2;
        TopExp::Vertices(OE, V1, V2);
        if (const TurnShare* aShare = aShares.Seek(OE))
        {
          // The circle shared with the arcs of other caps (ShareTurns).
          NE = TopoDS::Edge(OE.EmptyCopied());
          NE.Orientation(TopAbs_FORWARD);
          B.Range(NE, aShare->First, aShare->Last);
          B.Add(NE, aShare->V1.Oriented(TopAbs_FORWARD));
          B.Add(NE, aShare->V2.Oriented(TopAbs_REVERSED));
          B.UpdateVertex(aShare->V1, aShare->First, NE, BRep_Tool::Tolerance(aShare->V1));
          B.UpdateVertex(aShare->V2, aShare->Last, NE, BRep_Tool::Tolerance(aShare->V2));
        }
        // An end at a step (BRepOffset_Tool::ExtentFace; the vertex has the
        // step for its image) is where the section ends: it met no edge
        // there to be cut by, and stretched past it the section runs on
        // inside its own face and cuts it in two. The flat of half a ball
        // came out as a disc and a ring 0.025 wide.
        const bool isStep1 = !V1.IsNull() && InitOffsetEdge.HasImage(V1);
        const bool isStep2 = !V2.IsNull() && InitOffsetEdge.HasImage(V2);
        if ((isStep1 || isStep2) && !V1.IsSame(V2))
        {
          TopoDS_Shape aCopy = OE.EmptyCopied();
          NE                 = TopoDS::Edge(aCopy);
          NE.Orientation(TopAbs_FORWARD);
          BRepAdaptor_Curve aCE(OE);
          const double      aLen = l - f;
          double            aExt = 100. * aLen;
          if (aCE.IsPeriodic())
          {
            aExt = std::min(aExt, (aCE.Period() - aLen) / 2.);
          }
          double aNF = isStep1 ? f : f - aExt;
          double aNL = isStep2 ? l : l + aExt;
          if (!aCE.IsPeriodic())
          {
            BRepOffset_Tool::KeepToCurvesDomain(OE, aNF, aNL);
          }
          TopoDS_Vertex aNV1 = BRepLib_MakeVertex(aCE.Value(aNF));
          TopoDS_Vertex aNV2 = BRepLib_MakeVertex(aCE.Value(aNL));
          B.Range(NE, aNF, aNL);
          B.Add(NE, aNV1.Oriented(TopAbs_FORWARD));
          B.Add(NE, aNV2.Oriented(TopAbs_REVERSED));
        }
        NE.Orientation(TopAbs_FORWARD);
        myAsDes->Add(NE, V1.Oriented(TopAbs_REVERSED));
        myAsDes->Add(NE, V2.Oriented(TopAbs_FORWARD));
        TopoDS_Shape aLocalShape = V1.Oriented(TopAbs_INTERNAL);
        B.UpdateVertex(TopoDS::Vertex(aLocalShape), f, NE, Tol);
        B.Add(NE, aLocalShape);
        aLocalShape = V2.Oriented(TopAbs_INTERNAL);
        B.UpdateVertex(TopoDS::Vertex(aLocalShape), l, NE, Tol);
        B.Add(NE, aLocalShape);
        //            B.UpdateVertex(TopoDS::Vertex(V1.Oriented(TopAbs_INTERNAL)),f,NE,Tol);
        //            B.UpdateVertex(TopoDS::Vertex(V2.Oriented(TopAbs_INTERNAL)),l,NE,Tol);
        if (isTangentTube)
        {
          CutAtCapEdgeCrossings(CF, E, anOEOnTube, NE, myAsDes);
        }
        NE.Orientation(OE.Orientation());
        InitOffsetEdge.Add(E, NE);
        OE = NE;
        SHOW_TOPO_SHAPE(NE, "ContextExtent2_");
      }

      {
        // Check if OE has pcurve in CF

        double f, l;

        occ::handle<Geom2d_Curve> C1 = BRep_Tool::CurveOnSurface(OE, CF, f, l);
        occ::handle<Geom2d_Curve> C2 = BRep_Tool::CurveOnSurface(OE, OF1, f, l);

        if (C1.IsNull() || (C2.IsNull() && !isTangentTube))
        {
          continue;
        }
      }

      //--------------------------------------------------
      // MAJ of OE on cap CF.
      //--------------------------------------------------
      //      NCollection_List<TopoDS_Shape> LOE; LOE.Append(OE);
      //      BRepOffset_Tool::TryProject(CF,OF1,LOE,LInt1,LInt2,mySide);
      //      LInt2.Clear();
      //      StoreInter3d(CF,OF1,myTouched,NewEdges,InterDone,myAsDes,
      //                   LInt1,LInt2);
      LInt1.Clear();
      LInt1.Append(OE);
      LInt2.Clear();
      TopAbs_Orientation anOri1, anOri2;
      BRepOffset_Tool::OrientSection(isTangentTube ? anOEOnTube : OE, CF, OF1, anOri1, anOri2);
      //    if (mySide == TopAbs_OUT);
      anOri1 = TopAbs::Reverse(anOri1);
      LInt1.First().Orientation(anOri1);
      Store(CF, OF1, LInt1, LInt2);

      //------------------------------------------------------
      // Processing of offsets on the ancestors of vertices.
      //------------------------------------------------------
      TopoDS_Vertex V[2];
      TopExp::Vertices(E, V[0], V[1]);
      for (int i = 0; i < 2; i++)
      {
        if (!MV.Add(V[i]))
        {
          SHOW_TOPO_SHAPE(V[i], "Skip_AnceV");
          continue;
        }
        OF1.Nullify();
        if (InitOffsetFace.HasImage(V[i]) && InitOffsetEdge.HasImage(V[i]))
        {
          // The piece of sphere at a corner of a tangent edge's tube
          // (BRepOffset_MakeOffset::ToContext): its arc on the cap.
          if (InitOffsetFace.Image(V[i]).Extent() > 1 || InitOffsetEdge.Image(V[i]).Extent() > 1)
          {
            // Or the flat faces where a tangent edge's tube ends beside a
            // sharp edge fading out (MitreFadePatches): each one's edge on
            // the cap.
            for (NCollection_List<TopoDS_Shape>::Iterator itPF(InitOffsetFace.Image(V[i]));
                 itPF.More();
                 itPF.Next())
            {
              const TopoDS_Face& aPF = TopoDS::Face(itPF.Value());
              NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aPFEdges;
              TopExp::MapShapes(aPF, TopAbs_EDGE, aPFEdges);
              for (NCollection_List<TopoDS_Shape>::Iterator itPE(InitOffsetEdge.Image(V[i]));
                   itPE.More();
                   itPE.Next())
              {
                const TopoDS_Edge& aPE = TopoDS::Edge(itPE.Value());
                double             aPEF, aPEL;
                if (!aPFEdges.Contains(aPE)
                    || BRep_Tool::CurveOnSurface(aPE, CF, aPEF, aPEL).IsNull())
                {
                  continue;
                }
                LInt1.Clear();
                LInt1.Append(aPE);
                LInt2.Clear();
                TopAbs_Orientation O1, O2;
                BRepOffset_Tool::OrientSection(aPE, CF, aPF, O1, O2);
                O1 = TopAbs::Reverse(O1);
                LInt1.First().Orientation(O1);
                Store(CF, aPF, LInt1, LInt2);
                SHOW_TOPO_SHAPE(aPE, "FadePatchEdgeOnCap");
              }
            }
            continue;
          }
          OF1 = TopoDS::Face(InitOffsetFace.Image(V[i]).First());
          OE  = TopoDS::Edge(InitOffsetEdge.Image(V[i]).First());
          LInt1.Clear();
          LInt1.Append(OE);
          LInt2.Clear();
          TopAbs_Orientation O1, O2;
          BRepOffset_Tool::OrientSection(OE, CF, OF1, O1, O2);
          O1 = TopAbs::Reverse(O1);
          LInt1.First().Orientation(O1);
          Store(CF, OF1, LInt1, LInt2);
          SHOW_TOPO_SHAPE(OE, "CornerArcOnCap");
          continue;
        }
        const NCollection_List<TopoDS_Shape>& LE = Analyse.Ancestors(V[i]);
        SHOW_TOPO_SHAPE(V[i], "AnceV", LE);
        NCollection_List<TopoDS_Shape>::Iterator itLE(LE);
        for (; itLE.More(); itLE.Next())
        {
          const TopoDS_Edge& EV = TopoDS::Edge(itLE.Value());
          // An edge of the cap with a tube is a tangent edge's
          // (BRepOffset_MakeOffset::ToContext): its ends are not on the cap.
          if (InitOffsetFace.HasImage(EV) && !aCFEdges.Contains(EV))
          {
            //-------------------------------------------------
            // OF1 parallel face generated by an ancestor edge of V[i].
            //-------------------------------------------------
            OF1 = TopoDS::Face(InitOffsetFace.Image(EV).First());
            OE  = TopoDS::Edge(InitOffsetEdge.Image(V[i]).First());
            // The vertex has an image for each tube that ends at it, and
            // this tube's is the one on it: with two tubes at a corner of
            // the removed face -- a box with its top edges chamfered, a side
            // removed outward: the chamfer's edge with the next side, and
            // the mitre of the two chamfers -- both were given the first, the
            // second had no trace on the removed face and was never cut by
            // it.
            for (NCollection_List<TopoDS_Shape>::Iterator itVI(InitOffsetEdge.Image(V[i]));
                 itVI.More();
                 itVI.Next())
            {
              double                          aVF, aVL;
              const TopoDS_Edge&              aVE = TopoDS::Edge(itVI.Value());
              const occ::handle<Geom2d_Curve> aVC = BRep_Tool::CurveOnSurface(aVE, OF1, aVF, aVL);
              if (!aVC.IsNull())
              {
                OE = aVE;
                break;
              }
            }

            SHOW_TOPO_SHAPE(EV, "EV2_");
            SHOW_TOPO_SHAPE(V[i], "VI2_");
            SHOW_TOPO_SHAPE(OE, "OE2_");
            SHOW_TOPO_SHAPE(OF1, "OF1_2_");

            {
              // Check if OE has pcurve in CF and OF1

              double f, l;

              occ::handle<Geom2d_Curve> C1 = BRep_Tool::CurveOnSurface(OE, CF, f, l);
              occ::handle<Geom2d_Curve> C2 = BRep_Tool::CurveOnSurface(OE, OF1, f, l);

              if (C1.IsNull())
              {
                SHOW_TOPO_SHAPE(OE, "CF_NoCurce2_");
              }

              if (C2.IsNull())
              {
                SHOW_TOPO_SHAPE(OE, "OF1_NoCurve2_");
              }

              if (C1.IsNull() || C2.IsNull())
              {
                continue;
              }
            }

            //--------------------------------------------------
            // MAj of OE on cap CF.
            //--------------------------------------------------
            //              LOE.Clear(); LOE.Append(OE);
            //              BRepOffset_Tool::TryProject(CF,OF1,LOE,LInt1,LInt2,mySide);
            //              LInt2.Clear();
            //              StoreInter3d(CF,OF1,myTouched,NewEdges,InterDone,myAsDes,
            //                           LInt1,LInt2);
            LInt1.Clear();
            LInt1.Append(OE);
            LInt2.Clear();
            TopAbs_Orientation O1, O2;
            BRepOffset_Tool::OrientSection(OE, CF, OF1, O1, O2);
            //            if (mySide == TopAbs_OUT);
            O1 = TopAbs::Reverse(O1);
            LInt1.First().Orientation(O1);
            Store(CF, OF1, LInt1, LInt2);
          }
        }
      }
    }

    for (exp.Init(CF.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); exp.More(); exp.Next())
    {
      const TopoDS_Vertex& V = TopoDS::Vertex(exp.Current());
      if (!Analyse.HasAncestor(V))
      {
        SHOW_TOPO_SHAPE(V, "CFV_NoAncestor");
        continue;
      }
      const NCollection_List<TopoDS_Shape>& LE = Analyse.Ancestors(V);
      SHOW_TOPO_SHAPE(V, "CFV_Ancestor", LE);
      NCollection_List<TopoDS_Shape>::Iterator itLE(LE);
      for (; itLE.More(); itLE.Next())
      {
        const TopoDS_Edge&                    EV = TopoDS::Edge(itLE.Value());
        const NCollection_List<TopoDS_Shape>& LF = Analyse.Ancestors(EV);
        SHOW_TOPO_SHAPE(EV, "CFV_E_Ancestor", LF);
        NCollection_List<TopoDS_Shape>::Iterator itLF(LF);
        for (; itLF.More(); itLF.Next())
        {
          const TopoDS_Face& FEV = TopoDS::Face(itLF.Value());
          //-------------------------------------------------
          // OF1 parallel face generated by uneFace ancestor of V[i].
          //-------------------------------------------------
          OF1 = TopoDS::Face(InitOffsetFace.Image(FEV).First());
          if (!IsDone(OF1, CF))
          {
            //-------------------------------------------------------
            // Find if one of edges of OF1 has no trace in CF.
            //-------------------------------------------------------
            NCollection_List<TopoDS_Shape> LOE;
            TopExp_Explorer                exp2(OF1.Oriented(TopAbs_FORWARD), TopAbs_EDGE);
            for (; exp2.More(); exp2.Next())
            {
              LOE.Append(exp2.Current());
            }
            //-------------------------------------------------------
            // If no trace try intersection.
            //-------------------------------------------------------
            if (!BRepOffset_Tool::TryProject(CF, OF1, LOE, LInt1, LInt2, mySide, myTol)
                || LInt1.IsEmpty())
            {
              BRepOffset_Tool::Inter3D(CF, OF1, LInt1, LInt2, mySide, NullEdge, NullFace, NullFace);
              BRepOffset_Tool::StartSectionsFarFrom(OF1, CF, OF1, LInt1, LInt2, true);
              // A face that touches the removed one at this vertex alone may
              // have its offset pass through the removed face's plane beyond
              // that face's own outline, past its corner: the facet at a
              // corner of a box with every edge chamfered, a side removed
              // outward. The removed face as it is has no section with it,
              // the facet's offset stood whole through the side's plane and
              // the shell was open round it. The removed face's plane, then
              // -- for two planes, where the facet's offset of the vertex
              // lies beyond the removed face, and no section but the one that
              // passes the vertex as near as the two planes' line does:
              // tried on any two surfaces, 153 runs of the probe that were
              // right were not.
              if (LInt1.IsEmpty() && !Analyse.Ancestors(EV).Contains(CF))
              {
                bool isAtVertexOnly = true;
                for (TopExp_Explorer anExpFE(FEV, TopAbs_EDGE); anExpFE.More() && isAtVertexOnly;
                     anExpFE.Next())
                {
                  isAtVertexOnly = !Analyse.Ancestors(anExpFE.Current()).Contains(CF);
                }
                BRepAdaptor_Surface aCS(CF, false), aFS(FEV, false);
                TopoDS_Face         aWideCF;
                double              aReach = 0.;
                if (isAtVertexOnly && aCS.GetType() == GeomAbs_Plane
                    && aFS.GetType() == GeomAbs_Plane)
                {
                  gp_Dir aNC = aCS.Plane().Axis().Direction();
                  if (aCS.Plane().Position().Direct() == (CF.Orientation() == TopAbs_REVERSED))
                  {
                    aNC.Reverse();
                  }
                  gp_Dir aNF = aFS.Plane().Axis().Direction();
                  if (aFS.Plane().Position().Direct() == (FEV.Orientation() == TopAbs_REVERSED))
                  {
                    aNF.Reverse();
                  }
                  // the offset's distance from the face, by the planes
                  const gp_Pln aPF = aFS.Plane(), aPOF = BRepAdaptor_Surface(OF1, false).Plane();
                  const double aT = gp_Vec(aPF.Location(), aPOF.Location()).Dot(gp_Vec(aNF));
                  const double aCos = aNC.Dot(aNF);
                  const double aSin = gp_Vec(aNC).Crossed(gp_Vec(aNF)).Magnitude();
                  if (aT * aCos > 1.e-6 * std::abs(aT) && aSin > 0.1)
                  {
                    BRepOffset_Tool::EnLargeFace(CF, aWideCF, false);
                    aReach = 1.01 * std::abs(aT) / aSin + 10. * myTol;
                  }
                }
                if (!aWideCF.IsNull())
                {
                  NCollection_List<TopoDS_Shape> aL1, aL2;
                  BRepOffset_Tool::Inter3D(aWideCF,
                                           OF1,
                                           aL1,
                                           aL2,
                                           mySide,
                                           NullEdge,
                                           NullFace,
                                           NullFace);
                  NCollection_List<TopoDS_Shape>::Iterator it1(aL1), it2(aL2);
                  for (; it1.More() && it2.More(); it1.Next(), it2.Next())
                  {
                    BRepExtrema_DistShapeShape aDist(V, it1.Value());
                    if (aDist.IsDone() && aDist.Value() <= aReach)
                    {
                      LInt1.Append(it1.Value());
                      LInt2.Append(it2.Value());
                    }
                  }
                  SHOW_TOPO_SHAPE(OF1, "CFV_E_InterWide_", LInt2);
                }
              }
            }
            SHOW_TOPO_SHAPE(OF1, "CFV_E_Inter_", LInt2);
            Store(CF, OF1, LInt1, LInt2);
          }
        }
      }
    }
  }
}

//=================================================================================================

void BRepOffset_Inter3d::SetDone(const TopoDS_Face& F1, const TopoDS_Face& F2)
{
  if (!myDone.IsBound(F1))
  {
    NCollection_List<TopoDS_Shape> empty;
    myDone.Bind(F1, empty);
  }
  myDone(F1).Append(F2);
  if (!myDone.IsBound(F2))
  {
    NCollection_List<TopoDS_Shape> empty;
    myDone.Bind(F2, empty);
  }
  myDone(F2).Append(F1);
}

//=================================================================================================

bool BRepOffset_Inter3d::IsDone(const TopoDS_Face& F1, const TopoDS_Face& F2) const
{
  if (myDone.IsBound(F1))
  {
    NCollection_List<TopoDS_Shape>::Iterator it(myDone(F1));
    for (; it.More(); it.Next())
    {
      if (it.Value().IsSame(F2))
      {
        return true;
      }
    }
  }
  return false;
}

//=================================================================================================

void BRepOffset_Inter3d::Store(const TopoDS_Face&                    F1,
                               const TopoDS_Face&                    F2,
                               const NCollection_List<TopoDS_Shape>& LInt1,
                               const NCollection_List<TopoDS_Shape>& LInt2)
{
  if (!LInt1.IsEmpty())
  {
    myTouched.Add(F1);
    myTouched.Add(F2);
    myAsDes->Add(F1, LInt1);
    myAsDes->Add(F2, LInt2);
    // SHOW_TOPO_SHAPE(F1, "Inter3d", LInt1);
    // SHOW_TOPO_SHAPE(F2, "Inter3dF2", LInt2);
    NCollection_List<TopoDS_Shape>::Iterator it(LInt1);
    for (; it.More(); it.Next())
    {
      myNewEdges.Add(it.Value());
    }
  }
  SetDone(F1, F2);
}
