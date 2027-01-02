// Created on: 1995-10-27
// Created by: Yves FRICAUD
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

//  Modified by skv - Tue Mar 15 16:20:43 2005
// Add methods for supporting history.
//  Modified by skv - Mon Jan 12 11:50:02 2004 OCC4455

#include <memory>
#include <Adaptor3d_CurveOnSurface.hxx>
#include <BRep_Builder.hxx>
#include <BRep_PointRepresentation.hxx>
#include <NCollection_List.hxx>
#include <BRep_TEdge.hxx>
#include <BRep_CurveRepresentation.hxx>
#include <BRep_RepresentationLock.hxx>
#include <BRep_Tool.hxx>
#include <BRepTools_History.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRep_TVertex.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAdaptor_Curve2d.hxx>
#include <BRepAlgo_AsDes.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <BRepAlgo_Loop.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_Edge.hxx>
#include <BRepCheck_Vertex.hxx>
#include <BRepCheck_Wire.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepLib_FindSurface.hxx>
#include <BRepLib_MakeEdge.hxx>
#include <BRepLib_MakeFace.hxx>
#include <BRepLib_MakeVertex.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <TopoDS_Shape.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <NCollection_Map.hxx>
#include <NCollection_Sequence.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <math_Vector.hxx>
#include <math_Matrix.hxx>
#include <math_Gauss.hxx>
#include <NCollection_DataMap.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <BRepOffset.hxx>
#include <TopoDS_TShape.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepOffset_Inter2d.hxx>
#include <BRepOffset_BySplits.pxx>
#include <BRepOffset_SectionTie.pxx>
#include <BRepOffset_InsideOut.pxx>
#include <BRepOffset_Inter3d.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <BRepOffset_Offset.hxx>
#include <BRepOffset_Tool.hxx>
#include <BRepTools.hxx>
#include <BRepTools_Quilt.hxx>
#include <BRepTools_Substitution.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <GC_MakeCylindricalSurface.hxx>
#include <GC_MakeLine2d.hxx>
#include <gce_MakeCone.hxx>
#include <gce_MakeDir.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_ElementarySurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <Geom_OffsetCurve.hxx>
#include <NCollection_Array1.hxx>
#include <GeomProjLib.hxx>
#include <GeomAPI_PointsToBSpline.hxx>
#include <GeomAPI.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomAPI_IntCS.hxx>
#include <GeomAPI_IntSS.hxx>
#include <BRepLib_MakeWire.hxx>
#include <gp_Circ.hxx>
#include <GeomConvert.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Extrema_ExtPC.hxx>
#include <Extrema_ExtPElS.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomFill_Generator.hxx>
#include <GeomLib.hxx>
#include <GeomLib_IsPlanarSurface.hxx>
#include <gp_Cone.hxx>
#include <gp_Lin.hxx>
#include <gp_Pnt.hxx>
#include <GProp_GProps.hxx>
#include <IntTools_FClass2d.hxx>
#include <Geom2d_Curve.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>
#include <Precision.hxx>
#include <Standard_ConstructionError.hxx>
#include <Standard_NotImplemented.hxx>
#include <Standard_OutOfMemory.hxx>
#include <ShapeFix_Shape.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <ChFi3d.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <TopTools.hxx>
#include <NCollection_IndexedMap.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <Geom_Line.hxx>
#include <NCollection_DynamicArray.hxx>
#include <NCollection_IncAllocator.hxx>
//
#include <BOPAlgo_ArgumentAnalyzer.hxx>
#include <BOPAlgo_Builder.hxx>
#include <BOPAlgo_MakerVolume.hxx>
#include <BOPTools_AlgoTools.hxx>
#include <BOPTools_AlgoTools3D.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <GeomLProp_SLProps.hxx>
#include <IntTools_Context.hxx>
#include <BRepExtrema_DistShapeShape.hxx>

#include <algorithm>
#include <climits>
#include <cstdio>
#include <cmath>
#include <utility>
#include <vector>
// POP for NT
#ifdef OCCT_DEBUG
  #include <OSD_Chronometer.hxx>
// #define DEB_VERB
bool                   AffichInt2d = false;
bool                   AffichOffC  = false;
bool                   ChronBuild  = false;
int                    NbAE        = 0;
int                    NbAF        = 0;
int                    NVP         = 0;
int                    NVM         = 0;
int                    NVN         = 0;
static OSD_Chronometer Clock;
char                   name[100];

//=================================================================================================

static void DEBVerticesControl(
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& NewEdges,
  occ::handle<BRepAlgo_AsDes>                                          AsDes)
{
  NCollection_List<TopoDS_Shape>           LVP;
  NCollection_List<TopoDS_Shape>::Iterator it1LE;
  NCollection_List<TopoDS_Shape>::Iterator it2LE;

  int i;
  for (i = 1; i <= NewEdges.Extent(); i++)
  {
    const TopoDS_Edge& NE = TopoDS::Edge(NewEdges(i));
    if (AsDes->HasDescendant(NE))
    {
      for (it1LE.Initialize(AsDes->Descendant(NE)); it1LE.More(); it1LE.Next())
      {
        if (AsDes->Ascendant(it1LE.Value()).Extent() < 3)
        {
          LVP.Append(it1LE.Value());
          std::cout << "Vertex on at least 3 edges." << std::endl;
        }
        else if (AsDes->Ascendant(it1LE.Value()).Extent() > 3)
        {
          std::cout << "Vertex on more than 3 edges." << std::endl;
        }
        else
        {
        }
      }
    }
  }
  //------------------------------------------------
  // Try to mix spoiled vertices.
  //------------------------------------------------
  BRep_Builder                             B;
  NCollection_List<TopoDS_Shape>::Iterator it1(LVP);
  double                                   TolConf = 1.e-5;
  double                                   Tol     = Precision::Confusion();
  // int                   i = 1;

  i = 1;
  for (; it1.More(); it1.Next())
  {
    TopoDS_Shape                             V1      = it1.Value();
    gp_Pnt                                   P1      = BRep_Tool::Pnt(TopoDS::Vertex(V1));
    double                                   distmin = Precision::Infinite();
    NCollection_List<TopoDS_Shape>::Iterator it2(LVP);
    int                                      j = 1;

    for (; it2.More(); it2.Next())
    {
      if (j > i)
      {
        TopoDS_Shape V2 = it2.Value();
        gp_Pnt       P2 = BRep_Tool::Pnt(TopoDS::Vertex(V2));
        if (!V1.IsSame(V2))
        {
          double dist = P1.Distance(P2);
          if (dist < distmin)
            distmin = dist;
          if (dist < TolConf)
          {
            double                                   UV2;
            TopoDS_Edge                              EWE2;
            const NCollection_List<TopoDS_Shape>&    EdgeWithV2 = AsDes->Ascendant(V2);
            NCollection_List<TopoDS_Shape>::Iterator itAsDes;
            for (itAsDes.Initialize(EdgeWithV2); itAsDes.More(); itAsDes.Next())
            {
              EWE2                     = TopoDS::Edge(itAsDes.Value());
              TopoDS_Shape aLocalShape = V2.Oriented(TopAbs_INTERNAL);
              UV2                      = BRep_Tool::Parameter(TopoDS::Vertex(aLocalShape), EWE2);
              aLocalShape              = V1.Oriented(TopAbs_INTERNAL);
              B.UpdateVertex(TopoDS::Vertex(aLocalShape), UV2, EWE2, Tol);
              //              UV2   =
              //                BRep_Tool::Parameter(TopoDS::Vertex(),EWE2);
              //              B.UpdateVertex(TopoDS::Vertex(V1.Oriented(TopAbs_INTERNAL)),
              //                             UV2,EWE2,Tol);
            }
            AsDes->Replace(V2, V1);
          }
        }
      }
      j++;
    }
    i++;
    std::cout << " distmin between VP : " << distmin << std::endl;
  }
}
#endif

namespace
{
//=======================================================================
// function : BRepOffset_PIOperation
// purpose  : List of operations to be supported by the Progress Indicator
//=======================================================================
enum BRepOffset_PIOperation
{
  PIOperation_CheckInputData = 0,
  PIOperation_Analyse,
  PIOperation_BuildOffsetBy,
  PIOperation_Intersection,
  PIOperation_MakeMissingWalls,
  PIOperation_MakeShells,
  PIOperation_MakeSolid,
  PIOperation_Sewing,
  PIOperation_Last
};

//=================================================================================================

namespace
{
//! The offset the analysis takes its weak tangency by
//! (BRepOffset_Analyse::SetTangencyOffset()), for a scope: the largest the
//! faces are offset by.
class TangencyOffset
{
public:
  typedef NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> FaceOffsets;

  TangencyOffset(const double theOffset, const FaceOffsets& theFaces)
  {
    double anOffset = std::abs(theOffset);
    for (FaceOffsets::Iterator anIt(theFaces); anIt.More(); anIt.Next())
    {
      anOffset = std::max(anOffset, std::abs(anIt.Value()));
    }
    myPrevious = BRepOffset_Analyse::SetTangencyOffset(anOffset);
  }

  ~TangencyOffset() { BRepOffset_Analyse::SetTangencyOffset(myPrevious); }

  TangencyOffset(const TangencyOffset&)            = delete;
  TangencyOffset& operator=(const TangencyOffset&) = delete;

private:
  double myPrevious;
};
} // namespace

// The angle under which the analysis takes two faces as tangent along their
// edge: what the tolerance allows over half the offset. A test of tangency
// that is to agree with the analysis uses it too.
static double analyseTolAngle(const double theTol, const double theOffset)
{
  // There are possible second variant: analytical continuation of arcsin.
  const double aCoeff =
    std::min(theTol / (std::abs(theOffset * 0.5) + Precision::Confusion()), 1.0);
  return 4 * std::asin(aCoeff);
}

//=======================================================================
// function : normalizeSteps
// purpose  : Normalization of progress steps
//=======================================================================
static void normalizeSteps(const double theWhole, NCollection_Array1<double>& theSteps)
{
  double aSum = 0.;
  for (int i = theSteps.Lower(); i <= theSteps.Upper(); ++i)
  {
    aSum += theSteps(i);
  }

  // Normalize steps
  for (int i = theSteps.Lower(); i <= theSteps.Upper(); ++i)
  {
    theSteps(i) = theWhole * theSteps(i) / aSum;
  }
}

} // namespace

//=======================================================================
// Of the pieces an enlarged offset face is split into, the Intersection
// join, the ones a point inside lies on the offset face itself (theOF, not
// enlarged), or that a point inside the offset face lies on (a piece that
// grew past the face, to meet its neighbours' offsets outward, may have its
// own point there), are kept: the others are where the enlarged face was
// closed off by sections that run past the face -- a cylinder's side with a
// step cut off it, inward, its section with the bottom a whole circle, gave a
// piece under the step, the side's and the bottom's both, and the solid came
// out inside out. A face whose pieces are all off it, one or more, gets none:
// its own piece was never made (a groove across a cylinder's end, the bottom
// beside it given only the piece across the groove from it), and the shell
// the rest close came out valid and wrong -- the solid less a pocket.
//=======================================================================
static NCollection_List<TopoDS_Shape> PiecesOnTheFace(const TopoDS_Face&                    theOF,
                                                      const NCollection_List<TopoDS_Shape>& theLF)
{
  if (theLF.IsEmpty())
  {
    return theLF;
  }
  occ::handle<IntTools_Context>  aCtx = new IntTools_Context();
  // A point inside the offset face, if one is found (PointInFace throws on
  // the offset of a half dome's sphere).
  gp_Pnt   aPOF;
  gp_Pnt2d aP2dOF;
  bool     hasPOF = false;
  try
  {
    hasPOF = BOPTools_AlgoTools3D::PointInFace(theOF, aPOF, aP2dOF, aCtx) == 0;
  }
  catch (const Standard_Failure&)
  {
    hasPOF = false;
  }
  NCollection_List<TopoDS_Shape> aLOn;
  for (NCollection_List<TopoDS_Shape>::Iterator it(theLF); it.More(); it.Next())
  {
    gp_Pnt   aP;
    gp_Pnt2d aP2d;
    if (BOPTools_AlgoTools3D::PointInFace(TopoDS::Face(it.Value()), aP, aP2d, aCtx) != 0)
    {
      return theLF;
    }
    BRepClass_FaceClassifier aClf(theOF, aP, Precision::Confusion());
    bool                     isOn = aClf.State() != TopAbs_OUT;
    if (!isOn && hasPOF)
    {
      try
      {
        isOn = BRepClass_FaceClassifier(TopoDS::Face(it.Value()), aPOF, Precision::Confusion())
                 .State()
               != TopAbs_OUT;
      }
      catch (const Standard_Failure&)
      {
        isOn = false;
      }
    }
    // A piece the offset face overlaps only in part, neither one's point
    // inside the other: the chamfer of #363's Thickness001 at 1, its top
    // removed (the Intersection join), the piece from the side's offset up
    // to the top's plane, 14.41 to 15, the chamfer's offset 14.71 to 15.71.
    // Points over the piece, any of them on the face.
    if (!isOn)
    {
      const TopoDS_Face& aPF = TopoDS::Face(it.Value());
      double             aU1, aU2, aV1, aV2;
      BRepTools::UVBounds(aPF, aU1, aU2, aV1, aV2);
      const occ::handle<Geom_Surface> aS = BRep_Tool::Surface(aPF);
      constexpr int                   aNbS = 5;
      for (int i = 0; i < aNbS && !isOn && !aS.IsNull(); ++i)
      {
        for (int j = 0; j < aNbS && !isOn; ++j)
        {
          const gp_Pnt2d aUV(aU1 + (i + 0.5) * (aU2 - aU1) / aNbS,
                             aV1 + (j + 0.5) * (aV2 - aV1) / aNbS);
          try
          {
            if (BRepClass_FaceClassifier(aPF, aUV, Precision::PConfusion()).State() == TopAbs_IN)
            {
              isOn = BRepClass_FaceClassifier(theOF,
                                              aS->Value(aUV.X(), aUV.Y()),
                                              Precision::Confusion())
                       .State()
                     == TopAbs_IN;
            }
          }
          catch (const Standard_Failure&)
          {
          }
        }
      }
    }
    if (isOn)
    {
      aLOn.Append(it.Value());
    }
    else
    {
      SHOW_TOPO_SHAPE(it.Value(), "PieceOffTheFace");
    }
  }
  return aLOn;
}

//=======================================================================
// A face of the shape that is moved, with its offset, the side it is moved
// to (against its normal as the shape holds it, or along it) and its box
// grown by that offset: for DropPiecesNearerThanTheOffset().
//=======================================================================
namespace
{
struct MovedFace
{
  TopoDS_Face Face;
  double      Offset   = 0.;
  bool        IsInward = false;
  Bnd_Box     Box;
};
} // namespace

//=======================================================================
// Whether a piece hangs: has an edge no other piece runs along (theEdgeUse:
// how many times the pieces run along each of their edges).
//=======================================================================
static bool HangsLoose(
  const TopoDS_Shape&                                                    thePiece,
  const NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher>& theEdgeUse)
{
  for (TopExp_Explorer anExp(thePiece, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const int* aNb = theEdgeUse.Seek(anExp.Current());
    if (aNb && *aNb == 1 && !BRep_Tool::Degenerated(TopoDS::Edge(anExp.Current())))
    {
      return true;
    }
  }
  return false;
}

//=======================================================================
// Of the pieces of a moved face (theFI), the ones that are part of the
// offset: no point of the offset of a shape is nearer to a moved face than
// that face is moved, and a piece that is, lies where the other face's
// offset has taken the room -- beyond the line the two offsets meet in.
// A point is too near where its foot on another moved face's surface lies
// in that face, nearer than the face is moved, on the side the face is
// moved to: the room its offset takes. (A sheet is moved to one side only,
// and the back of another layer of it, close by, takes no room: a wall
// whose offset is in two right pieces, a second wall standing behind one
// of them with its back to it, lost that piece otherwise, and the shell
// left was valid. The distance to a face's boundary is not asked: no case
// needed it.) A piece goes when it hangs
// (HangsLoose) and is too near at every point asked: one inside it and,
// that one too near, points over it, five at the least (a piece too small
// or too thin for the points to fall in is not judged by one of them). The
// face's own offset is not asked, nor a face that is not moved. When all
// pieces of a face would go, all stay.
//=======================================================================
static NCollection_List<TopoDS_Shape> PiecesClearOfTheOthers(
  const TopoDS_Shape&                                                    theFI,
  const NCollection_List<TopoDS_Shape>&                                  thePieces,
  const NCollection_List<MovedFace>&                                     theMoved,
  const double                                                           theTol,
  const NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher>& theEdgeUse)
{
  occ::handle<IntTools_Context> aCtx        = new IntTools_Context();
  auto                          anIsTooNear = [&](const gp_Pnt& theP) {
    for (NCollection_List<MovedFace>::Iterator it(theMoved); it.More(); it.Next())
    {
      const MovedFace& aM = it.Value();
      if (aM.Face.IsSame(theFI) || aM.Box.IsOut(theP))
      {
        continue;
      }
      GeomAPI_ProjectPointOnSurf& aProj = aCtx->ProjPS(aM.Face);
      aProj.Perform(theP);
      if (aProj.IsDone() && aProj.NbPoints() > 0 && aM.Offset - aProj.LowerDistance() > theTol)
      {
        double aU = 0., aV = 0.;
        aProj.LowerDistanceParameters(aU, aV);
        if (aCtx->IsPointInFace(aM.Face, gp_Pnt2d(aU, aV)))
        {
          gp_Pnt aFoot;
          gp_Vec aDU, aDV;
          aCtx->SurfaceAdaptor(aM.Face).D1(aU, aV, aFoot, aDU, aDV);
          gp_Vec aN = aDU.Crossed(aDV);
          if ((aM.Face.Orientation() == TopAbs_REVERSED) != aM.IsInward)
          {
            aN.Reverse();
          }
          if (aProj.LowerDistance() <= theTol || gp_Vec(aFoot, theP).Dot(aN) > 0.)
          {
            return true;
          }
        }
      }
    }
    return false;
  };
  NCollection_List<TopoDS_Shape> aClear;
  for (NCollection_List<TopoDS_Shape>::Iterator it(thePieces); it.More(); it.Next())
  {
    const TopoDS_Face& aPF = TopoDS::Face(it.Value());
    if (!HangsLoose(aPF, theEdgeUse))
    {
      aClear.Append(it.Value());
      continue;
    }
    bool isTooNear = false;
    try
    {
      gp_Pnt   aP;
      gp_Pnt2d aP2d;
      if (BOPTools_AlgoTools3D::PointInFace(aPF, aP, aP2d, aCtx) != 0)
      {
        return thePieces;
      }
      isTooNear = anIsTooNear(aP);
      if (isTooNear)
      {
        double aU1, aU2, aV1, aV2;
        BRepTools::UVBounds(aPF, aU1, aU2, aV1, aV2);
        const occ::handle<Geom_Surface> aS       = BRep_Tool::Surface(aPF);
        constexpr int                   aNbS     = 4;
        constexpr int                   aNbLeast = 5;
        int                             aNbAsked = 1;
        for (int i = 0; i < aNbS && isTooNear && !aS.IsNull(); ++i)
        {
          for (int j = 0; j < aNbS && isTooNear; ++j)
          {
            const gp_Pnt2d aUV(aU1 + (i + 0.5) * (aU2 - aU1) / aNbS,
                               aV1 + (j + 0.5) * (aV2 - aV1) / aNbS);
            if (!aCtx->IsPointInFace(aPF, aUV))
            {
              continue;
            }
            ++aNbAsked;
            isTooNear = anIsTooNear(aS->Value(aUV.X(), aUV.Y()));
          }
        }
        isTooNear = isTooNear && aNbAsked >= aNbLeast;
      }
    }
    catch (const Standard_Failure&)
    {
      return thePieces;
    }
    if (!isTooNear)
    {
      aClear.Append(it.Value());
    }
    else
    {
      SHOW_TOPO_SHAPE(it.Value(), "PieceNearerThanTheOffset");
    }
  }
  return aClear.IsEmpty() ? thePieces : aClear;
}

//=======================================================================
// Takes from the faces the loops built in several pieces (theFaces, their
// pieces in theImage) the pieces that hang and lie nearer to another moved
// face than that face is moved, and says whether one was taken.
// The loops make a face of every cell their edges close and keep both
// pieces of an edge they cut (BRepAlgo_Loop), so the piece beyond the line
// two offsets meet in stood beside the right one: a sheet bent by a round
// of 2 and moved by 3 toward the round's inside, floor and wall crossing,
// each kept the strip beyond the other -- four faces in two shells, 120 for
// 100, called valid. On a solid such pieces mostly close into a lump of
// their own, which is taken away whole for being inside out; those do not
// hang and are left to that (a plate of two squares and a neck, shrunk
// until it splits: the pieces of its two ends between the neck's walls).
// Where they hang they stayed there too: a plate with its edges rounded,
// hollowed by more than the rounds, 1975.65 for 1981.66 and called valid.
//=======================================================================
static bool DropPiecesNearerThanTheOffset(
  const NCollection_List<TopoDS_Shape>&                                     theFaces,
  const TopoDS_Shape&                                                       theFaceComp,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>&      theRemoved,
  const BRepAlgo_Image&                                                     theInitOffsetFace,
  const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>& theFaceOffset,
  const double                                                              theOffset,
  const double                                                              theTol,
  BRepAlgo_Image&                                                           theImage)
{
  bool isCut = false;
  for (NCollection_List<TopoDS_Shape>::Iterator it(theFaces); it.More() && !isCut; it.Next())
  {
    isCut = theImage.HasImage(it.Value()) && theImage.Image(it.Value()).Extent() > 1;
  }
  if (!isCut)
  {
    return false;
  }
  // How many times the pieces run along each of their edges.
  NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> anEdgeUse;
  for (NCollection_List<TopoDS_Shape>::Iterator it(theFaces); it.More(); it.Next())
  {
    NCollection_List<TopoDS_Shape> aPieces;
    if (theImage.HasImage(it.Value()))
    {
      aPieces = theImage.Image(it.Value());
    }
    else
    {
      aPieces.Append(it.Value());
    }
    for (NCollection_List<TopoDS_Shape>::Iterator itP(aPieces); itP.More(); itP.Next())
    {
      for (TopExp_Explorer anExp(itP.Value(), TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        if (int* aNb = anEdgeUse.ChangeSeek(anExp.Current()))
        {
          ++*aNb;
        }
        else
        {
          anEdgeUse.Bind(anExp.Current(), 1);
        }
      }
    }
  }
  // The faces that are moved, and the face each offset face is of: listed
  // when the first hanging piece of a face in several is found.
  NCollection_List<MovedFace>                                              aMoved;
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> anOrigin;
  bool                                                                     isListed   = false;
  auto                                                                     aListMoved = [&]() {
    isListed = true;
    for (TopExp_Explorer anExp(theFaceComp, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      const TopoDS_Shape& aFI = anExp.Current();
      if (theRemoved.Contains(aFI) || !theInitOffsetFace.HasImage(aFI))
      {
        continue;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator it(theInitOffsetFace.Image(aFI)); it.More();
           it.Next())
      {
        if (!anOrigin.IsBound(it.Value()))
        {
          anOrigin.Bind(it.Value(), aFI);
        }
      }
      MovedFace aM;
      aM.Face = TopoDS::Face(aFI);
      const double* anOff = theFaceOffset.Seek(aFI);
      aM.Offset = std::abs(anOff ? *anOff : theOffset);
      aM.IsInward = (anOff ? *anOff : theOffset) < 0.;
      if (aM.Offset <= theTol)
      {
        continue;
      }
      BRepBndLib::Add(aM.Face, aM.Box);
      aM.Box.Enlarge(aM.Offset);
      aMoved.Append(aM);
    }
  };
  bool isTaken = false;
  for (NCollection_List<TopoDS_Shape>::Iterator it(theFaces); it.More(); it.Next())
  {
    if (!theImage.HasImage(it.Value()) || theImage.Image(it.Value()).Extent() < 2)
    {
      continue;
    }
    const NCollection_List<TopoDS_Shape> aPieces   = theImage.Image(it.Value());
    bool                                 isHanging = false;
    for (NCollection_List<TopoDS_Shape>::Iterator itP(aPieces); itP.More() && !isHanging;
         itP.Next())
    {
      isHanging = HangsLoose(itP.Value(), anEdgeUse);
    }
    if (!isHanging)
    {
      continue;
    }
    if (!isListed)
    {
      aListMoved();
    }
    const TopoDS_Shape* aFI = anOrigin.Seek(it.Value());
    if (!aFI)
    {
      continue;
    }
    const NCollection_List<TopoDS_Shape> aClear =
      PiecesClearOfTheOthers(*aFI, aPieces, aMoved, std::max(10. * theTol, 1.e-6), anEdgeUse);
    if (aClear.Extent() == aPieces.Extent())
    {
      continue;
    }
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aKept;
    for (NCollection_List<TopoDS_Shape>::Iterator itP(aClear); itP.More(); itP.Next())
    {
      aKept.Add(itP.Value());
    }
    for (NCollection_List<TopoDS_Shape>::Iterator itP(aPieces); itP.More(); itP.Next())
    {
      if (!aKept.Contains(itP.Value()))
      {
        theImage.Remove(itP.Value());
        isTaken = true;
      }
    }
  }
  return isTaken;
}

//=======================================================================
// static methods
//=======================================================================
static void GetEnlargedFaces(
  const NCollection_List<TopoDS_Shape>&                                                theFaces,
  const NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theMapSF,
  const NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theMES,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>& theFacesOrigins,
  BRepAlgo_Image&                                                           theImage,
  NCollection_List<TopoDS_Shape>&                                           theLSF);

static bool BuildShellsCompleteInter(const NCollection_List<TopoDS_Shape>& theLF,
                                     BRepAlgo_Image&                       theImage,
                                     TopoDS_Shape&                         theShells,
                                     const Message_ProgressRange&          theRange);

static bool GetSubShapes(const TopoDS_Shape&    theShape,
                         const TopAbs_ShapeEnum theSSType,
                         TopoDS_Shape&          theResult);

static void UpdateInitOffset(BRepAlgo_Image&         myInitOffset,
                             BRepAlgo_Image&         myImageOffset,
                             const TopoDS_Shape&     myOffsetShape,
                             const TopAbs_ShapeEnum& theShapeType);

static void RemoveShapes(TopoDS_Shape& theS, const NCollection_List<TopoDS_Shape>& theLS);

static bool IsSolid(const TopoDS_Shape& theS);

static void UpdateHistory(const NCollection_List<TopoDS_Shape>& theLF,
                          BOPAlgo_Builder&                      theGF,
                          BRepAlgo_Image&                       theImage);

static void RemoveSeamAndDegeneratedEdges(const TopoDS_Face& theFace,
                                          const TopoDS_Face& theOldFace);

static bool TrimEdge(
  TopoDS_Edge&                                                              NE,
  const occ::handle<BRepAlgo_AsDes>&                                        AsDes2d,
  occ::handle<BRepAlgo_AsDes>&                                              AsDes,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>& theETrimEInf,
  const TopoDS_Vertex&                  theJoint   = TopoDS_Vertex(),
  const NCollection_List<TopoDS_Shape>* theOrigins = nullptr);

static bool TrimEdges(
  const NCollection_List<TopoDS_Shape>&                                          theLFaces,
  const double                                                                   theOffset,
  const BRepOffset_Analyse&                                                      Analyse,
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theMapSF,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theMES,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theBuild,
  occ::handle<BRepAlgo_AsDes>&                                                   theAsDes,
  occ::handle<BRepAlgo_AsDes>&                                                   theAsDes2d,
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>&                 theNewEdges,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theETrimEInf,
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>&
    theEdgesOrigins);

static void AppendToList(NCollection_List<TopoDS_Shape>& theL, const TopoDS_Shape& theS);

//! Adds theS to theMap; true only when it was not there. An indexed map's
//! Add() returns the key's index, found or new, and is never 0.
static bool AddNew(NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theMap,
                   const TopoDS_Shape&                                            theS)
{
  const int aNb = theMap.Extent();
  return theMap.Add(theS) > aNb;
}

static BRepOffset_Error checkSinglePoint(const double                            theUParam,
                                         const double                            theVParam,
                                         const occ::handle<Geom_Surface>&        theSurf,
                                         const NCollection_DynamicArray<gp_Pnt>& theBadPoints);

//---------------------------------------------------------------------
static void UpdateTolerance(
  TopoDS_Shape&                                                        theShape,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theFaces,
  const TopoDS_Shape&                                                  theInitShape);

static double ComputeMaxDist(const gp_Pln&                  thePlane,
                             const occ::handle<Geom_Curve>& theCrv,
                             const double                   theFirst,
                             const double                   theLast);

static void CorrectSolid(TopoDS_Solid& theSol, NCollection_List<TopoDS_Shape>& theSolList);

//---------------------------------------------------------------------

static TopAbs_Orientation OrientationOfEdgeInFace(const TopoDS_Edge& theEdge,
                                                  const TopoDS_Face& theFace)
{
  TopAbs_Orientation anOr = TopAbs_EXTERNAL;

  TopExp_Explorer Explo(theFace, TopAbs_EDGE);
  for (; Explo.More(); Explo.Next())
  {
    const TopoDS_Shape& anEdge = Explo.Current();
    if (anEdge.IsSame(theEdge))
    {
      anOr = anEdge.Orientation();
      break;
    }
  }

  return anOr;
}

//
static bool FindParameter(const TopoDS_Vertex& V, const TopoDS_Edge& E, double& U)
{
  // Search the vertex in the edge

  bool               rev = false;
  TopoDS_Shape       VF;
  TopAbs_Orientation orient = TopAbs_INTERNAL;

  TopoDS_Iterator itv(E.Oriented(TopAbs_FORWARD));

  // if the edge has no vertices
  // and is degenerated use the vertex orientation
  // RLE, june 94

  if (!itv.More() && BRep_Tool::Degenerated(E))
  {
    orient = V.Orientation();
  }

  while (itv.More())
  {
    const TopoDS_Shape& Vcur = itv.Value();
    if (V.IsSame(Vcur))
    {
      if (VF.IsNull())
      {
        VF = Vcur;
      }
      else
      {
        rev = E.Orientation() == TopAbs_REVERSED;
        if (Vcur.Orientation() == V.Orientation())
        {
          VF = Vcur;
        }
      }
    }
    itv.Next();
  }

  if (!VF.IsNull())
  {
    orient = VF.Orientation();
  }

  double f, l;

  if (orient == TopAbs_FORWARD)
  {
    BRep_Tool::Range(E, f, l);
    // return (rev) ? l : f;
    U = (rev) ? l : f;
    return true;
  }

  else if (orient == TopAbs_REVERSED)
  {
    BRep_Tool::Range(E, f, l);
    // return (rev) ? f : l;
    U = (rev) ? f : l;
    return true;
  }

  else
  {
    TopLoc_Location                L;
    const occ::handle<Geom_Curve>& C = BRep_Tool::Curve(E, L, f, l);
    L                                = L.Predivided(V.Location());
    if (!C.IsNull() || BRep_Tool::Degenerated(E))
    {
      NCollection_List<occ::handle<BRep_PointRepresentation>>::Iterator itpr(
        (*((occ::handle<BRep_TVertex>*)&V.TShape()))->Points());

      while (itpr.More())
      {
        const occ::handle<BRep_PointRepresentation>& pr = itpr.Value();
        if (pr->IsPointOnCurve(C, L))
        {
          double p   = pr->Parameter();
          double res = p; // SVV 4 nov 99 - to avoid warnings on Linux
          if (!C.IsNull())
          {
            // Closed curves RLE 16 june 94
            if (Precision::IsNegativeInfinite(f))
            {
              // return pr->Parameter();//p;
              U = pr->Parameter();
              return true;
            }
            if (Precision::IsPositiveInfinite(l))
            {
              // return pr->Parameter();//p;
              U = pr->Parameter();
              return true;
            }
            gp_Pnt Pf  = C->Value(f).Transformed(L.Transformation());
            gp_Pnt Pl  = C->Value(l).Transformed(L.Transformation());
            double tol = BRep_Tool::Tolerance(V);
            if (Pf.Distance(Pl) < tol)
            {
              if (Pf.Distance(BRep_Tool::Pnt(V)) < tol)
              {
                if (V.Orientation() == TopAbs_FORWARD)
                {
                  res = f; // p = f;
                }
                else
                {
                  res = l; // p = l;
                }
              }
            }
            // A curve two edges share, periodic: the vertex at the end
            // they share has its parameter on the curve from the other one,
            // a period off this one's range -- a section circle split at
            // the side's seam, the second half's range from 0, the seam's
            // vertex at 2 pi from the first. Taken as it was, the half was
            // trimmed the long way round, over the first: a groove of two
            // faces, both bottoms removed, the Intersection join, invalid.
            else if (C->IsPeriodic())
            {
              const double aEps = Precision::PConfusion();
              if (res < f - aEps || res > l + aEps)
              {
                const double aP = C->Period();
                const double aR = res + std::ceil((f - aEps - res) / aP) * aP;
                if (aR <= l + aEps)
                {
                  res = aR;
                }
              }
            }
          }
          // return res;//p;
          U = res;
          return true;
        }
        itpr.Next();
      }
    }
    else
    {
      // no 3d curve !!
      // let us try with the first pcurve
      occ::handle<Geom2d_Curve> PC;
      occ::handle<Geom_Surface> S;
      BRep_Tool::CurveOnSurface(E, PC, S, L, f, l);
      L = L.Predivided(V.Location());
      NCollection_List<occ::handle<BRep_PointRepresentation>>::Iterator itpr(
        (*((occ::handle<BRep_TVertex>*)&V.TShape()))->Points());

      while (itpr.More())
      {
        const occ::handle<BRep_PointRepresentation>& pr = itpr.Value();
        if (pr->IsPointOnCurveOnSurface(PC, S, L))
        {
          double p = pr->Parameter();
          // Closed curves RLE 16 june 94
          if (PC->IsClosed())
          {
            if ((p == PC->FirstParameter()) || (p == PC->LastParameter()))
            {
              if (V.Orientation() == TopAbs_FORWARD)
              {
                p = PC->FirstParameter();
              }
              else
              {
                p = PC->LastParameter();
              }
            }
          }
          // return p;
          U = p;
          return true;
        }
        itpr.Next();
      }
    }
  }

  // throw Standard_NoSuchObject("BRep_Tool:: no parameter on edge");
  return false;
}

//=======================================================================
// function : GetEdgePoints
// purpose  : gets the first, last and middle points of the edge
//=======================================================================
static void GetEdgePoints(const TopoDS_Edge& anEdge,
                          const TopoDS_Face& aFace,
                          gp_Pnt&            fPnt,
                          gp_Pnt&            mPnt,
                          gp_Pnt&            lPnt)
{
  double                    f, l;
  occ::handle<Geom2d_Curve> theCurve = BRep_Tool::CurveOnSurface(anEdge, aFace, f, l);
  gp_Pnt2d                  fPnt2d   = theCurve->Value(f);
  gp_Pnt2d                  lPnt2d   = theCurve->Value(l);
  gp_Pnt2d                  mPnt2d   = theCurve->Value(0.5 * (f + l));
  occ::handle<Geom_Surface> aSurf    = BRep_Tool::Surface(aFace);
  fPnt                               = aSurf->Value(fPnt2d.X(), fPnt2d.Y());
  lPnt                               = aSurf->Value(lPnt2d.X(), lPnt2d.Y());
  mPnt                               = aSurf->Value(mPnt2d.X(), mPnt2d.Y());
}

//=======================================================================
// function : FillContours
// purpose  : fills free boundary contours and faces connected (MapEF)
//=======================================================================
static void FillContours(
  const TopoDS_Shape&       aShape,
  const BRepOffset_Analyse& Analyser,
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>&
                                                                            Contours,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>& MapEF)
{
  NCollection_List<TopoDS_Shape> Edges;

  TopExp_Explorer        Explo(aShape, TopAbs_FACE);
  BRepTools_WireExplorer Wexp;

  for (; Explo.More(); Explo.Next())
  {
    TopoDS_Face     aFace = TopoDS::Face(Explo.Current());
    TopoDS_Iterator itf(aFace);
    for (; itf.More(); itf.Next())
    {
      TopoDS_Wire aWire = TopoDS::Wire(itf.Value());
      for (Wexp.Init(aWire, aFace); Wexp.More(); Wexp.Next())
      {
        const TopoDS_Edge& anEdge = Wexp.Current();
        if (BRep_Tool::Degenerated(anEdge))
        {
          continue;
        }
        const NCollection_List<BRepOffset_Interval>& Lint = Analyser.Type(anEdge);
        if (!Lint.IsEmpty() && Lint.First().Type() == ChFiDS_FreeBound)
        {
          MapEF.Bind(anEdge, aFace);
          Edges.Append(anEdge);
        }
      }
    }
  }

  NCollection_List<TopoDS_Shape>::Iterator itl;
  while (!Edges.IsEmpty())
  {
    TopoDS_Edge StartEdge = TopoDS::Edge(Edges.First());
    Edges.RemoveFirst();
    TopoDS_Vertex StartVertex, CurVertex;
    TopExp::Vertices(StartEdge, StartVertex, CurVertex, true);
    NCollection_List<TopoDS_Shape> aContour;
    aContour.Append(StartEdge);
    while (!CurVertex.IsSame(StartVertex))
    {
      for (itl.Initialize(Edges); itl.More(); itl.Next())
      {
        TopoDS_Edge   anEdge = TopoDS::Edge(itl.Value());
        TopoDS_Vertex V1, V2;
        TopExp::Vertices(anEdge, V1, V2);
        if (V1.IsSame(CurVertex) || V2.IsSame(CurVertex))
        {
          aContour.Append(anEdge);
          CurVertex = (V1.IsSame(CurVertex)) ? V2 : V1;
          Edges.Remove(itl);
          break;
        }
      }
    }
    Contours.Add(StartVertex, aContour);
  }
}

//
//-----------------------------------------------------------------------
//
//=================================================================================================

BRepOffset_MakeOffset::BRepOffset_MakeOffset()
{
  myAsDes = new BRepAlgo_AsDes();
}

//=================================================================================================

BRepOffset_MakeOffset::BRepOffset_MakeOffset(const TopoDS_Shape&          S,
                                             const double                 Offset,
                                             const double                 Tol,
                                             const BRepOffset_Mode        Mode,
                                             const bool                   Inter,
                                             const bool                   SelfInter,
                                             const GeomAbs_JoinType       Join,
                                             const bool                   Thickening,
                                             const bool                   RemoveIntEdges,
                                             const Message_ProgressRange& theRange)
    : myOffset(Offset),
      myTol(Tol),
      myInitialShape(S),
      myShape(S),
      myMode(Mode),
      myInter(Inter),
      mySelfInter(SelfInter),
      myJoin(Join),
      myThickening(Thickening),
      myRemoveIntEdges(RemoveIntEdges),
      myDone(false)
{
  myAsDes                  = new BRepAlgo_AsDes();
  myIsLinearizationAllowed = true;

  MakeOffsetShape(theRange);
}

//=================================================================================================

void BRepOffset_MakeOffset::Initialize(const TopoDS_Shape&    S,
                                       const double           Offset,
                                       const double           Tol,
                                       const BRepOffset_Mode  Mode,
                                       const bool             Inter,
                                       const bool             SelfInter,
                                       const GeomAbs_JoinType Join,
                                       const bool             Thickening,
                                       const bool             RemoveIntEdges)
{
  myOffset                 = Offset;
  myInitialShape           = S;
  myShape                  = S;
  myTol                    = Tol;
  myMode                   = Mode;
  myInter                  = Inter;
  mySelfInter              = SelfInter;
  myJoin                   = Join;
  myThickening             = Thickening;
  myRemoveIntEdges         = RemoveIntEdges;
  myIsLinearizationAllowed = true;
  myDone                   = false;
  myIsPerformSewing        = false;
  myIsPlanar               = false;
  Clear();
}

//=================================================================================================

void BRepOffset_MakeOffset::Clear()
{
  myOffsetShape.Nullify();
  myInitOffsetFace.Clear();
  myInitOffsetEdge.Clear();
  myImageOffset.Clear();
  myImageVV.Clear();
  myFaces.Clear();
  myOriginalFaces.Clear();
  myFaceOffset.Clear();
  myEdgeIntEdges.Clear();
  myAsDes->Clear();
  myDone = false;
  myGenerated.Clear();
  myResMap.Clear();
}

//=================================================================================================

void BRepOffset_MakeOffset::AllowLinearization(const bool theIsAllowed)
{
  myIsLinearizationAllowed = theIsAllowed;
}

//=================================================================================================

void BRepOffset_MakeOffset::AddFace(const TopoDS_Face& F)
{

  myOriginalFaces.Add(F);
}

//=================================================================================================

void BRepOffset_MakeOffset::SetOffsetOnFace(const TopoDS_Face& F, const double Off)
{
  myFaceOffset.Bind(F, Off);
}

//=================================================================================================

static void RemoveCorks(TopoDS_Shape&                                                  S,
                        NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& Faces)
{
  TopoDS_Compound SS;
  BRep_Builder    B;
  B.MakeCompound(SS);
  //-----------------------------------------------------
  // Construction of a shape without caps.
  // and Orientation of caps as in shape S.
  //-----------------------------------------------------
  TopExp_Explorer exp(S, TopAbs_FACE);
  for (; exp.More(); exp.Next())
  {
    const TopoDS_Shape& Cork = exp.Current();
    if (!Faces.Contains(Cork))
    {
      B.Add(SS, Cork);
    }
    else
    {
      Faces.RemoveKey(Cork);
      Faces.Add(Cork); // to reset it with proper orientation.
    }
  }
  S = SS;
}

//=================================================================================================

static bool IsConnectedShell(const TopoDS_Shape& S)
{
  BRepTools_Quilt Glue;
  Glue.Add(S);

  TopoDS_Shape    SS = Glue.Shells();
  TopExp_Explorer Explo(SS, TopAbs_SHELL);
  Explo.Next();
  return !Explo.More();
}

//=================================================================================================

static void MakeList(NCollection_List<TopoDS_Shape>& OffsetFaces,
                     const BRepAlgo_Image&           myInitOffsetFace,
                     const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& myFaces)
{
  NCollection_List<TopoDS_Shape>::Iterator itLOF(myInitOffsetFace.Roots());
  for (; itLOF.More(); itLOF.Next())
  {
    const TopoDS_Shape& Root = itLOF.Value();
    if (!myFaces.Contains(Root))
    {
      if (myInitOffsetFace.HasImage(Root))
      {
        NCollection_List<TopoDS_Shape>::Iterator aItLS(myInitOffsetFace.Image(Root));
        for (; aItLS.More(); aItLS.Next())
        {
          OffsetFaces.Append(aItLS.Value());
        }
      }
    }
  }
}

//=================================================================================================

static void EvalMax(const TopoDS_Shape& S, double& Tol)
{
  TopExp_Explorer exp;
  for (exp.Init(S, TopAbs_VERTEX); exp.More(); exp.Next())
  {
    const TopoDS_Vertex& V    = TopoDS::Vertex(exp.Current());
    double               TolV = BRep_Tool::Tolerance(V);
    if (TolV > Tol)
    {
      Tol = TolV;
    }
  }
}

//! In a thick solid's last attempt (MakeThickSolid), the tangent edges of
//! the tubes of one removed face that ToContext() found passing through
//! each other, two by two: for Intersection3D() to cut each tube by the
//! other, and MakeOffsetShape() to drop what of each lies within the other.
static thread_local NCollection_List<TopoDS_Shape> theTubePairs;

// Whether the loops of this computation make every band of a periodic face
// (BRepAlgo_LoopEverySeamBand, asked for in Intersection3D()).
static thread_local bool theIsEverySeamBand = false;

//! How deep in thick solids the thread is: one makes others, of the pieces
//! and the split shapes it falls back to.
static thread_local int theThickSolidDepth = 0;

// The plain offset of a solid: 1 while its first answer and the one by
// orientation are made (MakeOffsetShape), and whether the answer just made was
// refused for being inside out.
static thread_local int  theInsideOutAttempt   = 0;
static thread_local bool theWasTurnedInsideOut = false;

// Whether the computation under way has taken a piece from a moved face for
// lying nearer to another moved face than that one is moved: set by
// MakeLoops(), read by the net MakeOffsetShape() ends with, which clears it
// when the computation begins and puts back what stood before when it ends,
// by an exception too -- an offset made within another one has its own. (A
// member of the class would say it plainer, and would change the layout of
// an exported class. MakeLoops() runs on the thread MakeOffsetShape() is
// called on.)
static thread_local bool theTookNearPieces = false;

namespace
{
//! An edge an offset face was given (BuildOffsetByArc) although the face
//! across it was turned inside out by the offset, or shrunk to nothing, and
//! is not stored.
struct EdgeAcrossTurnedFace
{
  const BRepOffset_MakeOffset* myOwner;
  TopoDS_Face                  myFace;
  TopoDS_Edge                  myEdge;
};
} // namespace

//! The edges of the computations of this thread that lie across a face the
//! offset turned inside out, from BuildOffsetByArc() to
//! dropEdgesBeyondNewEdges(), which takes its owner's away. A computation
//! that ends before that, by a return or an exception, takes its own away as
//! it leaves MakeOffsetShape() (forgetEdgesAcrossTurnedFaces): none stays
//! behind to hold faces and edges alive, or to be met by another computation
//! at the same address.
static thread_local std::vector<EdgeAcrossTurnedFace> theEdgesAcrossTurnedFaces;

namespace
{
//! The line a round shrank to under the offset, its axis, where its two long
//! edges got no one image for being of different length: a round that mitres
//! with the rounds beside it (isMitredVanishedRound).
struct ShrunkRoundLine
{
  const BRepOffset_MakeOffset* myOwner;
  gp_Lin                       myLine;
};
} // namespace

//! Those lines of the computations of this thread, from MakeOffsetFaces() to
//! MakeShells(). Each computation takes its own away as it begins with its
//! faces and as it leaves MakeOffsetShape().
static thread_local std::vector<ShrunkRoundLine> theShrunkRoundLines;

//! How many times the faces of an answer of this thread were sewn along such
//! lines (sewAlongShrunkRounds): MakeOffsetShape() looks at an answer made
//! so once more before it gives it.
static thread_local int theNbSewnAlongShrunkRounds = 0;

//! Takes away the lines of shrunk rounds that theOwner noted.
static void forgetShrunkRoundLines(const BRepOffset_MakeOffset* theOwner)
{
  for (std::vector<ShrunkRoundLine>::iterator anIt = theShrunkRoundLines.begin();
       anIt != theShrunkRoundLines.end();)
  {
    anIt = anIt->myOwner == theOwner ? theShrunkRoundLines.erase(anIt) : anIt + 1;
  }
}

static bool IsSoundSolid(const TopoDS_Shape& theShape);

//! Takes away the edges across turned faces that theOwner noted.
static void forgetEdgesAcrossTurnedFaces(const BRepOffset_MakeOffset* theOwner)
{
  for (std::vector<EdgeAcrossTurnedFace>::iterator anIt = theEdgesAcrossTurnedFaces.begin();
       anIt != theEdgesAcrossTurnedFaces.end();)
  {
    anIt = anIt->myOwner == theOwner ? theEdgesAcrossTurnedFaces.erase(anIt) : anIt + 1;
  }
}

//! Whether theE is a whole closed edge with no more than one point of
//! vertices on it: one vertex at both ends, and the vertices put on it
//! since (BRepAlgo_AsDes) all at one point, the one where a closed edge ends.
static bool isWholeClosedEdge(const TopoDS_Edge& theE, const occ::handle<BRepAlgo_AsDes>& theAsDes)
{
  TopoDS_Vertex aV1, aV2;
  TopExp::Vertices(theE, aV1, aV2);
  if (aV1.IsNull() || !aV1.IsSame(aV2))
  {
    return false;
  }
  if (!theAsDes->HasDescendant(theE))
  {
    return true;
  }
  bool   isFirst = true;
  gp_Pnt aP0;
  double aTol0 = 0.;
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(theAsDes->Descendant(theE)); anIt.More();
       anIt.Next())
  {
    if (anIt.Value().ShapeType() != TopAbs_VERTEX)
    {
      return false;
    }
    const TopoDS_Vertex& aV = TopoDS::Vertex(anIt.Value());
    if (isFirst)
    {
      aP0     = BRep_Tool::Pnt(aV);
      aTol0   = BRep_Tool::Tolerance(aV);
      isFirst = false;
    }
    else if (aP0.Distance(BRep_Tool::Pnt(aV)) > aTol0 + BRep_Tool::Tolerance(aV))
    {
      return false;
    }
  }
  return true;
}

//! Whether theE lies on theF wholly on the side that theCut, an edge of theF
//! oriented as the face has it, cuts away: the face keeps what is on the left
//! of its edges, in its parameters, and theE is all on the right of theCut.
//! The side of a point is taken at the nearest of the cut's points, the
//! periods of the surface taken off the way to it. On a surface periodic both
//! ways (a torus) one closed edge does not divide the face, and "on the right
//! of it" is the nearer way round only: there theE counts as cut away only
//! within a quarter of each period of the cut, and further off the answer is
//! no.
static bool isCutAwayBy(const TopoDS_Face& theF, const TopoDS_Edge& theE, const TopoDS_Edge& theCut)
{
  const TopoDS_Face               aFF = TopoDS::Face(theF.Oriented(TopAbs_FORWARD));
  double                          aF1, aL1, aF2, aL2;
  const occ::handle<Geom2d_Curve> aC1 = BRep_Tool::CurveOnSurface(theE, aFF, aF1, aL1);
  const occ::handle<Geom2d_Curve> aC2 = BRep_Tool::CurveOnSurface(theCut, aFF, aF2, aL2);
  if (aC1.IsNull() || aC2.IsNull())
  {
    return false;
  }
  BRepAdaptor_Surface   aS(aFF, false);
  const double          aUPeriod = aS.IsUPeriodic() ? aS.UPeriod() : 0.;
  const double          aVPeriod = aS.IsVPeriodic() ? aS.VPeriod() : 0.;
  const bool            isTwice  = aUPeriod > 0. && aVPeriod > 0.;
  const double          aSign    = theCut.Orientation() == TopAbs_REVERSED ? -1. : 1.;
  const int             aNbCut = 48, aNbE = 12;
  std::vector<gp_Pnt2d> aP(aNbCut);
  std::vector<gp_Vec2d> aT(aNbCut);
  for (int i = 0; i < aNbCut; ++i)
  {
    aC2->D1(aF2 + (aL2 - aF2) * (i + 0.5) / aNbCut, aP[i], aT[i]);
  }
  for (int j = 0; j < aNbE; ++j)
  {
    const gp_Pnt2d aQ    = aC1->Value(aF1 + (aL1 - aF1) * (j + 0.5) / aNbE);
    double         aBest = RealLast(), aSide = 0., aBestDU = 0., aBestDV = 0.;
    for (int i = 0; i < aNbCut; ++i)
    {
      double aDU = aQ.X() - aP[i].X(), aDV = aQ.Y() - aP[i].Y();
      if (aUPeriod > 0.)
      {
        aDU -= aUPeriod * std::floor(aDU / aUPeriod + 0.5);
      }
      if (aVPeriod > 0.)
      {
        aDV -= aVPeriod * std::floor(aDV / aVPeriod + 0.5);
      }
      const double aD2 = aDU * aDU + aDV * aDV;
      if (aD2 < aBest)
      {
        aBest   = aD2;
        aSide   = aSign * (-aT[i].Y() * aDU + aT[i].X() * aDV);
        aBestDU = aDU;
        aBestDV = aDV;
      }
    }
    if (aBest < Precision::PConfusion() * Precision::PConfusion() || aSide >= 0.)
    {
      return false;
    }
    if (isTwice && (std::abs(aBestDU) > 0.25 * aUPeriod || std::abs(aBestDV) > 0.25 * aVPeriod))
    {
      return false;
    }
  }
  return true;
}

//! A face turned inside out by the offset is not stored, and yet each face
//! beside it was given the image of the edge it shared with it. Where the
//! face beside it has since met another face in a new edge, the true bound,
//! that image lies beyond the new edge and bounds nothing: the floor and the
//! wall of a cup thickened by more than its bend's radius meet in a circle,
//! and the floor's own circle, wider, made a ring of the strip between the two
//! where the floor is the disk within the new one. Such images are taken
//! from the face, where they are known to bound nothing: the ones of a face
//! that nothing has cut and no other face holds, each wholly on the side
//! that one new whole closed edge of the face cuts away, and closing their
//! loop among themselves (a whole circle, or the two halves a sewn rim comes
//! in). An image that ends on other edges is left: a straight bend's.
static void dropEdgesBeyondNewEdges(
  const BRepOffset_MakeOffset*                                         theOwner,
  const occ::handle<BRepAlgo_AsDes>&                                   theAsDes,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theNewEdges)
{
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aNoted;
  for (std::vector<EdgeAcrossTurnedFace>::iterator anIt = theEdgesAcrossTurnedFaces.begin();
       anIt != theEdgesAcrossTurnedFaces.end();)
  {
    if (anIt->myOwner != theOwner)
    {
      ++anIt;
      continue;
    }
    NCollection_List<TopoDS_Shape>* aL = aNoted.ChangeSeek(anIt->myFace);
    if (aL == nullptr)
    {
      aL = &aNoted(aNoted.Add(anIt->myFace, NCollection_List<TopoDS_Shape>()));
    }
    aL->Append(anIt->myEdge);
    anIt = theEdgesAcrossTurnedFaces.erase(anIt);
  }
  for (int aFI = 1; aFI <= aNoted.Extent(); ++aFI)
  {
    const TopoDS_Face& aF = TopoDS::Face(aNoted.FindKey(aFI));
    if (!theAsDes->HasDescendant(aF))
    {
      continue;
    }
    // the face's new whole closed edges
    NCollection_List<TopoDS_Shape> aCuts;
    for (NCollection_List<TopoDS_Shape>::Iterator aDIt(theAsDes->Descendant(aF)); aDIt.More();
         aDIt.Next())
    {
      if (theNewEdges.Contains(aDIt.Value())
          && isWholeClosedEdge(TopoDS::Edge(aDIt.Value()), theAsDes))
      {
        aCuts.Append(aDIt.Value());
      }
    }
    for (NCollection_List<TopoDS_Shape>::Iterator aCIt(aCuts); aCIt.More(); aCIt.Next())
    {
      const TopoDS_Edge& aCut = TopoDS::Edge(aCIt.Value());
      // the noted images beyond this new edge, as the face has them
      NCollection_List<TopoDS_Shape>                                  aBeyond;
      NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> aNbEnds;
      for (NCollection_List<TopoDS_Shape>::Iterator anEIt(aNoted(aFI)); anEIt.More(); anEIt.Next())
      {
        if (!theAsDes->HasAscendant(anEIt.Value())
            || theAsDes->Ascendant(anEIt.Value()).Extent() != 1
            || theAsDes->HasDescendant(anEIt.Value()))
        {
          continue;
        }
        TopoDS_Edge anE;
        for (NCollection_List<TopoDS_Shape>::Iterator aDIt(theAsDes->Descendant(aF)); aDIt.More();
             aDIt.Next())
        {
          if (aDIt.Value().IsSame(anEIt.Value()))
          {
            anE = TopoDS::Edge(aDIt.Value());
            break;
          }
        }
        if (anE.IsNull() || anE.IsSame(aCut) || !isCutAwayBy(aF, anE, aCut))
        {
          continue;
        }
        TopoDS_Vertex aV1, aV2;
        TopExp::Vertices(anE, aV1, aV2);
        if (aV1.IsNull() || aV2.IsNull())
        {
          continue;
        }
        aBeyond.Append(anE);
        for (int k = 0; k < 2; ++k)
        {
          const TopoDS_Vertex& aV  = k == 0 ? aV1 : aV2;
          int*                 aNb = aNbEnds.ChangeSeek(aV);
          if (aNb == nullptr)
          {
            aNbEnds.Bind(aV, 1);
          }
          else
          {
            ++*aNb;
          }
        }
      }
      // they close their loop among themselves: every end met twice
      bool isClosed = !aBeyond.IsEmpty();
      for (NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher>::Iterator aVIt(aNbEnds);
           aVIt.More() && isClosed;
           aVIt.Next())
      {
        isClosed = aVIt.Value() == 2;
      }
      if (!isClosed)
      {
        continue;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator aBIt(aBeyond); aBIt.More(); aBIt.Next())
      {
        theAsDes->Remove(aBIt.Value());
      }
    }
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::SetFaces()
{
  for (int ii = 1; ii <= myOriginalFaces.Extent(); ii++)
  {
    TopoDS_Face         aFace     = TopoDS::Face(myOriginalFaces(ii));
    const TopoDS_Shape* aPlanface = myFacePlanfaceMap.Seek(aFace);
    if (aPlanface)
    {
      aFace = TopoDS::Face(*aPlanface);
    }

    myFaces.Add(aFace);
    //-------------
    // MAJ SD.
    //-------------
    myInitOffsetFace.SetRoot(aFace);
    myInitOffsetFace.Bind(aFace, aFace);
    SHOW_TOPO_SHAPE(aFace, "aFace");
    myImageOffset.SetRoot(aFace);
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::SetFacesWithOffset()
{
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator anItmap(
    myFacePlanfaceMap);
  for (; anItmap.More(); anItmap.Next())
  {
    TopoDS_Face aFace     = TopoDS::Face(anItmap.Key());
    TopoDS_Face aPlanface = TopoDS::Face(anItmap.Value());
    if (myFaceOffset.IsBound(aFace))
    {
      double anOffset = myFaceOffset(aFace);
      myFaceOffset.UnBind(aFace);
      myFaceOffset.Bind(aPlanface, anOffset);
    }
  }
}

//=================================================================================================

// Whether a removed face meets a neighbour that stays at a concave edge, or
// at a tangent one.
static bool HasConcaveRemovedFace(
  const TopoDS_Shape&                                                  theShape,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theRemoved)
{
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEF;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, anEF);
  const double aSinTol = std::abs(std::sin(Precision::Angular()));
  for (int i = 1; i <= anEF.Extent(); ++i)
  {
    const NCollection_List<TopoDS_Shape>& aLF = anEF(i);
    if (aLF.Extent() != 2)
    {
      continue;
    }
    const TopoDS_Face& aF1 = TopoDS::Face(aLF.First());
    const TopoDS_Face& aF2 = TopoDS::Face(aLF.Last());
    if (theRemoved.Contains(aF1) == theRemoved.Contains(aF2))
    {
      continue;
    }
    const TopoDS_Edge& anE = TopoDS::Edge(anEF.FindKey(i));
    if (BRep_Tool::Degenerated(anE))
    {
      continue;
    }
    const ChFiDS_TypeOfConcavity aType = ChFi3d::DefineConnectType(anE, aF1, aF2, aSinTol, false);
    if (aType == ChFiDS_Concave || aType == ChFiDS_Tangential)
    {
      return true;
    }
  }
  return false;
}

//=======================================================================
// function : WallsCrossAtRemovedFace
// purpose  : Whether the inward offsets of two faces beside one removed face,
//            not touching each other, meet: the wall between them is thinner
//            than twice the thickness (a holed cone, its top removed: the
//            cone's offset and the hole's cross below the top). Intersection
//            off never intersects them -- they are not neighbours -- and the
//            thick solid came out a "valid" shell crossing itself, larger
//            than its input.
//=======================================================================
static bool WallsCrossAtRemovedFace(
  const TopoDS_Shape&                                                  theShape,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theRemoved,
  const double                                                         theOffset,
  const double                                                         theTol)
{
  if (theOffset >= 0. || theRemoved.IsEmpty())
  {
    return false;
  }
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEF;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, anEF);
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> anOffsets;
  NCollection_DataMap<TopoDS_Shape, Bnd_Box, TopTools_ShapeMapHasher>      aBoxes;
  for (int i = 1; i <= theRemoved.Extent(); ++i)
  {
    // The faces beside this removed face, in the shape's order.
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aBeside;
    for (TopExp_Explorer anExp(theRemoved(i), TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const NCollection_List<TopoDS_Shape>* aLF = anEF.Seek(anExp.Current());
      if (!aLF)
      {
        continue;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(*aLF); anIt.More(); anIt.Next())
      {
        if (!theRemoved.Contains(anIt.Value()))
        {
          aBeside.Add(anIt.Value());
        }
      }
    }
    for (int j = 1; j <= aBeside.Extent(); ++j)
    {
      for (int k = j + 1; k <= aBeside.Extent(); ++k)
      {
        const TopoDS_Shape& aF1 = aBeside(j);
        const TopoDS_Shape& aF2 = aBeside(k);
        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aV1;
        for (TopExp_Explorer anExp(aF1, TopAbs_VERTEX); anExp.More(); anExp.Next())
        {
          aV1.Add(anExp.Current());
        }
        bool isTouching = false;
        for (TopExp_Explorer anExp(aF2, TopAbs_VERTEX); anExp.More() && !isTouching;
             anExp.Next())
        {
          isTouching = aV1.Contains(anExp.Current());
        }
        if (isTouching)
        {
          continue;
        }
        const TopoDS_Shape* aOff[2] = {anOffsets.Seek(aF1), anOffsets.Seek(aF2)};
        const Bnd_Box*      aBox[2] = {aBoxes.Seek(aF1), aBoxes.Seek(aF2)};
        for (int m = 0; m < 2; ++m)
        {
          if (!aOff[m])
          {
            const TopoDS_Face& aF = TopoDS::Face(m == 0 ? aF1 : aF2);
            BRepOffset_Offset  anOF(aF, theOffset, false, GeomAbs_Arc);
            if (anOF.Status() != BRepOffset_Good)
            {
              return false;
            }
            aOff[m] = anOffsets.Bound(aF, anOF.Face());
            Bnd_Box aB;
            BRepBndLib::Add(*aOff[m], aB, false);
            aBox[m] = aBoxes.Bound(aF, aB);
          }
        }
        // Offsets whose boxes are further apart than the tolerance do not
        // meet, and are not measured. The distance of two faces is a search
        // of both, 0.3 to 1.4 s a pair of offsets of B-splines, and a face
        // removed beside sixteen has some fifty pairs: #613's model, its
        // side removed, spent 9 s here on faces 17 and more apart, twice
        // (the second way asks again).
        if (!aBox[0]->IsVoid() && !aBox[1]->IsVoid() && aBox[0]->Distance(*aBox[1]) > theTol)
        {
          continue;
        }
        BRepExtrema_DistShapeShape aDist(*aOff[0], *aOff[1]);
        if (aDist.IsDone() && aDist.Value() <= theTol)
        {
          return true;
        }
      }
    }
  }
  return false;
}

//=================================================================================================
// function : HoldsOffsetOfConsumedFace
// purpose  : A face is consumed by an offset where the offset is beyond its
//           radius of curvature on the side it moves to: a round of radius 1
//           moved 1.1 inward, a hole's wall moved outward past its axis. The
//           offset of such a point is nearer to the face than the offset, so
//           it is on no right answer; an answer that still holds it is wrong
//           however valid it is called (the rounded half ball shrunk past
//           its round: a solid of 72.98 for 73.07, of -0.85 for 8.38).
//           Asked of a face consumed at every one of its samples only: a face
//           consumed in part (a cone at its tip, a round at its radius) has
//           right answers, its consumed part cut away.
//           True where a face of theResult that is an image of such a face
//           holds the offset of one of its samples.
//=================================================================================================
static bool HoldsOffsetOfConsumedFace(
  BRepOffset_MakeOffset&                                                    theMO,
  const TopoDS_Shape&                                                       theShape,
  const TopoDS_Shape&                                                       theResult,
  const double                                                              theOffset,
  const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>& theFaceOffset,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>&      theRemoved)
{
  constexpr int    THE_NB     = 7;     // samples along u and along v
  constexpr double THE_BEYOND = 1.e-6; // 1 - offset x curvature below minus this
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResultFaces;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(anExp.Current());
    if (theRemoved.Contains(aFace))
    {
      continue;
    }
    TopLoc_Location                  aLoc;
    const occ::handle<Geom_Surface>& aSurfaceThere = BRep_Tool::Surface(aFace, aLoc);
    if (aSurfaceThere.IsNull())
    {
      continue;
    }
    const double* aOwn    = theFaceOffset.Seek(aFace);
    const double  aMoved  = aOwn != nullptr ? *aOwn : theOffset;
    const double  anAlong = aFace.Orientation() == TopAbs_REVERSED ? -aMoved : aMoved;
    if (anAlong == 0.)
    {
      continue;
    }
    // A plane has no radius, and a cylinder, a ball or a ring none smaller
    // than its own: moved less than that, it has no sample consumed and is
    // not sampled.
    const BRepAdaptor_Surface anAdaptor(aFace, false);
    double                    aLeastRadius = 0.;
    switch (anAdaptor.GetType())
    {
      case GeomAbs_Plane:
        continue;
      case GeomAbs_Cylinder:
        aLeastRadius = anAdaptor.Cylinder().Radius();
        break;
      case GeomAbs_Sphere:
        aLeastRadius = anAdaptor.Sphere().Radius();
        break;
      case GeomAbs_Torus: {
        const gp_Torus aTorus = anAdaptor.Torus();
        aLeastRadius = std::min(aTorus.MinorRadius(), aTorus.MajorRadius() - aTorus.MinorRadius());
        break;
      }
      default:
        break;
    }
    if (aLeastRadius >= std::abs(aMoved))
    {
      continue;
    }
    const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(aFace);
    double                          aU1, aU2, aV1, aV2;
    BRepTools::UVBounds(aFace, aU1, aU2, aV1, aV2);
    // The curvature first, at every sample of the face's rectangle: a face
    // with no sample consumed is left there, before anything that costs.
    bool   isConsumed[THE_NB][THE_NB];
    gp_Pnt anOffsetPnt[THE_NB][THE_NB];
    int    aNbConsumed = 0;
    for (int i = 0; i < THE_NB; ++i)
    {
      for (int j = 0; j < THE_NB; ++j)
      {
        isConsumed[i][j]     = false;
        const double      aU = aU1 + (aU2 - aU1) * (i + 0.5) / THE_NB;
        const double      aV = aV1 + (aV2 - aV1) * (j + 0.5) / THE_NB;
        GeomLProp_SLProps aProps(aSurface, aU, aV, 2, Precision::Confusion());
        if (!aProps.IsNormalDefined() || !aProps.IsCurvatureDefined())
        {
          continue;
        }
        // (the offset surface S + a N keeps its side along a principal
        // direction of curvature k while 1 - a k > 0)
        if (std::min(1. - anAlong * aProps.MaxCurvature(), 1. - anAlong * aProps.MinCurvature())
            < -THE_BEYOND)
        {
          isConsumed[i][j]  = true;
          anOffsetPnt[i][j] = aProps.Value().Translated(anAlong * gp_Vec(aProps.Normal()));
          ++aNbConsumed;
        }
      }
    }
    if (aNbConsumed == 0)
    {
      continue;
    }
    // Consumed at every sample that is on the face?
    BRepTopAdaptor_FClass2d aClass(aFace, Precision::PConfusion());
    int                     aNbOn   = 0;
    bool                    isWhole = true;
    for (int i = 0; i < THE_NB && isWhole; ++i)
    {
      for (int j = 0; j < THE_NB && isWhole; ++j)
      {
        const gp_Pnt2d aUV(aU1 + (aU2 - aU1) * (i + 0.5) / THE_NB,
                           aV1 + (aV2 - aV1) * (j + 0.5) / THE_NB);
        if (aClass.Perform(aUV) != TopAbs_IN)
        {
          isConsumed[i][j] = false;
          continue;
        }
        ++aNbOn;
        isWhole = isConsumed[i][j];
      }
    }
    if (!isWhole || aNbOn == 0)
    {
      continue;
    }
    // Its images in the answer: only a face made of this face's own offset
    // holds the offset of a sample of it, a cap or a join face does not.
    if (aResultFaces.IsEmpty())
    {
      TopExp::MapShapes(theResult, TopAbs_FACE, aResultFaces);
    }
    NCollection_List<TopoDS_Shape> anImages = theMO.Generated(aFace);
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theMO.Modified(aFace)); anIt.More();
         anIt.Next())
    {
      anImages.Append(anIt.Value());
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(anImages); anIt.More(); anIt.Next())
    {
      if (anIt.Value().ShapeType() != TopAbs_FACE || !aResultFaces.Contains(anIt.Value()))
      {
        continue;
      }
      const TopoDS_Face& anImage = TopoDS::Face(anIt.Value());
      // (the face itself, the outside of a thick solid, is no offset of it)
      TopLoc_Location anImageLoc;
      if (anImage.IsSame(aFace) || BRep_Tool::Surface(anImage, anImageLoc) == aSurfaceThere)
      {
        continue;
      }
      const double aTol = std::max(10. * BRep_Tool::Tolerance(anImage), 1.e-6);
      for (int i = 0; i < THE_NB; ++i)
      {
        for (int j = 0; j < THE_NB; ++j)
        {
          if (!isConsumed[i][j])
          {
            continue;
          }
          BRepClass_FaceClassifier aOnImage(anImage, anOffsetPnt[i][j], aTol);
          if (aOnImage.State() == TopAbs_IN || aOnImage.State() == TopAbs_ON)
          {
            return true;
          }
        }
      }
    }
  }
  return false;
}

//=================================================================================================

void BRepOffset_MakeOffset::MakeOffsetShape(const Message_ProgressRange& theRange)
{
  // The edges across turned faces that this computation notes go with it
  // however it ends: by a return before dropEdgesBeyondNewEdges(), or by an
  // exception.
  struct TurnedEdgesScope
  {
    const BRepOffset_MakeOffset* myOwner;

    ~TurnedEdgesScope()
    {
      forgetEdgesAcrossTurnedFaces(myOwner);
      forgetShrunkRoundLines(myOwner);
    }
  } aTurnedEdgesScope{this};

  // An answer that is done has a shape. Where nothing was made -- the last
  // lines below end done on a null shape as upstream's do, and a caller that
  // asks IsDone() alone then holds nothing -- it is not done, with an error.
  struct NoShapeNet
  {
    BRepOffset_MakeOffset& myMO;

    ~NoShapeNet()
    {
      if (myMO.myDone && myMO.myOffsetShape.IsNull())
      {
        myMO.myDone = false;
        if (myMO.myError == BRepOffset_NoError)
        {
          myMO.myError = BRepOffset_UnknownError;
        }
      }
    }
  } aNoShapeNet{*this};

  // An answer whose faces were sewn along the line of a shrunk round
  // (MakeShells) is given only where it is a sound solid: valid, and passing
  // through itself nowhere. Otherwise there is none, as before the sewing.
  struct SewnAnswerNet
  {
    BRepOffset_MakeOffset& myMO;
    const int              myNbSewnBefore;

    ~SewnAnswerNet()
    {
      if (theNbSewnAlongShrunkRounds == myNbSewnBefore || !myMO.myDone
          || myMO.myOffsetShape.IsNull())
      {
        return;
      }
      bool isSound = false;
      try
      {
        isSound = IsSoundSolid(myMO.myOffsetShape);
      }
      catch (...)
      {
        // (a destructor: nothing leaves it; an answer that cannot be looked
        // at is none)
      }
      if (!isSound)
      {
        myMO.myDone  = false;
        myMO.myError = BRepOffset_UnknownError;
        myMO.myOffsetShape.Nullify();
      }
    }
  } aSewnAnswerNet{*this, theNbSewnAlongShrunkRounds};

  // An answer that still holds the offset of a face the offset consumes is
  // none (HoldsOffsetOfConsumedFace). From fix level 5: below it the answer
  // stays what it was, wrong and called valid.
  struct ConsumedFaceNet
  {
    BRepOffset_MakeOffset& myMO;

    ~ConsumedFaceNet()
    {
      if (BRepOffset_FixLevel() < 5 || !myMO.myDone || myMO.myOffsetShape.IsNull())
      {
        return;
      }
      bool isHeld = false;
      try
      {
        isHeld = HoldsOffsetOfConsumedFace(myMO,
                                           myMO.myInitialShape,
                                           myMO.myOffsetShape,
                                           myMO.myOffset,
                                           myMO.myFaceOffset,
                                           myMO.myFaces);
      }
      catch (...)
      {
        // (a destructor: nothing leaves it; a face that cannot be asked is
        // not called consumed)
      }
      if (isHeld)
      {
        myMO.myDone  = false;
        myMO.myError = BRepOffset_UnknownError;
        myMO.myOffsetShape.Nullify();
      }
    }
  } aConsumedFaceNet{*this};
  const bool isNetOn = theThickSolidDepth == 0 && !myThickening;
  // An offset that came back inside out is made once more with the loops'
  // wires taken by the way their edges run (BRepAlgo_LoopByOrientation), as a
  // thick solid without a valid answer has been since the plate with two
  // holes. The loops keep every piece of an edge and choose among the regions
  // the pieces bound; where the offsets of two faces have passed each other --
  // a face that shrinks to a ridge and beyond -- that region is one like any
  // other to them, and the face that should be gone stays, turned over. By
  // orientation it is dropped on a plane and a cylinder. The second answer is
  // taken where it is a solid facing outward, valid, and may be the offset
  // (BRepOffset_MayBeTheOffset: lighter than the shape inward, heavier
  // outward, no vertex nearer to the shape's faces than the offset), and
  // refused as the first is otherwise -- with offsets of both signs on its
  // faces always.
  // The same for an answer that is done and is none, where the shape is closed
  // solids: no solid where one is due (an open shell); or a sign that faces
  // have passed each other or that a round face was left standing with no
  // room, and then a vertex nearer to the shape than the offset. What the
  // signs do not see keeps its answer: an edge that is neither straight nor a
  // circle, a spline or an ellipse past its curvature, a cone past its tip
  // that still gives a solid, a solid of one face.
  if (isNetOn && theInsideOutAttempt == 0)
  {
    struct AttemptScope
    {
      AttemptScope() { ++theInsideOutAttempt; }

      ~AttemptScope()
      {
        --theInsideOutAttempt;
        theWasTurnedInsideOut = false;
      }
    } anAttemptScope;

    const TopoDS_Shape     aShape                 = myInitialShape;
    const double           anOffset               = myOffset;
    const bool             isInter                = myInter;
    const GeomAbs_JoinType aJoin                  = myJoin;
    const bool             isLinearizationAllowed = myIsLinearizationAllowed;
    const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces = myOriginalFaces;
    const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> aFaceOffsets =
      myFaceOffset;
    // (the second attempt has a small part of the progress, and hears a
    // cancel as the first does)
    Message_ProgressScope aPS(theRange, nullptr, 10);
    theWasTurnedInsideOut = false;
    MakeOffsetShape(aPS.Next(9));
    double aLeast    = std::abs(anOffset);
    bool   isOneSign = anOffset != 0.;
    for (NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>::Iterator anIt(
           aFaceOffsets);
         anIt.More();
         anIt.Next())
    {
      isOneSign = isOneSign && anIt.Value() * anOffset > 0.;
      aLeast    = std::min(aLeast, std::abs(anIt.Value()));
    }
    // (the flag is the thread's: an offset made and got over within the first
    // attempt sets it too, and an answer that is done is not refused by it)
    const bool isTurned = theWasTurnedInsideOut && !myDone;
    // An answer that is done and is none: no solid where one is due, or two
    // faces that have passed each other, or a round face left standing with no
    // room, and a vertex nearer to the shape than the offset then
    // (BRepOffset_InsideOut.pxx). The two signs are cheap and ask for the
    // vertices, which are not. (With faces taken away the answer is an open
    // shell by its nature, and is left alone.)
    bool isNoAnswer = false;
    if (!isTurned && myDone && !myOffsetShape.IsNull() && aFaces.IsEmpty())
    {
      try
      {
        bool isSuspect = BRepOffset_IsNoSolid(aShape, myOffsetShape);
        bool hasSign   = false;
        if (!isSuspect && isOneSign)
        {
          NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aResFaces;
          for (TopExp_Explorer anExp(myOffsetShape, TopAbs_FACE); anExp.More(); anExp.Next())
          {
            aResFaces.Add(anExp.Current());
          }
          NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> anOrigin;
          for (TopExp_Explorer anExp(aShape, TopAbs_FACE); anExp.More(); anExp.Next())
          {
            const NCollection_List<TopoDS_Shape> aLIm = Generated(anExp.Current());
            for (NCollection_List<TopoDS_Shape>::Iterator anIt(aLIm); anIt.More(); anIt.Next())
            {
              if (aResFaces.Contains(anIt.Value()) && !anOrigin.IsBound(anIt.Value()))
              {
                anOrigin.Bind(anIt.Value(), anExp.Current());
              }
            }
          }
          hasSign = BRepOffset_HasFacesPassed(aShape, myOffsetShape, anOrigin)
                    || BRepOffset_HasNoRoom(anOrigin, anOffset, aFaceOffsets, myTol);
        }
        if ((isSuspect || hasSign) && BRepOffset_IsClosedSolids(aShape))
        {
          isNoAnswer =
            isSuspect
            || !BRepOffset_MayBeTheOffset(aShape, myOffsetShape, anOffset < 0., aLeast, myTol);
        }
      }
      catch (Standard_OutOfMemory const&)
      {
        throw;
      }
      catch (Standard_Failure const&)
      {
      }
    }
    if (!isTurned && !isNoAnswer)
    {
      return;
    }
    const BRepOffset_Error anError = isNoAnswer ? BRepOffset_UnknownError : myError;
    bool                   isTaken = false;
    if (!aPS.More() || !isOneSign)
    {
      // (broken off by the user after the first attempt: that, not a refusal;
      // with offsets of both signs, or none, a second answer has no judge)
      myDone  = false;
      myError = aPS.More() ? anError : BRepOffset_UserBreak;
      myOffsetShape.Nullify();
      return;
    }
    theWasTurnedInsideOut = false;
    try
    {
      BRepAlgo_LoopByOrientation aByOrientation;
      Initialize(aShape,
                 anOffset,
                 myTol,
                 myMode,
                 isInter,
                 mySelfInter,
                 aJoin,
                 myThickening,
                 myRemoveIntEdges);
      AllowLinearization(isLinearizationAllowed);
      for (int i = 1; i <= aFaces.Extent(); ++i)
      {
        AddFace(TopoDS::Face(aFaces(i)));
      }
      for (NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>::Iterator anIt(
             aFaceOffsets);
           anIt.More();
           anIt.Next())
      {
        SetOffsetOnFace(TopoDS::Face(anIt.Key()), anIt.Value());
      }
      MakeOffsetShape(aPS.Next());
      isTaken = aPS.More() && myDone && !myOffsetShape.IsNull()
                && !BRepOffset_IsNoSolid(aShape, myOffsetShape)
                && BRepCheck_Analyzer(myOffsetShape).IsValid()
                && BRepOffset_MayBeTheOffset(aShape, myOffsetShape, anOffset < 0., aLeast, myTol);
    }
    catch (Standard_OutOfMemory const&)
    {
      throw;
    }
    catch (Standard_Failure const&)
    {
    }
    if (!isTaken)
    {
      // (broken off by the user: that, not the first attempt's refusal)
      const bool isBroken = myError == BRepOffset_UserBreak || !aPS.More();
      myDone              = false;
      myError             = isBroken ? BRepOffset_UserBreak : anError;
      myOffsetShape.Nullify();
    }
    return;
  }

  // An answer a piece was taken from for lying nearer to another moved face
  // than that one is moved (MakeLoops) is sound, or is none: the rule moves
  // an answer to the right one only. (Declared before the net below, it
  // ends after it: an answer that is inside out is that net's to refuse,
  // with the second attempt that follows, and this one looks at what it
  // let pass.) An L block with its inside corner
  // rounded, grown past the round, was refused; with two pieces gone it
  // closed, of the right volume, the two tubes about the round's ends each
  // with a wire that is not closed on it -- and is refused as before. A
  // bent sheet thickened past its bend, whose end walls are built edge by
  // edge and overlap, was an invalid shell with the pieces and is refused
  // without them.
  struct NearPiecesNet
  {
    BRepOffset_MakeOffset& myMO;
    const bool             myPrevious;

    explicit NearPiecesNet(BRepOffset_MakeOffset& theMO)
        : myMO(theMO),
          myPrevious(theTookNearPieces)
    {
      theTookNearPieces = false;
    }

    ~NearPiecesNet()
    {
      const bool isTaken = theTookNearPieces;
      theTookNearPieces  = myPrevious;
      if (!isTaken || !myMO.myDone)
      {
        return;
      }
      bool isValid = false;
      try
      {
        isValid = BRepCheck_Analyzer(myMO.myOffsetShape).IsValid();
      }
      catch (...)
      {
        // (a destructor: nothing leaves it; an answer that cannot be looked
        // at is none)
      }
      if (!isValid)
      {
        myMO.myDone  = false;
        myMO.myError = BRepOffset_UnknownError;
        myMO.myOffsetShape.Nullify();
      }
    }
  } aNearPiecesNet{*this};
  // No offset of a solid is given inside out (BRepOffset_InsideOut.pxx), at every
  // fix level; within a thick solid the offset is a part of the answer, and
  // the answer is looked at there.
  struct InsideOutNet
  {
    BRepOffset_MakeOffset& myMO;
    const bool             myIsOn;

    ~InsideOutNet()
    {
      if (!myIsOn || !myMO.myDone)
      {
        return;
      }
      bool isTurned = false;
      try
      {
        isTurned = BRepOffset_IsTurnedInsideOut(myMO.myInitialShape, myMO.myOffsetShape);
      }
      catch (...)
      {
        // (a destructor: nothing leaves it, not std::bad_alloc either, which
        // an application's allocator may throw in place of the kernel's
        // Standard_OutOfMemory; the answer is then left as it is)
      }
      if (isTurned)
      {
        theWasTurnedInsideOut = true;
        myMO.myDone           = false;
        myMO.myError          = BRepOffset_UnknownError;
        myMO.myOffsetShape.Nullify();
      }
    }
  } anInsideOutNet{*this, isNetOn};
  // No thawed vertex of an earlier computation is put in this one's shells.
  BRepOffset_MakeLoops_ThawedVertices(true);
  // Every band of a periodic face is made by the loops only where
  // Intersection3D() asks for it, and in this computation only.
  struct EverySeamBandScope
  {
    EverySeamBandScope() { Set(false); }

    ~EverySeamBandScope() { Set(false); }

    static void Set(const bool theIsOn)
    {
      theIsEverySeamBand = theIsOn;
      BRepAlgo_LoopEverySeamBand::Set(theIsOn);
    }
  } anEverySeamBandScope;
  BRepAlgo_LoopIntersectingEdgeMap IntersectingEdgeMap;
  myDone = false;
  const TangencyOffset aTangencyOffset(myOffset, myFaceOffset);
  //

  // check if shape consists of only planar faces
  myIsPlanar = IsPlanar();

  SetFaces();

  // With intersection on and the Intersection join, a planar shape's offset
  // faces are split by BuildSplitsOfExtendedFaces. Where a removed face meets
  // a neighbour at a concave edge, the rim needs the neighbour's section cut
  // where it crosses the removed face's own edges, and the splits do not
  // cut it there: the rim came out invalid (the L-box's notch walls, the T's
  // bar tops and post walls, a pocket's walls -- upstream fails them too).
  // The loops cut it: such a shape is built as with intersection off, and
  // myInter is given back on the way out. So is a shape whose removed face
  // is tangent to a neighbour -- one piece of a face in two coplanar pieces:
  // the splits know nothing of the wall that closes the gap
  // (BRepOffset_Analyse::TreatTangentCaps).
  struct InterRestore
  {
    bool& myRef;
    bool  myValue;

    ~InterRestore() { myRef = myValue; }
  } anInterRestore{myInter, myInter};
  if (myInter && myJoin == GeomAbs_Intersection && myIsPlanar && !myFaces.IsEmpty()
      && HasConcaveRemovedFace(myShape, myFaces))
  {
    myInter = false;
  }
  // Intersection off where the walls beside a removed face are too thin for
  // it: built with intersection on, which finds the cavity sealed below the
  // removed face (MakeSealedThickSolid).
  else if (!myInter && WallsCrossAtRemovedFace(myShape, myFaces, myOffset, myTol))
  {
    myInter = true;
  }
  SetFacesWithOffset();

  BuildFaceComp();

  //------------------------------------------
  // Construction of myShape without caps.
  //------------------------------------------
  if (!myFaces.IsEmpty())
  {
    RemoveCorks(myShape, myOriginalFaces);
    RemoveCorks(myFaceComp, myFaces);
  }

  Message_ProgressScope aPS(theRange, "Making offset shape", 100);

  NCollection_Array1<double> aSteps(0, PIOperation_Last - 1);
  analyzeProgress(100., aSteps);

  if (!CheckInputData(aPS.Next(aSteps(PIOperation_CheckInputData)))
      || myError != BRepOffset_NoError)
  {
    // There is error in input data.
    // Check Error() method.
    return;
  }
  myError           = BRepOffset_NoError;
  TopAbs_State Side = TopAbs_IN;
  if (myOffset < 0.)
  {
    Side = TopAbs_OUT;
  }

  // ------------
  // Preanalyse.
  // ------------
  EvalMax(myShape, myTol);
  const double TolAngle = analyseTolAngle(myTol, myOffset);
  if ((myJoin == GeomAbs_Intersection) && myInter && myIsPlanar)
  {
    myAnalyse.SetOffsetValue(myOffset);
    myAnalyse.SetFaceOffsetMap(myFaceOffset);
  }
  myAnalyse.Perform(myFaceComp, TolAngle, aPS.Next(aSteps(PIOperation_Analyse)));
  // The Intersection join builds no tubes: where a removed face is tangent to
  // a kept one, the gap is closed with a square corner instead.
  if (myJoin == GeomAbs_Intersection && !myFaces.IsEmpty() && !(myInter && myIsPlanar))
  {
    myAnalyse.TreatTangentCaps(myFaces, myOffset);
  }
  TopExp_Explorer anEExp(myFaceComp, TopAbs_EDGE);
  for (; anEExp.More(); anEExp.Next())
  {
    const TopoDS_Edge&                           anE = TopoDS::Edge(anEExp.Current());
    const NCollection_List<BRepOffset_Interval>& aLI = myAnalyse.Type(anE);
    if (aLI.IsEmpty())
    {
      SHOW_TOPO_SHAPE(anE, "EType_Unknown");
      continue;
    }
    const char* name = "EType_Unknown";
    switch (aLI.First().Type())
    {
      case ChFiDS_Concave:
        name = "EType_Concave";
        break;
      case ChFiDS_Convex:
        name = "EType_Convex";
        break;
      case ChFiDS_Tangential:
        name = "EType_Tangential";
        break;
      case ChFiDS_FreeBound:
        name = "EType_FreeBound";
        break;
      case ChFiDS_Other:
        name = "EType_Other";
        break;
      case ChFiDS_Mixed:
        name = "EType_Mixed";
        break;
    }
    SHOW_TOPO_SHAPE(anE, name);
    if (aLI.Last().Type() == ChFiDS_Mixed)
    {
      myError = BRepOffset_MixedConnectivity;
      return;
    }
  }
  if (!aPS.More())
  {
    myError = BRepOffset_UserBreak;
    return;
  }
  //---------------------------------------------------
  // Construction of Offset from preanalysis.
  //---------------------------------------------------
  //----------------------------
  // MaJ of SD Face - Offset
  //----------------------------
  UpdateFaceOffset();

  if (myJoin == GeomAbs_Arc)
  {
    BuildOffsetByArc(aPS.Next(aSteps(PIOperation_BuildOffsetBy)));
  }
  else if (myJoin == GeomAbs_Intersection)
  {
    BuildOffsetByInter(aPS.Next(aSteps(PIOperation_BuildOffsetBy)));
  }
  if (myError != BRepOffset_NoError)
  {
    return;
  }
  //-----------------
  // Auto unwinding.
  //-----------------
  // if (mySelfInter)  SelfInter(Modif);
  //-----------------
  // Intersection 3d .
  //-----------------
  Message_ProgressScope aPSInter(aPS.Next(aSteps(PIOperation_Intersection)), nullptr, 100);
  aPSInter.SetName((myJoin == GeomAbs_Arc) ? "Connect offset faces by arc"
                                           : "Connect offset faces by intersection");

  BRepOffset_Inter3d Inter(myAsDes, Side, myTol);
  Intersection3D(Inter, aPSInter.Next(90));
  if (myError != BRepOffset_NoError)
  {
    return;
  }
  //-----------------
  // Intersection2D
  //-----------------
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& Modif    = Inter.TouchedFaces();
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& NewEdges = Inter.NewEdges();

  if (!Modif.IsEmpty())
  {
    Intersection2D(Modif, NewEdges, aPSInter.Next(4));
    if (myError != BRepOffset_NoError)
    {
      return;
    }
  }
  dropEdgesBeyondNewEdges(this, myAsDes, NewEdges);

  for (int ii = 1; ii <= NewEdges.Extent(); ++ii)
  {
    const TopoDS_Shape& NE = NewEdges(ii);
    if (!myInitOffsetEdge.IsImage(NE))
    {
      SHOW_TOPO_SHAPE(NE, "NewImageSkip");
      continue;
    }
    const TopoDS_Shape&                   CE = myInitOffsetEdge.ImageFrom(NE);
    const NCollection_List<TopoDS_Shape>& LE = myInitOffsetEdge.Image(CE);
    // A vertex's images are the ends of the tubes that meet at it, each its
    // own tube's (BuildOffsetByArc, where the new edges replace the old).
    if (LE.Extent() > 1 && CE.ShapeType() != TopAbs_VERTEX)
    {
      for (NCollection_List<TopoDS_Shape>::Iterator itL(LE); itL.More(); itL.Next())
      {
        const TopoDS_Shape& E = itL.Value();
        if (!E.IsSame(NE))
        {
          if (myImageOffset.HasImage(E))
          {
            NCollection_List<TopoDS_Shape>           LEOld = myImageOffset.Image(E);
            NCollection_List<TopoDS_Shape>::Iterator itL1(LEOld);
            for (; itL1.More(); itL1.Next())
            {
              myImageOffset.Remove(itL1.Value());
            }
          }
          if (!myImageOffset.HasImage(NE))
          {
            SHOW_TOPO_SHAPE(E, "NewImageFrom");
            SHOW_TOPO_SHAPE(NE, "NewImage1");
            myImageOffset.Bind(E, NE);
          }
          else
          {
            // E is edge from myFaces, NE is extended edge, image of NE is cut edges
            const NCollection_List<TopoDS_Shape>& LCE = myImageOffset.Image(NE);
            SHOW_TOPO_SHAPE(E, "NewImage", LCE);
            myImageOffset.Bind(E, LCE);
          }
        }
      }
    }
  }

  //-------------------------------------------------------
  // Unwinding 2D and reconstruction of modified faces
  //----------------------------------------------------
  MakeLoops(Modif, aPSInter.Next(4));
  if (myError != BRepOffset_NoError)
  {
    return;
  }
  //-----------------------------------------------------
  // Reconstruction of non modified faces sharing
  // reconstructed edges
  //------------------------------------------------------
  if (!Modif.IsEmpty())
  {
    MakeFaces(Modif, aPSInter.Next(2));
    if (myError != BRepOffset_NoError)
    {
      return;
    }
  }

  // Two tubes of a removed face cut by each other (Intersection3D, a thick
  // solid's last attempt): of each, what lies within the other is no face
  // of the wall, and between their two edges on the removed face that face
  // is rim like the strips beside it. The loops keep those pieces of the
  // tubes -- every edge of them is shared, the section by the four pieces
  // of the two tubes -- and make no face of the rim between the edges: the
  // solid had a groove along the middle of the rim, down to the section,
  // on an edge with four faces (#613's long blend in one face, at 1 either
  // way: two pieces of 6.196 and 6.236 outward). A piece with a point
  // nearer than the thickness to the other tube's edge is dropped, and the
  // rim closed between the edges it had on the removed face; where that
  // face of the rim cannot be made the pieces stay.
  if (!theTubePairs.IsEmpty())
  {
    // the rims' faces, and each of their edges with the way it runs there
    NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aRimOfEdge;
    NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aCapOfRim;
    for (int i = 1; i <= myFaces.Extent(); ++i)
    {
      const TopoDS_Shape aCap =
        myInitOffsetFace.HasImage(myFaces(i)) ? myInitOffsetFace.Image(myFaces(i)).First()
                                              : myFaces(i);
      if (!myImageOffset.HasImage(aCap))
      {
        continue;
      }
      NCollection_List<TopoDS_Shape> aRims;
      myImageOffset.LastImage(aCap, aRims);
      for (NCollection_List<TopoDS_Shape>::Iterator itR(aRims); itR.More(); itR.Next())
      {
        aCapOfRim.Bind(itR.Value(), aCap);
        for (TopExp_Explorer anExp(itR.Value().Oriented(TopAbs_FORWARD), TopAbs_EDGE);
             anExp.More();
             anExp.Next())
        {
          if (!aRimOfEdge.IsBound(anExp.Current()))
          {
            aRimOfEdge.Bind(anExp.Current(), itR.Value());
          }
        }
      }
    }
    occ::handle<IntTools_Context> aCtx = new IntTools_Context;
    for (NCollection_List<TopoDS_Shape>::Iterator itP(theTubePairs); itP.More(); itP.Next())
    {
      TopoDS_Shape aPair[2];
      aPair[0] = itP.Value();
      itP.Next();
      aPair[1] = itP.Value();
      NCollection_List<TopoDS_Shape> aDropped;
      for (int iT = 0; iT < 2; ++iT)
      {
        const TopoDS_Shape& anE     = aPair[iT];
        const TopoDS_Edge&  anOther = TopoDS::Edge(aPair[1 - iT]);
        if (!myInitOffsetFace.HasImage(anE))
        {
          continue;
        }
        const TopoDS_Shape aTF = myInitOffsetFace.Image(anE).First();
        double                  aF, aL;
        TopLoc_Location         aLoc;
        occ::handle<Geom_Curve> aC = BRep_Tool::Curve(anOther, aLoc, aF, aL);
        if (!myImageOffset.HasImage(aTF) || aC.IsNull())
        {
          continue;
        }
        NCollection_List<TopoDS_Shape> aPieces;
        myImageOffset.LastImage(aTF, aPieces);
        if (aPieces.Extent() < 2)
        {
          continue;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator itF(aPieces); itF.More(); itF.Next())
        {
          const TopoDS_Face& aPiece = TopoDS::Face(itF.Value());
          gp_Pnt             aP;
          gp_Pnt2d           aP2d;
          if (aPiece.IsSame(aTF) || BOPTools_AlgoTools3D::PointInFace(aPiece, aP, aP2d, aCtx) != 0)
          {
            continue;
          }
          aP.Transform(aLoc.Transformation().Inverted());
          double aD = std::min(aP.Distance(aC->Value(aF)), aP.Distance(aC->Value(aL)));
          GeomAPI_ProjectPointOnCurve aProj(aP, aC, aF, aL);
          if (aProj.NbPoints() > 0)
          {
            aD = std::min(aD, aProj.LowerDistance());
          }
          if (aD < std::abs(myOffset) * (1. - 1.e-3))
          {
            aDropped.Append(aPiece);
          }
        }
      }
      if (aDropped.IsEmpty())
      {
        continue;
      }
      // the rim between the dropped pieces' edges on the removed face
      TopoDS_Wire  aWire;
      TopoDS_Shape aRim;
      BRep_Builder aBB;
      aBB.MakeWire(aWire);
      int                            aNbE = 0;
      NCollection_List<TopoDS_Shape> aLensEdges;
      for (NCollection_List<TopoDS_Shape>::Iterator itD(aDropped); itD.More(); itD.Next())
      {
        for (TopExp_Explorer anExp(itD.Value().Oriented(TopAbs_FORWARD), TopAbs_EDGE);
             anExp.More();
             anExp.Next())
        {
          const TopoDS_Shape* aR = aRimOfEdge.Seek(anExp.Current());
          if (!aR)
          {
            continue;
          }
          // as the strip beside it has it, the other way
          for (TopExp_Explorer anExpR(aR->Oriented(TopAbs_FORWARD), TopAbs_EDGE); anExpR.More();
               anExpR.Next())
          {
            if (anExpR.Current().IsSame(anExp.Current()))
            {
              aBB.Add(aWire, anExpR.Current().Reversed());
              aLensEdges.Append(anExpR.Current().Reversed());
              ++aNbE;
              break;
            }
          }
          if (aRim.IsNull())
          {
            aRim = *aR;
          }
        }
      }
      TopoDS_Face aLens;
      bool        isMade = aNbE >= 2 && !aRim.IsNull();
      if (isMade)
      {
        aWire.Closed(BRep_Tool::IsClosed(aWire));
        aLens = TopoDS::Face(aRim.EmptyCopied().Oriented(TopAbs_FORWARD));
        aBB.Add(aLens, aWire);
        aLens.Orientation(aRim.Orientation());
        isMade = aWire.Closed() && BRepCheck_Analyzer(aLens).IsValid();
      }
      if (!isMade && aNbE >= 2 && !aRim.IsNull() && BRepOffset_FixLevel() >= 5)
      {
        // Each of the edges closed on its own: the tubes of two closed
        // edges of the removed face, and the rim between them a ring -- a
        // wire of each (the tube's top removed inward by more than its
        // fillets' radius). One wire of the two bounds nothing. From fix
        // level 5.
        bool areClosed = true;
        for (NCollection_List<TopoDS_Shape>::Iterator itE(aLensEdges); itE.More() && areClosed;
             itE.Next())
        {
          TopoDS_Vertex aV1, aV2;
          TopExp::Vertices(TopoDS::Edge(itE.Value()), aV1, aV2);
          areClosed = !aV1.IsNull() && aV1.IsSame(aV2);
        }
        if (areClosed)
        {
          aLens = TopoDS::Face(aRim.EmptyCopied().Oriented(TopAbs_FORWARD));
          for (NCollection_List<TopoDS_Shape>::Iterator itE(aLensEdges); itE.More(); itE.Next())
          {
            TopoDS_Wire aRing;
            aBB.MakeWire(aRing);
            aBB.Add(aRing, itE.Value());
            aRing.Closed(true);
            aBB.Add(aLens, aRing);
          }
          aLens.Orientation(aRim.Orientation());
          isMade = BRepCheck_Analyzer(aLens).IsValid();
        }
      }
      if (!isMade)
      {
        continue;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator itD(aDropped); itD.More(); itD.Next())
      {
        SHOW_TOPO_SHAPE(itD.Value(), "TubePieceWithinTheOther");
        myImageOffset.Remove(itD.Value());
      }
      SHOW_TOPO_SHAPE(aLens, "RimBetweenTubes");
      myImageOffset.Add(aCapOfRim(aRim), aLens);
    }
  }

  // Every band of the periodic faces made (theIsEverySeamBand): a tube cut
  // by the offset of the face beyond a fillet that has none, and that
  // offset cut by the tube. Of the tube the band from its first edge to the
  // section stands where the fillet's offset would be, and of the face
  // beyond the band past the section does; each has an edge nothing else
  // comes to. A piece of an offset face with such an edge is dropped, then
  // any this leaves with one, before the shells are made: of an edge with
  // three faces they would take any two.
  if (theIsEverySeamBand)
  {
    for (;;)
    {
      NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
                                                             aEF;
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> anOfCaps;
      for (NCollection_List<TopoDS_Shape>::Iterator itR(myImageOffset.Roots()); itR.More();
           itR.Next())
      {
        bool isCap = false;
        for (int i = 1; i <= myFaces.Extent() && !isCap; ++i)
        {
          isCap = itR.Value().IsSame(myFaces(i))
                  || (myInitOffsetFace.HasImage(myFaces(i))
                      && itR.Value().IsSame(myInitOffsetFace.Image(myFaces(i)).First()));
        }
        NCollection_List<TopoDS_Shape> aPieces;
        myImageOffset.LastImage(itR.Value(), aPieces);
        for (NCollection_List<TopoDS_Shape>::Iterator itF(aPieces); itF.More(); itF.Next())
        {
          if (isCap)
          {
            anOfCaps.Add(itF.Value());
          }
          NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
          for (TopExp_Explorer anExp(itF.Value(), TopAbs_EDGE); anExp.More(); anExp.Next())
          {
            if (!aSeen.Add(anExp.Current()))
            {
              continue;
            }
            NCollection_List<TopoDS_Shape>* pLF = aEF.ChangeSeek(anExp.Current());
            if (!pLF)
            {
              pLF = &aEF(aEF.Add(anExp.Current(), NCollection_List<TopoDS_Shape>()));
            }
            pLF->Append(itF.Value());
          }
        }
      }
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aHanging;
      for (int i = 1; i <= aEF.Extent(); ++i)
      {
        const TopoDS_Edge& anE = TopoDS::Edge(aEF.FindKey(i));
        if (aEF(i).Extent() != 1 || anOfCaps.Contains(aEF(i).First()) || BRep_Tool::Degenerated(anE)
            || BRep_Tool::IsClosed(anE, TopoDS::Face(aEF(i).First())))
        {
          continue;
        }
        aHanging.Add(aEF(i).First());
      }
      if (aHanging.IsEmpty())
      {
        break;
      }
      for (NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator itH(aHanging);
           itH.More();
           itH.Next())
      {
        SHOW_TOPO_SHAPE(itH.Value(), "BandWithAFreeEdge");
        myImageOffset.Remove(itH.Value());
      }
    }
  }

  aPSInter.Close();

  if (myThickening)
  {
    MakeMissingWalls(aPS.Next(aSteps(PIOperation_MakeMissingWalls)));
    if (myError != BRepOffset_NoError)
    {
      return;
    }
  }

  // A wall closing a removed face's tangent edge (TreatTangentCaps) stands
  // in a band one thickness deep, between the removed face and the kept
  // face's offset. Where the faces it must be cut by do not reach it -- the
  // sphere of half a ball cut through both its poles, which cannot be grown
  // round them -- its loop closes on whatever is there, the wall comes out
  // as half a disc and the result is a valid solid that is not the skin.
  // A wall built outside its band is no answer. (On the removed face's side
  // the band ends at that face, which a curved one -- a fillet -- has below
  // the wall's own edge: there only the far side is held to.)
  bool areCapsPlanar = true;
  for (int iC = 1; iC <= myFaces.Extent() && areCapsPlanar; ++iC)
  {
    areCapsPlanar =
      BRepAdaptor_Surface(TopoDS::Face(myFaces(iC)), false).GetType() == GeomAbs_Plane;
  }
  for (NCollection_List<TopoDS_Shape>::Iterator itNF(myAnalyse.NewFaces()); itNF.More();
       itNF.Next())
  {
    const TopoDS_Shape& aWall = itNF.Value();
    if (myAnalyse.NewFaceOffset(aWall) != 0. || !myInitOffsetFace.HasImage(aWall))
    {
      continue;
    }
    // The wall's edge on the removed face is the one with no face but the
    // wall; the edge across from it, sharing no vertex with it, lies on the
    // kept face's side.
    TopoDS_Edge aCapE, aFarE;
    int         aNbCap = 0;
    for (TopExp_Explorer anExpW(aWall, TopAbs_EDGE); anExpW.More(); anExpW.Next())
    {
      const TopoDS_Edge& aWE = TopoDS::Edge(anExpW.Current());
      if (myAnalyse.HasAncestor(aWE) && myAnalyse.Ancestors(aWE).Extent() == 1
          && myAnalyse.Ancestors(aWE).First().IsSame(aWall))
      {
        aCapE = aWE;
        ++aNbCap;
      }
    }
    if (aNbCap != 1)
    {
      continue;
    }
    TopoDS_Vertex aCV1, aCV2;
    TopExp::Vertices(aCapE, aCV1, aCV2);
    for (TopExp_Explorer anExpW(aWall, TopAbs_EDGE); anExpW.More() && aFarE.IsNull(); anExpW.Next())
    {
      const TopoDS_Edge& aWE = TopoDS::Edge(anExpW.Current());
      TopoDS_Vertex      aWV1, aWV2;
      TopExp::Vertices(aWE, aWV1, aWV2);
      if (!aWE.IsSame(aCapE) && !aWV1.IsSame(aCV1) && !aWV1.IsSame(aCV2) && !aWV2.IsSame(aCV1)
          && !aWV2.IsSame(aCV2))
      {
        aFarE = aWE;
      }
    }
    if (aFarE.IsNull() || aCV1.IsNull() || aCV2.IsNull() || aCV1.IsSame(aCV2))
    {
      continue;
    }
    const gp_Pnt anOrigin = BRep_Tool::Pnt(aCV1);
    const gp_Vec aAlong   = gp_Vec(anOrigin, BRep_Tool::Pnt(aCV2)).Normalized();
    gp_Vec       aDepth(anOrigin, BRep_Tool::Pnt(TopExp::FirstVertex(aFarE)));
    aDepth -= aAlong * aDepth.Dot(aAlong);
    const double aT = aDepth.Magnitude();
    if (aT < gp::Resolution())
    {
      continue;
    }
    const gp_Vec                   aDir = aDepth / aT;
    const double                   aTolBand = std::max(1.e-3 * aT, 10. * myTol);
    NCollection_List<TopoDS_Shape> aLIm;
    myImageOffset.LastImage(myInitOffsetFace.Image(itNF.Value()).First(), aLIm);
    for (NCollection_List<TopoDS_Shape>::Iterator itIm(aLIm); itIm.More(); itIm.Next())
    {
      for (TopExp_Explorer anExpE(itIm.Value(), TopAbs_EDGE); anExpE.More(); anExpE.Next())
      {
        const TopoDS_Edge& aE = TopoDS::Edge(anExpE.Current());
        if (BRep_Tool::Degenerated(aE))
        {
          continue;
        }
        BRepAdaptor_Curve aBAC(aE);
        if (Precision::IsInfinite(aBAC.FirstParameter())
            || Precision::IsInfinite(aBAC.LastParameter()))
        {
          continue;
        }
        for (int k = 0; k <= 4; ++k)
        {
          const gp_Pnt aP = aBAC.Value(
            aBAC.FirstParameter() + (aBAC.LastParameter() - aBAC.FirstParameter()) * k / 4.);
          const double aD = gp_Vec(anOrigin, aP).Dot(aDir);
          if ((areCapsPlanar && aD < -aTolBand) || aD > aT + aTolBand)
          {
            SHOW_TOPO_SHAPE(itIm.Value(), "WallOutOfBand");
            myError = BRepOffset_UnknownError;
            return;
          }
        }
      }
    }
  }

  //-------------------------
  // Construction of shells.
  //-------------------------
  MakeShells(aPS.Next(aSteps(PIOperation_MakeShells)));
  if (myError != BRepOffset_NoError)
  {
    return;
  }
  // The vertices of the shape given the loops widened, where it is frozen,
  // were widened as thawed copies: those take their place in the shells
  // (BRepOffset_MakeLoops_ThawedVertices).
  {
    const NCollection_List<TopoDS_Shape> aThawed = BRepOffset_MakeLoops_ThawedVertices(true);
    if (!aThawed.IsEmpty() && !myOffsetShape.IsNull())
    {
      BRepLib_PutThawed(myOffsetShape, aThawed);
    }
  }
  if (myOffsetShape.IsNull())
  {
    // not done
    myDone = false;
    return;
  }
  //--------------
  // Unwinding 3D.
  //--------------
  SelectShells();
  SHOW_TOPO_SHAPE(myOffsetShape, "OffsetShape1_");
  // A thick solid's offset meets the input on the faces built round the
  // removed ones, or is closed on its own (a cavity sealed below a removed
  // face). Without any of those faces, and open or bounded by a wire that
  // does not close, it is what was left of an offset that came apart (a
  // filleted dome's top removed, 3 inward, the fillets' radius: their
  // offsets shrink to nothing, every face of the offset hangs, and the two
  // kept, each bounded by one edge from a vertex back to it that did not
  // close, made a solid with the input's skin).
  if (!myFaces.IsEmpty())
  {
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aRim;
    for (int i = 1; i <= myFaces.Extent(); ++i)
    {
      if (myImageOffset.HasImage(myFaces(i)))
      {
        NCollection_List<TopoDS_Shape> aLI;
        myImageOffset.LastImage(myFaces(i), aLI);
        for (NCollection_List<TopoDS_Shape>::Iterator itI(aLI); itI.More(); itI.Next())
        {
          aRim.Add(itI.Value());
        }
      }
    }
    // Nor is a thick solid one whose offset is the removed faces' rims
    // alone: every offset of a face that stays hung and was dropped, and
    // the solid glued below is the shape itself (#346's shell, its dome
    // removed, inward: the cone's offset never met the dome, and the result
    // was the cone and the dome, invalid, -15929.7133).
    bool isRimOnly = !aRim.IsEmpty();
    for (TopExp_Explorer aExp(myOffsetShape, TopAbs_FACE); aExp.More() && isRimOnly; aExp.Next())
    {
      isRimOnly = aRim.Contains(aExp.Current());
    }
    if (isRimOnly)
    {
      SHOW_TOPO_SHAPE(myOffsetShape, "OffsetRimOnly");
      myError = BRepOffset_UnknownError;
      return;
    }
    bool hasRim = aRim.IsEmpty();
    for (TopExp_Explorer aExp(myOffsetShape, TopAbs_FACE); aExp.More() && !hasRim; aExp.Next())
    {
      hasRim = aRim.Contains(aExp.Current());
    }
    bool isBroken = false;
    for (TopExp_Explorer aExp(myOffsetShape, TopAbs_SHELL); aExp.More() && !hasRim && !isBroken;
         aExp.Next())
    {
      isBroken = !BRep_Tool::IsClosed(aExp.Current());
    }
    for (TopExp_Explorer aExp(myOffsetShape, TopAbs_FACE); aExp.More() && !hasRim && !isBroken;
         aExp.Next())
    {
      const TopoDS_Face& aF = TopoDS::Face(aExp.Current());
      for (TopoDS_Iterator aW(aF); aW.More() && !isBroken; aW.Next())
      {
        BRepCheck_Wire aChk(TopoDS::Wire(aW.Value()));
        isBroken = aChk.Closed2d(aF) != BRepCheck_NoError;
      }
    }
    if (!hasRim && isBroken)
    {
      SHOW_TOPO_SHAPE(myOffsetShape, "OffsetWithoutRim");
      myError = BRepOffset_UnknownError;
      return;
    }
  }
  //----------------------------------
  // Remove INTERNAL edges if necessary
  //----------------------------------
  if (myRemoveIntEdges)
  {
    RemoveInternalEdges();
  }
  //----------------------------------
  // Coding of regularities.
  //----------------------------------
  EncodeRegularity();
  //----------------------------------
  // Replace roots in history maps
  //----------------------------------
  ReplaceRoots();
  //----------------------
  // Creation of solids.
  //----------------------
  MakeSolid(aPS.Next(aSteps(PIOperation_MakeSolid)));
  SHOW_TOPO_SHAPE(myOffsetShape, "OffsetShape2_");
  if (myError != BRepOffset_NoError)
  {
    return;
  }
  //-----------------------------
  // MAJ Tolerance edge and Vertex
  // ----------------------------
  if (!myOffsetShape.IsNull())
  {
    if (myThickening)
    {
      UpdateTolerance(myOffsetShape, myFaces, myShape);
    }
    else
    {
      TopoDS_Shape aDummy;
      UpdateTolerance(myOffsetShape, myFaces, aDummy);
    }
    BRepLib::UpdateTolerances(myOffsetShape);
  }

  CorrectConicalFaces();

  // Result solid should be computed in MakeOffset scope.
  if (myThickening && myIsPerformSewing)
  {
    BRepBuilderAPI_Sewing aSew(myTol);
    aSew.Add(myOffsetShape);
    aSew.Perform(aPS.Next(aSteps(PIOperation_Sewing) / 2.));
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    myOffsetShape = aSew.SewedShape();

    // Rebuild solid.
    // Offset shape expected to be really closed after sewing.
    myOffsetShape.Closed(true);
    MakeSolid(aPS.Next(aSteps(PIOperation_Sewing) / 2.));
    if (myError != BRepOffset_NoError)
    {
      return;
    }
  }

  myDone = true;
}

//=======================================================================
// function : MakeSealedThickSolid
// purpose  : A thick solid inward whose cavity reaches none of the removed
//            faces: the walls near them are thinner than twice the
//            thickness (a holed cone, its top removed: the cone's offset and
//            the hole's cross below the top). The material is every point
//            within the thickness of a face that stays, so the cavity --
//            what is farther from all of them -- is closed, and the removed
//            faces stay as skin over it. The offset faces show it: in a
//            thick solid they stay open where the cavity meets the removed
//            faces, and here every one of them is in a closed shell.
//
//            Then the solid is the original skin, the removed faces in it,
//            and a void of each such shell; the gluing below would leave the
//            skin open at the removed faces.
//
//            Outward, from fix level 5: a fillet removed, the tubes round its
//            two tangent edges wider than the fillet is across (a quarter
//            fillet of radius 1 from 0.77 on), so that they cut each other
//            before they come to it (theTubePairs) and nothing of the rim
//            ends on the removed face. The offset is one closed shell round
//            the part; the solid is that shell with the part's skin, the
//            removed face in it, for a void.
//=======================================================================
static bool MakeSealedThickSolid(
  const TopoDS_Shape&                                                  theShape,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theCorks,
  const BRepAlgo_Image&                                                theImageOffset,
  const TopoDS_Shape&                                                  theOffsetShape,
  const double                                                         theOffset,
  TopoDS_Shape&                                                        theResult)
{
  // (Outward from fix level 5: the tubes round a removed fillet's two tangent
  // edges, wider than the fillet, cut each other before they come to it, and
  // the offset is closed outside the part.)
  const bool isOutward = theOffset > 0.;
  if (theOffset == 0. || (isOutward && BRepOffset_FixLevel() < 5) || theCorks.IsEmpty()
      || theOffsetShape.IsNull())
  {
    return false;
  }

  // The voids: every offset face in a closed shell.
  BRepTools_Quilt aVoidGlue;
  bool            isAny = false;
  for (TopExp_Explorer anExp(theOffsetShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    aVoidGlue.Add(anExp.Current());
    isAny = true;
  }
  if (!isAny)
  {
    return false;
  }
  NCollection_List<TopoDS_Shape> aVoids;
  for (TopExp_Explorer anExp(aVoidGlue.Shells(), TopAbs_SHELL); anExp.More(); anExp.Next())
  {
    if (!BRep_Tool::IsClosed(anExp.Current()))
    {
      return false;
    }
    aVoids.Append(anExp.Current());
  }

  // The skin: the faces that stay, as they were, and the removed ones.
  BRepTools_Quilt aSkinGlue;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (theImageOffset.HasImage(anExp.Current()))
    {
      return false;
    }
    aSkinGlue.Add(anExp.Current());
  }
  for (int i = 1; i <= theCorks.Extent(); ++i)
  {
    aSkinGlue.Add(theCorks(i));
  }
  TopoDS_Shell aSkin;
  int          aNbSkin = 0;
  for (TopExp_Explorer anExp(aSkinGlue.Shells(), TopAbs_SHELL); anExp.More(); anExp.Next())
  {
    aSkin = TopoDS::Shell(anExp.Current());
    ++aNbSkin;
  }
  if (aNbSkin != 1 || !BRep_Tool::IsClosed(aSkin))
  {
    return false;
  }

  // Oriented by volume: the skin's material inside, each void's outside.
  auto volume = [](const TopoDS_Shape& theS) {
    BRep_Builder aB;
    TopoDS_Solid aSolid;
    aB.MakeSolid(aSolid);
    aB.Add(aSolid, theS);
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aSolid, aProps);
    return aProps.Mass();
  };
  const double aSkinVol = volume(aSkin);
  if (isOutward)
  {
    // The skin is the void, and the one shell of the offset the outside.
    if (aVoids.Extent() != 1)
    {
      return false;
    }
    TopoDS_Shape aOuter    = aVoids.First();
    const double aOuterVol = volume(aOuter);
    if (std::abs(aOuterVol) <= std::abs(aSkinVol))
    {
      return false;
    }
    if (aOuterVol < 0.)
    {
      aOuter.Reverse();
    }
    if (aSkinVol > 0.)
    {
      aSkin.Reverse();
    }
    BRep_Builder aBO;
    TopoDS_Solid aResO;
    aBO.MakeSolid(aResO);
    aBO.Add(aResO, aOuter);
    aBO.Add(aResO, aSkin);
    aResO.Closed(true);
    theResult = aResO;
    return true;
  }
  if (aSkinVol < 0.)
  {
    aSkin.Reverse();
  }
  BRep_Builder aB;
  TopoDS_Solid aRes;
  aB.MakeSolid(aRes);
  aB.Add(aRes, aSkin);
  double aVoidVol = 0.;
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aVoids); anIt.More(); anIt.Next())
  {
    TopoDS_Shape aVoid = anIt.Value();
    const double aVol  = volume(aVoid);
    if (aVol > 0.)
    {
      aVoid.Reverse();
    }
    aVoidVol += std::abs(aVol);
    aB.Add(aRes, aVoid);
  }
  if (aVoidVol >= std::abs(aSkinVol))
  {
    return false;
  }
  aRes.Closed(true);
  theResult = aRes;
  return true;
}

//=======================================================================
// function : IsCoveredByTubes
// purpose  : The tubes round a removed face's edges cover it whole: every
//            edge of it is tangent to the face across, and every point of
//            it is nearer than theReach times the thickness to one of its
//            edges.
//=======================================================================
static bool IsCoveredByTubes(const TopoDS_Shape& theShape,
                             const TopoDS_Face&  theFace,
                             const double        theOffset,
                             const double        theReach)
{
  const TopoDS_Face& aCF = theFace;
  NCollection_IndexedDataMap<TopoDS_Shape,
                             NCollection_List<TopoDS_Shape>,
                             TopTools_ShapeMapHasher>
    aMEF;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, aMEF);
  BRep_Builder    aBB;
  TopoDS_Compound anEdges;
  aBB.MakeCompound(anEdges);
  const BRepAdaptor_Surface aSurf(aCF);
  for (TopExp_Explorer anExpE(aCF, TopAbs_EDGE); anExpE.More(); anExpE.Next())
  {
    const TopoDS_Edge& anE = TopoDS::Edge(anExpE.Current());
    if (BRep_Tool::Degenerated(anE))
    {
      continue;
    }
    const NCollection_List<TopoDS_Shape>* aLF = aMEF.Seek(anE);
    if (!aLF || aLF->Extent() != 2)
    {
      return false;
    }
    const TopoDS_Face& aNF =
      TopoDS::Face(aLF->First().IsSame(aCF) ? aLF->Last() : aLF->First());
    if (aNF.IsSame(aCF))
    {
      return false;
    }
    // tangent across the edge, at its middle
    double                          aF, aL;
    const occ::handle<Geom2d_Curve> aC1 = BRep_Tool::CurveOnSurface(anE, aCF, aF, aL);
    const occ::handle<Geom2d_Curve> aC2 = BRep_Tool::CurveOnSurface(anE, aNF, aF, aL);
    if (aC1.IsNull() || aC2.IsNull())
    {
      return false;
    }
    const gp_Pnt2d            aP1 = aC1->Value(0.5 * (aF + aL));
    const gp_Pnt2d            aP2 = aC2->Value(0.5 * (aF + aL));
    const BRepAdaptor_Surface aNS(aNF);
    gp_Pnt                    aP;
    gp_Vec                    aDu, aDv;
    aSurf.D1(aP1.X(), aP1.Y(), aP, aDu, aDv);
    gp_Vec aN1 = aDu.Crossed(aDv);
    aNS.D1(aP2.X(), aP2.Y(), aP, aDu, aDv);
    gp_Vec aN2 = aDu.Crossed(aDv);
    if (aN1.Magnitude() < gp::Resolution() || aN2.Magnitude() < gp::Resolution()
        || aN1.Normalized().Crossed(aN2.Normalized()).Magnitude() > 1.e-4)
    {
      return false;
    }
    aBB.Add(anEdges, anE);
  }
  occ::handle<IntTools_Context> aCtx = new IntTools_Context;
  double                        aU1, aU2, aV1, aV2;
  BRepTools::UVBounds(aCF, aU1, aU2, aV1, aV2);
  const int    aNbG = 9;
  const double aT   = std::abs(theOffset);
  int          aNbIn = 0;
  for (int i = 1; i <= aNbG; ++i)
  {
    for (int j = 1; j <= aNbG; ++j)
    {
      const gp_Pnt2d aP2d(aU1 + (aU2 - aU1) * (i - 0.5) / aNbG,
                          aV1 + (aV2 - aV1) * (j - 0.5) / aNbG);
      if (!aCtx->IsPointInFace(aCF, aP2d))
      {
        continue;
      }
      ++aNbIn;
      BRepExtrema_DistShapeShape aDSS(
        BRepBuilderAPI_MakeVertex(aSurf.Value(aP2d.X(), aP2d.Y())).Vertex(),
        anEdges);
      if (!(aDSS.IsDone() && aDSS.NbSolution() > 0) || aDSS.Value() > aT * theReach)
      {
        return false;
      }
    }
  }
  return aNbIn > 0;
}

//=======================================================================
// function : MakeCoveredThickSolid
// purpose  : Where the tubes round a removed face's edges cover it whole,
//            the walls close over it and the answer is the part's skin, the
//            removed face in it, and a hollow of its own (outward: the part
//            for a void in a skin of its own). The hollow's faces are all
//            there among the offset's, glued; but the loops also cut the
//            removed face by the tubes' lines on it, differently from one
//            end to the other as comparisons under any tolerance fall, and
//            its pieces with the scraps of the tubes between them hang on
//            the hollow by edges of three faces: unwound, they take the
//            hollow with them or stay on it (the stadium with its top edge
//            filleted 1.5, the fillet removed from 1.15: nine islands of the
//            scan refused among the made ones, and a thickness 1e-7 from a
//            refused one made).
//
//            Here the hollow alone: the glued faces without the removed
//            faces' own pieces, and without every face that then has a free
//            edge, until none has. What is left has to be closed shells with
//            no edge on more than two faces; the solid is the part's skin
//            with them for voids, or outward the one shell with the skin for
//            a void.
//=======================================================================
static bool MakeCoveredThickSolid(
  const TopoDS_Shape&                                                  theShape,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theCorks,
  const BRepAlgo_Image&                                                theImageOffset,
  const TopoDS_Shape&                                                  theGlued,
  const double                                                         theOffset,
  TopoDS_Shape&                                                        theResult)
{
  if (theOffset == 0. || theCorks.IsEmpty() || theGlued.IsNull())
  {
    return false;
  }
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aCorkPieces;
  for (int i = 1; i <= theCorks.Extent(); ++i)
  {
    aCorkPieces.Add(theCorks(i));
    if (theImageOffset.HasImage(theCorks(i)))
    {
      NCollection_List<TopoDS_Shape> aLI;
      theImageOffset.LastImage(theCorks(i), aLI);
      for (NCollection_List<TopoDS_Shape>::Iterator itI(aLI); itI.More(); itI.Next())
      {
        aCorkPieces.Add(itI.Value());
      }
    }
  }
  NCollection_List<TopoDS_Shape>                         aFaces;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
  for (TopExp_Explorer anExp(theGlued, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (!aCorkPieces.Contains(anExp.Current()) && aSeen.Add(anExp.Current()))
    {
      aFaces.Append(anExp.Current());
    }
  }
  // unwound: no face with a free edge
  NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> aCount;
  for (bool isChanged = true; isChanged && !aFaces.IsEmpty();)
  {
    isChanged = false;
    aCount.Clear();
    for (NCollection_List<TopoDS_Shape>::Iterator itF(aFaces); itF.More(); itF.Next())
    {
      for (TopExp_Explorer anExpE(itF.Value(), TopAbs_EDGE); anExpE.More(); anExpE.Next())
      {
        if (!BRep_Tool::Degenerated(TopoDS::Edge(anExpE.Current())))
        {
          int* aN = aCount.ChangeSeek(anExpE.Current());
          if (aN)
          {
            ++*aN;
          }
          else
          {
            aCount.Bind(anExpE.Current(), 1);
          }
        }
      }
    }
    for (NCollection_List<TopoDS_Shape>::Iterator itF(aFaces); itF.More();)
    {
      bool isFree = false;
      for (TopExp_Explorer anExpE(itF.Value(), TopAbs_EDGE); anExpE.More() && !isFree;
           anExpE.Next())
      {
        const int* aN = aCount.Seek(anExpE.Current());
        isFree        = aN && *aN < 2;
      }
      if (isFree)
      {
        aFaces.Remove(itF);
        isChanged = true;
      }
      else
      {
        itF.Next();
      }
    }
  }
  if (aFaces.IsEmpty())
  {
    return false;
  }
  for (NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher>::Iterator itC(aCount);
       itC.More();
       itC.Next())
  {
    if (itC.Value() != 2)
    {
      return false;
    }
  }
  BRepTools_Quilt aVoidGlue;
  for (NCollection_List<TopoDS_Shape>::Iterator itF(aFaces); itF.More(); itF.Next())
  {
    aVoidGlue.Add(itF.Value());
  }
  NCollection_List<TopoDS_Shape> aVoids;
  for (TopExp_Explorer anExp(aVoidGlue.Shells(), TopAbs_SHELL); anExp.More(); anExp.Next())
  {
    if (!BRep_Tool::IsClosed(anExp.Current()))
    {
      return false;
    }
    aVoids.Append(anExp.Current());
  }
  // The skin: the part's faces as they were, the removed ones in it.
  BRepTools_Quilt aSkinGlue;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    aSkinGlue.Add(anExp.Current());
  }
  for (int i = 1; i <= theCorks.Extent(); ++i)
  {
    aSkinGlue.Add(theCorks(i));
  }
  TopoDS_Shell aSkin;
  int          aNbSkin = 0;
  for (TopExp_Explorer anExp(aSkinGlue.Shells(), TopAbs_SHELL); anExp.More(); anExp.Next())
  {
    aSkin = TopoDS::Shell(anExp.Current());
    ++aNbSkin;
  }
  if (aNbSkin != 1 || !BRep_Tool::IsClosed(aSkin))
  {
    return false;
  }
  auto volume = [](const TopoDS_Shape& theS) {
    BRep_Builder aB;
    TopoDS_Solid aSolid;
    aB.MakeSolid(aSolid);
    aB.Add(aSolid, theS);
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aSolid, aProps);
    return aProps.Mass();
  };
  const double aSkinVol = volume(aSkin);
  BRep_Builder aB;
  TopoDS_Solid aRes;
  aB.MakeSolid(aRes);
  if (theOffset > 0.)
  {
    if (aVoids.Extent() != 1)
    {
      return false;
    }
    TopoDS_Shape aOuter    = aVoids.First();
    const double aOuterVol = volume(aOuter);
    if (std::abs(aOuterVol) <= std::abs(aSkinVol))
    {
      return false;
    }
    aB.Add(aRes, aOuterVol < 0. ? aOuter.Reversed() : aOuter);
    aB.Add(aRes, aSkinVol > 0. ? aSkin.Reversed() : aSkin);
  }
  else
  {
    aB.Add(aRes, aSkinVol < 0. ? aSkin.Reversed() : aSkin);
    double aVoidVol = 0.;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aVoids); anIt.More(); anIt.Next())
    {
      const double aVol = volume(anIt.Value());
      aVoidVol += std::abs(aVol);
      aB.Add(aRes, aVol > 0. ? anIt.Value().Reversed() : anIt.Value());
    }
    if (aVoidVol >= std::abs(aSkinVol))
    {
      return false;
    }
  }
  aRes.Closed(true);
  theResult = aRes;
  return true;
}

//=======================================================================
// function : MakeThickSolidByPieces
// purpose  : The faces that stay fall apart into pieces sharing no edge
//            once the removed faces are gone: a cylinder's side removed
//            leaves its two caps, a box's four sides its top and bottom.
//            CheckInputData refuses such a shell (NotConnectedShell),
//            upstream too. Each piece is a thick solid of its own: an open
//            shell of its faces and the removed faces beside it. The result
//            is their union, a compound of solids, fused where they overlap
//            (inward, past a gap thinner than the walls); one solid left is
//            the result as it is. The pieces' history is merged here, so
//            Generated/Modified answer as for one shape. A piece that is not
//            one valid closed shell refuses the whole.
//=======================================================================
bool BRepOffset_MakeOffset::MakeThickSolidByPieces(const Message_ProgressRange& theRange)
{
  if (myOriginalFaces.IsEmpty() || myThickening)
  {
    return false;
  }

  // The pieces: faces that stay, joined by the edges they share.
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(myInitialShape, TopAbs_FACE, aFaces);
  const int        aNbF = aFaces.Extent();
  std::vector<int> aParent(aNbF + 1, 0);
  for (int i = 1; i <= aNbF; ++i)
  {
    aParent[i] = myOriginalFaces.Contains(aFaces(i)) ? 0 : i;
  }
  auto aFind = [&aParent](int i) {
    while (aParent[i] != i)
    {
      aParent[i] = aParent[aParent[i]];
      i          = aParent[i];
    }
    return i;
  };
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEF;
  TopExp::MapShapesAndAncestors(myInitialShape, TopAbs_EDGE, TopAbs_FACE, anEF);
  for (int i = 1; i <= anEF.Extent(); ++i)
  {
    int aRoot = 0;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(anEF(i)); anIt.More(); anIt.Next())
    {
      const int k = aFaces.FindIndex(anIt.Value());
      if (k == 0 || aParent[k] == 0)
      {
        continue;
      }
      const int r = aFind(k);
      if (aRoot == 0)
      {
        aRoot = r;
      }
      else if (r != aRoot)
      {
        aParent[r] = aRoot;
      }
    }
  }
  std::vector<int> aPiece(aNbF + 1, -1);
  int              aNbPieces = 0;
  for (int i = 1; i <= aNbF; ++i)
  {
    if (aParent[i] == 0)
    {
      continue;
    }
    const int r = aFind(i);
    if (aPiece[r] < 0)
    {
      aPiece[r] = aNbPieces++;
    }
    aPiece[i] = aPiece[r];
  }
  if (aNbPieces < 2)
  {
    return false;
  }

  myDone = false;
  Message_ProgressScope aPS(theRange, "Making thick solid of each piece", aNbPieces + 1);

  // Images by root, in the order the roots came.
  typedef NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
                                 ImageMap;
  ImageMap                       aFaceIm, anEdgeIm;
  NCollection_List<TopoDS_Shape> aFaceRoots, anEdgeRoots;
  auto                           anAppend = [](ImageMap&                             theMap,
                                               NCollection_List<TopoDS_Shape>&       theRoots,
                                               const TopoDS_Shape&                   theRoot,
                                               const NCollection_List<TopoDS_Shape>& theIm) {
    NCollection_List<TopoDS_Shape>* aL = theMap.ChangeSeek(theRoot);
    if (!aL)
    {
      theRoots.Append(theRoot);
      aL = theMap.Bound(theRoot, NCollection_List<TopoDS_Shape>());
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theIm); anIt.More(); anIt.Next())
    {
      aL->Append(anIt.Value());
    }
  };

  // The removed faces beside each piece: those sharing an edge with it.
  std::vector<std::vector<bool>> aBeside(aNbPieces, std::vector<bool>(aNbF + 1, false));
  for (int i = 1; i <= anEF.Extent(); ++i)
  {
    std::vector<int> aRemoved, aStaying;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(anEF(i)); anIt.More(); anIt.Next())
    {
      const int k = aFaces.FindIndex(anIt.Value());
      if (k != 0)
      {
        (aPiece[k] < 0 ? aRemoved : aStaying).push_back(k);
      }
    }
    for (int k : aStaying)
    {
      for (int r : aRemoved)
      {
        aBeside[aPiece[k]][r] = true;
      }
    }
  }

  NCollection_List<TopoDS_Shape> aSolids;
  for (int p = 0; p < aNbPieces; ++p)
  {
    // The piece is an open shell: its faces and the removed faces beside it.
    // Not the shape with the other pieces removed as well: removed faces
    // that do not touch the piece came back as a shell of their own
    // (upstream too) -- the outside of a box round a pocket's piece.
    TopoDS_Shell aShell;
    BRep_Builder().MakeShell(aShell);
    for (int i = 1; i <= aNbF; ++i)
    {
      if (aPiece[i] == p || (aPiece[i] < 0 && aBeside[p][i]))
      {
        BRep_Builder().Add(aShell, aFaces(i));
      }
    }
    BRepOffset_MakeOffset aMO;
    aMO.Initialize(aShell,
                   myOffset,
                   myTol,
                   myMode,
                   myInter,
                   mySelfInter,
                   myJoin,
                   myThickening,
                   myRemoveIntEdges);
    aMO.AllowLinearization(myIsLinearizationAllowed);
    for (int i = 1; i <= aNbF; ++i)
    {
      const TopoDS_Face& aF = TopoDS::Face(aFaces(i));
      if (aPiece[i] < 0 && aBeside[p][i])
      {
        aMO.AddFace(aF);
      }
      else if (const double* anOff = aPiece[i] == p ? myFaceOffset.Seek(aF) : nullptr)
      {
        aMO.SetOffsetOnFace(aF, *anOff);
      }
    }
    // A piece that throws is refused like one that is not done.
    try
    {
      aMO.MakeThickSolid(aPS.Next());
    }
    catch (Standard_Failure const&)
    {
      myError = BRepOffset_UnknownError;
      return true;
    }
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return true;
    }
    if (!aMO.IsDone())
    {
      myError = aMO.Error() != BRepOffset_NoError ? aMO.Error() : BRepOffset_UnknownError;
      return true;
    }
    // A piece is one closed shell around material; a union of pieces built
    // wrong would pass for an answer where the shape used to be refused.
    {
      int aNbShells = 0;
      for (TopExp_Explorer anExp(aMO.Shape(), TopAbs_SHELL); anExp.More(); anExp.Next())
      {
        ++aNbShells;
      }
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aMO.Shape(), aProps);
      if (aNbShells != 1 || aProps.Mass() <= 0. || !BRepCheck_Analyzer(aMO.Shape()).IsValid())
      {
        myError = BRepOffset_UnknownError;
        return true;
      }
    }
    aSolids.Append(aMO.Shape());

    // A face's images under the face, or under this object's plane for it:
    // the piece's own faces and the removed ones, not the other pieces'.
    NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aPlanOrig;
    for (NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator anIt(
           aMO.myFacePlanfaceMap);
         anIt.More();
         anIt.Next())
    {
      aPlanOrig.Bind(anIt.Value(), anIt.Key());
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aMO.myInitOffsetFace.Roots()); anIt.More();
         anIt.Next())
    {
      const TopoDS_Shape& aRoot  = anIt.Value();
      const TopoDS_Shape* anOrig = aPlanOrig.Seek(aRoot);
      const TopoDS_Shape& aF     = anOrig ? *anOrig : aRoot;
      const int           k      = aFaces.FindIndex(aF);
      if (k == 0 || (aPiece[k] != p && aPiece[k] >= 0))
      {
        continue;
      }
      TopoDS_Shape aKey = aF;
      if (anOrig)
      {
        if (const TopoDS_Shape* aPlan = myFacePlanfaceMap.Seek(aF))
        {
          aKey = *aPlan;
        }
        else
        {
          myFacePlanfaceMap.Bind(aF, aRoot);
          aKey = aRoot;
        }
      }
      NCollection_List<TopoDS_Shape> aLIm;
      aMO.myInitOffsetFace.LastImage(aRoot, aLIm);
      anAppend(aFaceIm, aFaceRoots, aKey, aLIm);
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aMO.myInitOffsetEdge.Roots()); anIt.More();
         anIt.Next())
    {
      NCollection_List<TopoDS_Shape> aLIm;
      aMO.myInitOffsetEdge.LastImage(anIt.Value(), aLIm);
      anAppend(anEdgeIm, anEdgeRoots, anIt.Value(), aLIm);
    }
  }

  // The union: fused only where the pieces' boxes meet.
  bool                 isOverlap = false;
  std::vector<Bnd_Box> aBoxes;
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aSolids); anIt.More(); anIt.Next())
  {
    Bnd_Box aBox;
    BRepBndLib::Add(anIt.Value(), aBox);
    aBox.Enlarge(myTol);
    for (const Bnd_Box& anOther : aBoxes)
    {
      isOverlap = isOverlap || !aBox.IsOut(anOther);
    }
    aBoxes.push_back(aBox);
  }
  TopoDS_Shape     aUnion;
  BRepAlgoAPI_Fuse aFuse;
  if (isOverlap)
  {
    NCollection_List<TopoDS_Shape> anArgs, aTools;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aSolids); anIt.More(); anIt.Next())
    {
      (anArgs.IsEmpty() ? anArgs : aTools).Append(anIt.Value());
    }
    aFuse.SetArguments(anArgs);
    aFuse.SetTools(aTools);
    aFuse.Build(aPS.Next());
    if (!aFuse.IsDone() || aFuse.HasErrors())
    {
      myError = BRepOffset_UnknownError;
      return true;
    }
    aUnion = aFuse.Shape();
  }
  else
  {
    TopoDS_Compound aC;
    BRep_Builder().MakeCompound(aC);
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aSolids); anIt.More(); anIt.Next())
    {
      BRep_Builder().Add(aC, anIt.Value());
    }
    aUnion = aC;
  }
  TopoDS_Compound aRes;
  BRep_Builder().MakeCompound(aRes);
  TopoDS_Shape aSingle;
  int          aNbSolids = 0;
  for (TopExp_Explorer anExp(aUnion, TopAbs_SOLID); anExp.More(); anExp.Next())
  {
    BRep_Builder().Add(aRes, anExp.Current());
    aSingle = anExp.Current();
    ++aNbSolids;
  }
  myOffsetShape = aNbSolids == 1 ? aSingle : TopoDS_Shape(aRes);

  // History: each root's images, through the fuse, once each.
  auto aBind = [&](BRepAlgo_Image&                       theImage,
                   const NCollection_List<TopoDS_Shape>& theRoots,
                   const ImageMap&                       theMap) {
    theImage.Clear();
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theRoots); anIt.More(); anIt.Next())
    {
      NCollection_List<TopoDS_Shape>                         aLIm;
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aFence;
      for (NCollection_List<TopoDS_Shape>::Iterator anItIm(theMap(anIt.Value())); anItIm.More();
           anItIm.Next())
      {
        const TopoDS_Shape& anIm = anItIm.Value();
        if (isOverlap && !anIm.IsSame(anIt.Value()))
        {
          if (aFuse.IsDeleted(anIm))
          {
            continue;
          }
          const NCollection_List<TopoDS_Shape>& aLMod = aFuse.Modified(anIm);
          if (!aLMod.IsEmpty())
          {
            for (NCollection_List<TopoDS_Shape>::Iterator anItM(aLMod); anItM.More(); anItM.Next())
            {
              if (aFence.Add(anItM.Value()))
              {
                aLIm.Append(anItM.Value());
              }
            }
            continue;
          }
        }
        if (aFence.Add(anIm))
        {
          aLIm.Append(anIm);
        }
      }
      theImage.SetRoot(anIt.Value());
      theImage.Bind(anIt.Value(), aLIm);
    }
  };
  aBind(myInitOffsetFace, aFaceRoots, aFaceIm);
  aBind(myInitOffsetEdge, anEdgeRoots, anEdgeIm);

  myFaces.Clear();
  for (int i = 1; i <= aNbF; ++i)
  {
    if (aPiece[i] < 0)
    {
      const TopoDS_Shape* aPlan = myFacePlanfaceMap.Seek(aFaces(i));
      myFaces.Add(aPlan ? *aPlan : aFaces(i));
    }
  }

  // Vertices find their images through the edges they bound (Generated).
  TopoDS_Compound aStay;
  BRep_Builder().MakeCompound(aStay);
  for (int i = 1; i <= aNbF; ++i)
  {
    if (aPiece[i] >= 0)
    {
      BRep_Builder().Add(aStay, aFaces(i));
    }
  }
  double aTol = myTol;
  EvalMax(myInitialShape, aTol);
  const double aTolAngleCoeff =
    std::min(aTol / (std::abs(myOffset * 0.5) + Precision::Confusion()), 1.0);
  {
    const TangencyOffset aTangencyOffset(myOffset, myFaceOffset);
    myAnalyse.Perform(aStay, 4 * std::asin(aTolAngleCoeff));
  }

  myResMap.Clear();
  myError = BRepOffset_NoError;
  myDone  = true;
  return true;
}

//=======================================================================
// function : TurnHalfSphereOntoMiddle
// purpose  : Half a sphere from pole to pole, as a refine or a cut leaves
//            it: its outline one great circle in two arcs. The same face on
//            the same sphere with its axis through the middle of the face is
//            a dome -- a whole turn with a seam, one pole inside -- with its
//            rim in two arcs, which the loops know (BRepAlgo_Loop,
//            FindLoopsInUV). The new face has the two arcs themselves, which
//            take a pcurve on the turned sphere as a cache, a seam from the
//            first arc's first vertex up to the new pole, and that pole's
//            degenerated edge. False where the face is no such face.
//=======================================================================
static bool TurnHalfSphereOntoMiddle(const TopoDS_Face&                        theF,
                                     const occ::handle<Geom_SphericalSurface>& theSphS,
                                     const TopLoc_Location&                    theLoc,
                                     TopoDS_Face&                              theNew)
{
  const gp_Trsf& aTrsf = theLoc.Transformation();
  if (std::abs(aTrsf.ScaleFactor() - 1.) > Precision::Confusion())
  {
    return false;
  }
  const gp_Sphere aSph = theSphS->Sphere().Transformed(aTrsf);
  const gp_Pnt    aC   = aSph.Location();
  const double    aR   = aSph.Radius();

  TopoDS_Edge aRim[2];
  int         aNbRim = 0;
  for (TopExp_Explorer anExp(theF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); anExp.More();
       anExp.Next())
  {
    const TopoDS_Edge& anE = TopoDS::Edge(anExp.Current());
    if (BRep_Tool::Degenerated(anE))
    {
      continue;
    }
    if (aNbRim == 2)
    {
      return false;
    }
    aRim[aNbRim++] = TopoDS::Edge(anE.Oriented(TopAbs_FORWARD));
  }
  TopoDS_Vertex aP1, aP2;
  if (aNbRim != 2)
  {
    return false;
  }
  TopExp::Vertices(aRim[0], aP1, aP2);
  if (aP1.IsNull() || aP2.IsNull() || aP1.IsSame(aP2))
  {
    return false;
  }

  double aU1, aU2, aV1, aV2;
  BRepTools::UVBounds(theF, aU1, aU2, aV1, aV2);
  gp_Pnt aMidP;
  gp_Vec aD1U, aD1V;
  theSphS->D1((aU1 + aU2) / 2., 0., aMidP, aD1U, aD1V);
  aMidP.Transform(aTrsf);
  aD1U.Transform(aTrsf);
  aD1V.Transform(aTrsf);
  const gp_Vec aToMid(aC, aMidP), aToP1(aC, BRep_Tool::Pnt(aP1));
  if (aToMid.Magnitude() < gp::Resolution() || aToP1.Magnitude() < gp::Resolution()
      || std::abs(aToMid.Normalized().Dot(aToP1.Normalized())) > 1.e-7)
  {
    return false;
  }
  const bool   isOutward = aD1U.Crossed(aD1V).Dot(aToMid) > 0.;
  const gp_Ax3 aPos(aC, gp_Dir(aToMid), gp_Dir(aToP1));
  occ::handle<Geom_SphericalSurface> aNewS = new Geom_SphericalSurface(aPos, aR);
  const TopLoc_Location              aNoLoc;

  // A turned sphere made before, for an earlier thickness of the same shape:
  // the arcs hold their pcurves on it already, and take no more.
  {
    const occ::handle<BRep_TEdge> aTE = occ::down_cast<BRep_TEdge>(aRim[0].TShape());
    const BRep_RepresentationLock aLock(aTE.get());
    for (NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator anIt(aTE->Curves());
         anIt.More();
         anIt.Next())
    {
      if (!anIt.Value()->IsCurveOnSurface())
      {
        continue;
      }
      const occ::handle<Geom_SphericalSurface> aCand =
        occ::down_cast<Geom_SphericalSurface>(anIt.Value()->Surface());
      if (!aCand.IsNull() && aCand != theSphS
          && std::abs(aCand->Radius() - aR) <= Precision::Confusion()
          && aCand->Position().Location().IsEqual(aPos.Location(), Precision::Confusion())
          && aCand->Position().Direction().IsEqual(aPos.Direction(), Precision::Angular())
          && aCand->Position().XDirection().IsEqual(aPos.XDirection(), Precision::Angular())
          && aCand->Position().Direct() == aPos.Direct())
      {
        aNewS = aCand;
        break;
      }
    }
  }

  // The arcs lie on the turned sphere's equator: a line at latitude 0.
  BRep_Builder       aBB;
  TopAbs_Orientation anOri[2];
  for (int i = 0; i < 2; ++i)
  {
    double                        aF, aL;
    const occ::handle<Geom_Curve> aC3d = BRep_Tool::Curve(aRim[i], aF, aL);
    if (aC3d.IsNull())
    {
      return false;
    }
    const double aMid = (aF + aL) / 2.;
    double       aUM, aVM, aUD, aVD;
    ElSLib::Parameters(aNewS->Sphere(), aC3d->Value(aMid), aUM, aVM);
    ElSLib::Parameters(aNewS->Sphere(), aC3d->Value(aMid + (aL - aF) / 8.), aUD, aVD);
    const double                    aWay = aUD > aUM ? 1. : -1.;
    const occ::handle<Geom2d_Curve> aPC =
      new Geom2d_Line(gp_Pnt2d(aUM - aWay * aMid, 0.), gp_Dir2d(aWay, 0.));
    const double aTol = BRep_Tool::Tolerance(aRim[i]);
    for (int k = 0; k <= 8; ++k)
    {
      const double   aT = aF + (aL - aF) * k / 8.;
      const gp_Pnt2d aP = aPC->Value(aT);
      if (aP.X() < -1.e-9 || aP.X() > 2. * M_PI + 1.e-9
          || aNewS->Value(aP.X(), aP.Y()).Distance(aC3d->Value(aT)) > aTol)
      {
        return false;
      }
    }
    double aPF, aPL;
    if (BRep_Tool::CurveOnSurface(aRim[i], aNewS, aNoLoc, aPF, aPL).IsNull())
    {
      aBB.UpdateEdge(aRim[i], aPC, aNewS, aNoLoc, aTol);
      aBB.Range(aRim[i], aNewS, aNoLoc, aF, aL);
    }
    anOri[i] = aWay > 0. ? TopAbs_FORWARD : TopAbs_REVERSED;
  }

  TopoDS_Vertex aPole;
  aBB.MakeVertex(aPole, aC.Translated(gp_Vec(aPos.Direction()) * aR), Precision::Confusion());
  TopoDS_Edge aSeam;
  aBB.MakeEdge(aSeam, aNewS->UIso(0.), Precision::Confusion());
  aBB.Add(aSeam, aP1.Oriented(TopAbs_FORWARD));
  aBB.Add(aSeam, aPole.Oriented(TopAbs_REVERSED));
  // The seam runs from 2 pi, as a primitive's does: stretched below the rim
  // its range stays above 0, the period its crossings are found in.
  aBB.UpdateEdge(aSeam,
                 new Geom2d_Line(gp_Pnt2d(2. * M_PI, -2. * M_PI), gp_Dir2d(0., 1.)),
                 new Geom2d_Line(gp_Pnt2d(0., -2. * M_PI), gp_Dir2d(0., 1.)),
                 aNewS,
                 aNoLoc,
                 Precision::Confusion());
  aBB.Range(aSeam, 2. * M_PI, 2.5 * M_PI);
  TopoDS_Edge aDeg;
  aBB.MakeEdge(aDeg);
  aBB.UpdateEdge(aDeg,
                 new Geom2d_Line(gp_Pnt2d(0., M_PI / 2.), gp_Dir2d(1., 0.)),
                 aNewS,
                 aNoLoc,
                 Precision::Confusion());
  aBB.Degenerated(aDeg, true);
  aBB.Add(aDeg, aPole.Oriented(TopAbs_FORWARD));
  aBB.Add(aDeg, aPole.Oriented(TopAbs_REVERSED));
  aBB.Range(aDeg, 0., 2. * M_PI);

  TopoDS_Wire aW;
  aBB.MakeWire(aW);
  aBB.Add(aW, aRim[0].Oriented(anOri[0]));
  aBB.Add(aW, aRim[1].Oriented(anOri[1]));
  aBB.Add(aW, aSeam.Oriented(TopAbs_FORWARD));
  aBB.Add(aW, aDeg.Oriented(TopAbs_REVERSED));
  aBB.Add(aW, aSeam.Oriented(TopAbs_REVERSED));
  aW.Closed(true);
  aBB.MakeFace(theNew, aNewS, aNoLoc, BRep_Tool::Tolerance(theF));
  aBB.Add(theNew, aW);
  theNew.Orientation(isOutward ? theF.Orientation() : TopAbs::Reverse(theF.Orientation()));
  return BRepCheck_Analyzer(theNew, true).IsValid();
}

//=======================================================================
// function : TurnSphereOntoMeridians
// purpose  : A face of a sphere with its own pole inside and a seam through
//            it, whose other edges all lie on two half great circles between
//            the same two points across the sphere -- meridians of another
//            axis. Half a sphere as a dome, its rim in two arcs (the half
//            ball's sphere the other way round); a ball wedge made on an axis
//            through the middle of its face. The same face on the same
//            sphere with its poles at those two points runs from pole to pole
//            between the two meridians: the ball wedge's face, which
//            MakeThickSolidOfSplit knows. The edges take a pcurve on the
//            turned sphere as a cache; the poles' degenerated edges are new,
//            on the edges' own vertices. theU2 is the turn the new face spans
//            from u = 0. False where the face is no such face.
//=======================================================================
static bool TurnSphereOntoMeridians(const TopoDS_Face&                        theF,
                                    const occ::handle<Geom_SphericalSurface>& theSphS,
                                    const TopLoc_Location&                    theLoc,
                                    TopoDS_Face&                              theNew,
                                    double&                                   theU2)
{
  const gp_Trsf& aTrsf = theLoc.Transformation();
  if (std::abs(aTrsf.ScaleFactor() - 1.) > Precision::Confusion())
  {
    return false;
  }
  const gp_Sphere aSph = theSphS->Sphere().Transformed(aTrsf);
  const gp_Pnt    aC   = aSph.Location();
  const double    aR   = aSph.Radius();

  // A seam, one pole, and arcs of great circles.
  NCollection_List<TopoDS_Shape> anArcs;
  int                            aNbSeams = 0, aNbPoles = 0;
  for (TopExp_Explorer anExp(theF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); anExp.More();
       anExp.Next())
  {
    const TopoDS_Edge& anE = TopoDS::Edge(anExp.Current());
    if (BRep_Tool::Degenerated(anE))
    {
      ++aNbPoles;
    }
    else if (BRepTools::IsReallyClosed(anE, theF))
    {
      ++aNbSeams;
    }
    else
    {
      anArcs.Append(anE.Oriented(TopAbs_FORWARD));
    }
  }
  if (aNbSeams != 2 || aNbPoles != 1 || anArcs.Extent() < 2)
  {
    return false;
  }
  // The axis: through two of the arcs' vertices across the sphere from each
  // other, square to the planes of all the arcs.
  gp_Vec aZ;
  {
    NCollection_List<gp_Dir> aNormals;
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aVs;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(anArcs); anIt.More(); anIt.Next())
    {
      const BRepAdaptor_Curve aBC(TopoDS::Edge(anIt.Value()));
      if (aBC.GetType() != GeomAbs_Circle)
      {
        return false;
      }
      const gp_Circ aCirc = aBC.Circle();
      if (aCirc.Location().Distance(aC) > Precision::Confusion()
          || std::abs(aCirc.Radius() - aR) > Precision::Confusion())
      {
        return false;
      }
      aNormals.Append(aCirc.Axis().Direction());
      TopExp::MapShapes(anIt.Value(), TopAbs_VERTEX, aVs);
    }
    for (int i = 1; i <= aVs.Extent() && aZ.SquareMagnitude() == 0.; ++i)
    {
      const gp_Pnt aPi = BRep_Tool::Pnt(TopoDS::Vertex(aVs(i)));
      for (int j = i + 1; j <= aVs.Extent(); ++j)
      {
        const gp_Pnt aPj = BRep_Tool::Pnt(TopoDS::Vertex(aVs(j)));
        if (aPi.Translated(gp_Vec(aC, aPj)).Distance(aC) > Precision::Confusion())
        {
          continue;
        }
        gp_Vec aCand(aC, aPj);
        if (aCand.Magnitude() < aR / 2.)
        {
          continue;
        }
        aCand.Normalize();
        bool isSquare = true;
        for (NCollection_List<gp_Dir>::Iterator anI(aNormals); anI.More() && isSquare; anI.Next())
        {
          isSquare = std::abs(gp_Vec(anI.Value()).Dot(aCand)) <= 1.e-7;
        }
        if (isSquare)
        {
          aZ = aCand;
          break;
        }
      }
    }
    if (aZ.SquareMagnitude() == 0.)
    {
      return false;
    }
  }
  // The two sides, by the direction of each arc's middle round the axis.
  gp_Vec aX;
  double aSideAngle[2] = {0., 0.};
  int    aNbSides      = 0;
  NCollection_List<TopoDS_Shape> aSide[2];
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(anArcs); anIt.More(); anIt.Next())
  {
    const BRepAdaptor_Curve aBC(TopoDS::Edge(anIt.Value()));
    gp_Vec                  aD(aC, aBC.Value((aBC.FirstParameter() + aBC.LastParameter()) / 2.));
    aD -= aZ * aD.Dot(aZ);
    if (aD.Magnitude() < aR * 1.e-3)
    {
      return false;
    }
    if (aX.SquareMagnitude() == 0.)
    {
      aX = aD.Normalized();
    }
    const double anA = gp_Vec(aX).AngleWithRef(aD, aZ);
    int          k   = 0;
    while (k < aNbSides && std::abs(aSideAngle[k] - anA) > 1.e-7)
    {
      ++k;
    }
    if (k == aNbSides)
    {
      if (aNbSides == 2)
      {
        return false;
      }
      aSideAngle[aNbSides++] = anA;
    }
    aSide[k].Append(anIt.Value());
  }
  if (aNbSides != 2)
  {
    return false;
  }
  // From side 0 round to side 1 one way or the other: the way the face lies.
  double anExt = aSideAngle[1] - aSideAngle[0];
  if (anExt < 0.)
  {
    anExt += 2. * M_PI;
  }
  IntTools_FClass2d aClass(theF, Precision::PConfusion());
  auto              isIn = [&](const gp_Vec& theDir) {
    gp_Pnt aP = aC.Translated(theDir.Normalized() * aR);
    aP.Transform(aTrsf.Inverted());
    double aU, aV;
    ElSLib::Parameters(theSphS->Sphere(), aP, aU, aV);
    return aClass.Perform(gp_Pnt2d(aU, aV)) == TopAbs_IN;
  };
  // Off the middle and off the equator: the face's own pole may be there.
  auto aBetween = [&](const double theFrac) {
    const gp_Vec aD = aX.Rotated(gp_Ax1(gp::Origin(), gp_Dir(aZ)), anExt * theFrac);
    return aD * std::cos(0.25) + aZ * std::sin(0.25);
  };
  gp_Vec aIn = aBetween(0.37);
  if (!isIn(aIn) || !isIn(aBetween(0.61)))
  {
    aZ.Reverse();
    anExt = 2. * M_PI - anExt;
    aIn   = aBetween(0.37);
    if (!isIn(aIn) || !isIn(aBetween(0.61)))
    {
      return false;
    }
  }
  // The orientation of the face against its sphere at that point.
  bool isOutward;
  {
    gp_Pnt aP = aC.Translated(aIn.Normalized() * aR);
    aP.Transform(aTrsf.Inverted());
    double aU, aV;
    ElSLib::Parameters(theSphS->Sphere(), aP, aU, aV);
    gp_Pnt aPnt;
    gp_Vec aD1U, aD1V;
    theSphS->D1(aU, aV, aPnt, aD1U, aD1V);
    isOutward = aD1U.Crossed(aD1V).Dot(gp_Vec(theSphS->Location(), aPnt)) > 0.;
  }

  const gp_Ax3                       aPos(aC, gp_Dir(aZ), gp_Dir(aX));
  occ::handle<Geom_SphericalSurface> aNewS = new Geom_SphericalSurface(aPos, aR);
  const TopLoc_Location              aNoLoc;

  // A turned sphere made before, for an earlier thickness of the same shape.
  {
    const occ::handle<BRep_TEdge> aTE = occ::down_cast<BRep_TEdge>(anArcs.First().TShape());
    const BRep_RepresentationLock aLock(aTE.get());
    for (NCollection_List<occ::handle<BRep_CurveRepresentation>>::Iterator anIt(aTE->Curves());
         anIt.More();
         anIt.Next())
    {
      if (!anIt.Value()->IsCurveOnSurface())
      {
        continue;
      }
      const occ::handle<Geom_SphericalSurface> aCand =
        occ::down_cast<Geom_SphericalSurface>(anIt.Value()->Surface());
      if (!aCand.IsNull() && aCand != theSphS
          && std::abs(aCand->Radius() - aR) <= Precision::Confusion()
          && aCand->Position().Location().IsEqual(aPos.Location(), Precision::Confusion())
          && aCand->Position().Direction().IsEqual(aPos.Direction(), Precision::Angular())
          && aCand->Position().XDirection().IsEqual(aPos.XDirection(), Precision::Angular())
          && aCand->Position().Direct() == aPos.Direct())
      {
        aNewS = aCand;
        break;
      }
    }
  }

  // Each arc a line at u = 0 or at u = anExt, the face between. A side's
  // arcs in the order they are walked: up the far side, down the near one.
  BRep_Builder  aBB;
  TopoDS_Vertex aPole[2]; // at v = -pi/2 and at v = pi/2
  NCollection_List<TopoDS_Shape> aWalk[2];
  for (int k = 0; k < 2; ++k)
  {
    const double anU = k == 0 ? 0. : anExt;
    NCollection_List<std::pair<double, TopoDS_Shape>> aByV;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aSide[k]); anIt.More(); anIt.Next())
    {
      const TopoDS_Edge&            anE = TopoDS::Edge(anIt.Value());
      double                        aF, aL;
      TopLoc_Location               anEL;
      const occ::handle<Geom_Curve> aC3dL = BRep_Tool::Curve(anE, anEL, aF, aL);
      if (aC3dL.IsNull())
      {
        return false;
      }
      const occ::handle<Geom_Curve> aC3d =
        occ::down_cast<Geom_Curve>(aC3dL->Transformed(anEL.Transformation()));
      const double aMid = (aF + aL) / 2.;
      double       aUM, aVM, aUD, aVD;
      ElSLib::Parameters(aNewS->Sphere(), aC3d->Value(aMid), aUM, aVM);
      ElSLib::Parameters(aNewS->Sphere(), aC3d->Value(aMid + (aL - aF) / 8.), aUD, aVD);
      if (std::abs(aUM - anU) > 1.e-7 && std::abs(aUM - anU - 2. * M_PI) > 1.e-7
          && std::abs(aUM - anU + 2. * M_PI) > 1.e-7)
      {
        return false;
      }
      const double                    aWay = aVD > aVM ? 1. : -1.;
      const occ::handle<Geom2d_Curve> aPC =
        new Geom2d_Line(gp_Pnt2d(anU, aVM - aWay * aMid), gp_Dir2d(0., aWay));
      const double aTol = BRep_Tool::Tolerance(anE);
      for (int i = 0; i <= 8; ++i)
      {
        const double   aT = aF + (aL - aF) * i / 8.;
        const gp_Pnt2d aP = aPC->Value(aT);
        if (aP.Y() < -M_PI / 2. - 1.e-9 || aP.Y() > M_PI / 2. + 1.e-9
            || aNewS->Value(aP.X(), aP.Y()).Distance(aC3d->Value(aT)) > aTol)
        {
          return false;
        }
      }
      double aPF, aPL;
      if (BRep_Tool::CurveOnSurface(anE, aNewS, aNoLoc, aPF, aPL).IsNull())
      {
        aBB.UpdateEdge(anE, aPC, aNewS, aNoLoc, aTol);
        aBB.Range(anE, aNewS, aNoLoc, aF, aL);
      }
      const bool isForward = (aWay > 0.) == (k == 1);
      aByV.Append(std::make_pair(aVM, anE.Oriented(isForward ? TopAbs_FORWARD : TopAbs_REVERSED)));
      // The vertices at the poles.
      TopoDS_Vertex aV1, aV2;
      TopExp::Vertices(anE, aV1, aV2);
      for (const TopoDS_Vertex& aV : {aV1, aV2})
      {
        const gp_Pnt aP = BRep_Tool::Pnt(aV);
        for (int i = 0; i < 2; ++i)
        {
          const gp_Pnt aPoleP = aC.Translated(gp_Vec(aPos.Direction()) * (i == 0 ? -aR : aR));
          if (aP.Distance(aPoleP) <= BRep_Tool::Tolerance(aV) + Precision::Confusion())
          {
            if (aPole[i].IsNull())
            {
              aPole[i] = aV;
            }
            else if (!aPole[i].IsSame(aV))
            {
              return false;
            }
          }
        }
      }
    }
    // Sorted by v: up for side 1, down for side 0.
    while (!aByV.IsEmpty())
    {
      NCollection_List<std::pair<double, TopoDS_Shape>>::Iterator anIt(aByV), aBest;
      for (; anIt.More(); anIt.Next())
      {
        if (!aBest.More() || (k == 1 ? anIt.Value().first < aBest.Value().first
                                     : anIt.Value().first > aBest.Value().first))
        {
          aBest = anIt;
        }
      }
      aWalk[k].Append(aBest.Value().second);
      aByV.Remove(aBest);
    }
  }
  if (aPole[0].IsNull() || aPole[1].IsNull())
  {
    return false;
  }

  TopoDS_Edge aDeg[2];
  for (int i = 0; i < 2; ++i)
  {
    aBB.MakeEdge(aDeg[i]);
    aBB.UpdateEdge(aDeg[i],
                   new Geom2d_Line(gp_Pnt2d(0., i == 0 ? -M_PI / 2. : M_PI / 2.), gp_Dir2d(1., 0.)),
                   aNewS,
                   aNoLoc,
                   Precision::Confusion());
    aBB.Degenerated(aDeg[i], true);
    aBB.Add(aDeg[i], aPole[i].Oriented(TopAbs_FORWARD));
    aBB.Add(aDeg[i], aPole[i].Oriented(TopAbs_REVERSED));
    aBB.Range(aDeg[i], 0., anExt);
  }

  TopoDS_Wire aW;
  aBB.MakeWire(aW);
  aBB.Add(aW, aDeg[0].Oriented(TopAbs_FORWARD));
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aWalk[1]); anIt.More(); anIt.Next())
  {
    aBB.Add(aW, anIt.Value());
  }
  aBB.Add(aW, aDeg[1].Oriented(TopAbs_REVERSED));
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aWalk[0]); anIt.More(); anIt.Next())
  {
    aBB.Add(aW, anIt.Value());
  }
  aW.Closed(true);
  aBB.MakeFace(theNew, aNewS, aNoLoc, BRep_Tool::Tolerance(theF));
  aBB.Add(theNew, aW);
  theNew.Orientation(isOutward ? theF.Orientation() : TopAbs::Reverse(theF.Orientation()));
  theU2 = anExt;
  return BRepCheck_Analyzer(theNew, true).IsValid();
}

//=======================================================================
// function : SphereOfFace
// purpose  : The sphere a face lies on, placed as the face is. False for a
//            face of another surface.
//=======================================================================
static bool SphereOfFace(const TopoDS_Shape& theF, gp_Sphere& theSph)
{
  TopLoc_Location           aL;
  occ::handle<Geom_Surface> aSurf = BRep_Tool::Surface(TopoDS::Face(theF), aL);
  if (!aSurf.IsNull() && aSurf->IsKind(STANDARD_TYPE(Geom_RectangularTrimmedSurface)))
  {
    aSurf = occ::down_cast<Geom_RectangularTrimmedSurface>(aSurf)->BasisSurface();
  }
  const occ::handle<Geom_SphericalSurface> aSS = occ::down_cast<Geom_SphericalSurface>(aSurf);
  if (aSS.IsNull())
  {
    return false;
  }
  theSph = aSS->Sphere().Transformed(aL.Transformation());
  return true;
}

//=======================================================================
// function : IsOnSphere
// purpose  : A face of the sphere theSph: the same centre and radius.
//=======================================================================
static bool IsOnSphere(const TopoDS_Shape& theF, const gp_Sphere& theSph)
{
  gp_Sphere aS;
  return SphereOfFace(theF, aS)
         && aS.Location().Distance(theSph.Location()) <= Precision::Confusion()
         && std::abs(aS.Radius() - theSph.Radius()) <= Precision::Confusion();
}

//=======================================================================
// function : MakeGapOfBall
// purpose  : The rest of the ball of theSph once the solid is cut from it:
//            what lies between the solid's other faces and the faces of the
//            sphere it does not have. One solid, and only where the solid
//            lies in the ball -- the two volumes make the ball's. theOrigin
//            takes each face, edge and vertex of the rest that is a part of
//            one of the solid's, and each face on the sphere theOnSphere.
//            The ball's seam runs through theSeamAt, a point in the middle
//            of the faces the solid has, which the cut takes away.
//=======================================================================
static bool MakeGapOfBall(
  const TopoDS_Shape&                                                       theSolid,
  const gp_Sphere&                                                          theSph,
  const gp_Pnt&                                                             theSeamAt,
  const TopoDS_Shape&                                                       theOnSphere,
  TopoDS_Shape&                                                             theGap,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>& theOrigin)
{
  const gp_Dir aZ = theSph.Position().Direction();
  gp_Vec       aX(theSph.Location(), theSeamAt);
  aX -= gp_Vec(aZ) * aX.Dot(gp_Vec(aZ));
  const gp_Ax2 anAx2(theSph.Location(),
                     aZ,
                     aX.Magnitude() > Precision::Confusion() ? gp_Dir(aX)
                                                             : theSph.Position().XDirection());
  BRepPrimAPI_MakeSphere aMS(anAx2, theSph.Radius());
  aMS.Build();
  if (!aMS.IsDone())
  {
    return false;
  }
  const TopoDS_Shape aBall = aMS.Shape();

  BRepAlgoAPI_Cut aCut;
  NCollection_List<TopoDS_Shape> anArgs, aTools;
  anArgs.Append(aBall);
  aTools.Append(theSolid);
  aCut.SetArguments(anArgs);
  aCut.SetTools(aTools);
  aCut.SetRunParallel(false);
  aCut.SetNonDestructive(true);
  aCut.Build();
  if (!aCut.IsDone() || aCut.HasErrors())
  {
    return false;
  }
  TopoDS_Shape aGap = aCut.Shape();
  while (!aGap.IsNull() && aGap.ShapeType() == TopAbs_COMPOUND && aGap.NbChildren() == 1)
  {
    aGap = TopoDS_Iterator(aGap).Value();
  }
  if (aGap.IsNull() || aGap.ShapeType() != TopAbs_SOLID)
  {
    return false;
  }
  GProp_GProps aGapProps, aSolidProps;
  BRepGProp::VolumeProperties(aGap, aGapProps);
  BRepGProp::VolumeProperties(theSolid, aSolidProps);
  const double aBallVol = 4. / 3. * M_PI * std::pow(theSph.Radius(), 3);
  if (aGapProps.Mass() < Precision::Confusion()
      || std::abs(aGapProps.Mass() + std::abs(aSolidProps.Mass()) - aBallVol) > 1.e-6 * aBallVol
      || !BRepCheck_Analyzer(aGap).IsValid())
  {
    return false;
  }

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aGapShapes, anOld;
  TopExp::MapShapes(aGap, aGapShapes);
  TopExp::MapShapes(theSolid, TopAbs_FACE, anOld);
  TopExp::MapShapes(theSolid, TopAbs_EDGE, anOld);
  TopExp::MapShapes(theSolid, TopAbs_VERTEX, anOld);
  theOrigin.Clear();
  for (int i = 1; i <= anOld.Extent(); ++i)
  {
    const NCollection_List<TopoDS_Shape>& aParts = aCut.Modified(anOld(i));
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aParts); anIt.More(); anIt.Next())
    {
      if (aGapShapes.Contains(anIt.Value()) && !theOrigin.IsBound(anIt.Value()))
      {
        theOrigin.Bind(anIt.Value(), anOld(i));
      }
    }
    if (aParts.IsEmpty() && aGapShapes.Contains(anOld(i)) && !theOrigin.IsBound(anOld(i)))
    {
      theOrigin.Bind(anOld(i), anOld(i));
    }
  }
  for (TopExp_Explorer anExp(aGap, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (!theOrigin.IsBound(anExp.Current()) && IsOnSphere(anExp.Current(), theSph))
    {
      theOrigin.Bind(anExp.Current(), theOnSphere);
    }
  }
  theGap = aGap;
  return true;
}

//=======================================================================
// function : HasSplitEdge
// purpose  : A vertex that only cuts an edge in two: its two edges, and no
//            other, between the same two faces and neither a seam -- or both
//            pieces of one face's seam. A seam is an edge its face runs
//            along twice (BRepTools::IsReallyClosed), not one that merely has
//            two pcurves on it: half a ball cut from a ball by a plane through
//            the ball's seam keeps the seam for half its rim, both pcurves
//            still on it, and with a vertex on that half it was not joined --
//            and so not turned onto its middle either: refused three ways with
//            the Intersection join, and with the Arc join.
//=======================================================================
static bool HasSplitEdge(const TopoDS_Shape& theS)
{
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aVE, aEF;
  TopExp::MapShapesAndUniqueAncestors(theS, TopAbs_VERTEX, TopAbs_EDGE, aVE);
  TopExp::MapShapesAndUniqueAncestors(theS, TopAbs_EDGE, TopAbs_FACE, aEF);
  for (int i = 1; i <= aVE.Extent(); ++i)
  {
    const NCollection_List<TopoDS_Shape>& aLE = aVE(i);
    if (aLE.Extent() != 2)
    {
      continue;
    }
    const TopoDS_Edge& anE1 = TopoDS::Edge(aLE.First());
    const TopoDS_Edge& anE2 = TopoDS::Edge(aLE.Last());
    if (anE1.IsSame(anE2) || BRep_Tool::Degenerated(anE1) || BRep_Tool::Degenerated(anE2))
    {
      continue;
    }
    const NCollection_List<TopoDS_Shape>* aLF1 = aEF.Seek(anE1);
    const NCollection_List<TopoDS_Shape>* aLF2 = aEF.Seek(anE2);
    if (aLF1 && aLF2 && aLF1->Extent() == 1 && aLF2->Extent() == 1
        && aLF1->First().IsSame(aLF2->First())
        && BRepTools::IsReallyClosed(anE1, TopoDS::Face(aLF1->First()))
        && BRepTools::IsReallyClosed(anE2, TopoDS::Face(aLF1->First())))
    {
      // A seam in pieces.
      return true;
    }
    if (!aLF1 || !aLF2 || aLF1->Extent() != 2 || aLF2->Extent() != 2)
    {
      continue;
    }
    bool isSame = true;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(*aLF1); anIt.More() && isSame; anIt.Next())
    {
      const TopoDS_Face& aF = TopoDS::Face(anIt.Value());
      isSame = (aLF2->First().IsSame(aF) || aLF2->Last().IsSame(aF))
               && !BRepTools::IsReallyClosed(anE1, aF) && !BRepTools::IsReallyClosed(anE2, aF);
    }
    if (isSame)
    {
      return true;
    }
  }
  return false;
}

//=======================================================================
// function : PutJoinedEdgesOnIsos
// purpose  : A seam joined of pieces (ShapeUpgrade_UnifySameDomain) comes
//            back on a curve of its own, parameterised from 0 along it. A
//            primitive's seam is the iso line of its surface, its parameter
//            the surface's own, and the thick solid counts on it: the seam
//            of a cap joined of two pieces, its sphere removed outward with
//            the Arc join, gave the input back beside a skin, an invalid
//            solid of 105.98 for 31.285; a dome on a cylinder with the
//            cylinder's seam in two, an invalid 808.26 for 152.63. Such a
//            seam is put back on the iso line, where it runs the way the
//            line does (turning an edge round would turn its wires), and on
//            no face but such ones and planes, whose pcurves are dropped to
//            be worked out again.
//=======================================================================
static void PutJoinedEdgesOnIsos(const TopoDS_Shape&                   theShape,
                                 const TopoDS_Shape&                   theGiven,
                                 const occ::handle<BRepTools_History>& theHistory)
{
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEF;
  TopExp::MapShapesAndUniqueAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, anEF);
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aDone;
  BRep_Builder                                           aBB;
  // The iso line a pcurve runs along, the way its parameter runs: u = theC
  // (theIsU) or v = theC, from theP1 to theP2.
  auto anIsoOf = [](const occ::handle<Geom2d_Curve>& theC2d,
                    const double                     theA,
                    const double                     theB,
                    bool&                            theIsU,
                    double&                          theC,
                    double&                          theP1,
                    double&                          theP2) {
    if (theC2d.IsNull())
    {
      return false;
    }
    const gp_Pnt2d aA = theC2d->Value(theA), aB = theC2d->Value(theB);
    const gp_Pnt2d aM = theC2d->Value(0.5 * (theA + theB));
    if (aM.Distance(gp_Pnt2d(0.5 * (aA.XY() + aB.XY()))) > Precision::PConfusion())
    {
      return false;
    }
    if (std::abs(aA.X() - aB.X()) < Precision::PConfusion() && aB.Y() > aA.Y())
    {
      theIsU = true;
      theC   = aA.X();
      theP1  = aA.Y();
      theP2  = aB.Y();
      return true;
    }
    if (std::abs(aA.Y() - aB.Y()) < Precision::PConfusion() && aB.X() > aA.X())
    {
      theIsU = false;
      theC   = aA.Y();
      theP1  = aA.X();
      theP2  = aB.X();
      return true;
    }
    return false;
  };
  for (TopExp_Explorer anExp(theGiven, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theHistory->Modified(anExp.Current()));
         anIt.More();
         anIt.Next())
    {
      if (anIt.Value().ShapeType() != TopAbs_EDGE || !aDone.Add(anIt.Value()))
      {
        continue;
      }
      const TopoDS_Edge anE = TopoDS::Edge(anIt.Value().Oriented(TopAbs_FORWARD));
      const NCollection_List<TopoDS_Shape>* aLF = anEF.Seek(anE);
      if (BRep_Tool::Degenerated(anE) || !aLF)
      {
        continue;
      }
      // The faces it is an iso line of, all on one surface, and planes.
      occ::handle<Geom_Surface>      aSurf;
      TopLoc_Location                aSurfLoc;
      bool                           isU = false, isOk = true;
      double                         aC = 0., aP1 = 0., aP2 = 0.;
      NCollection_List<TopoDS_Shape> aPlanes, anIsoFaces;
      for (NCollection_List<TopoDS_Shape>::Iterator itF(*aLF); itF.More() && isOk; itF.Next())
      {
        const TopoDS_Face&        aF = TopoDS::Face(itF.Value());
        TopLoc_Location           aL;
        occ::handle<Geom_Surface> aS = BRep_Tool::Surface(aF, aL);
        if (aS.IsNull())
        {
          isOk = false;
          break;
        }
        if (aS->IsKind(STANDARD_TYPE(Geom_RectangularTrimmedSurface)))
        {
          aS = occ::down_cast<Geom_RectangularTrimmedSurface>(aS)->BasisSurface();
        }
        if (aS->IsKind(STANDARD_TYPE(Geom_Plane)))
        {
          aPlanes.Append(aF);
          continue;
        }
        if (!aS->IsKind(STANDARD_TYPE(Geom_ElementarySurface))
            || (!aSurf.IsNull() && (aS != aSurf || !(aL == aSurfLoc))))
        {
          isOk = false;
          break;
        }
        double                          aA, aB;
        const occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(anE, aF, aA, aB);
        bool                            isU1 = false;
        double                          aC1 = 0., aQ1 = 0., aQ2 = 0.;
        if (!anIsoOf(aC2d, aA, aB, isU1, aC1, aQ1, aQ2)
            || (!aSurf.IsNull() && (isU1 != isU || std::abs(aQ1 - aP1) > Precision::PConfusion()
                                    || std::abs(aQ2 - aP2) > Precision::PConfusion())))
        {
          isOk = false;
          break;
        }
        if (aSurf.IsNull())
        {
          aSurf    = aS;
          aSurfLoc = aL;
          isU      = isU1;
          aC       = aC1;
          aP1      = aQ1;
          aP2      = aQ2;
        }
        anIsoFaces.Append(aF);
      }
      // Seams only: a meridian between two faces -- the lunes of a half ball
      // -- is right as joined, and was broken by this.
      bool isSeam = false;
      for (NCollection_List<TopoDS_Shape>::Iterator itF(anIsoFaces); itF.More() && !isSeam;
           itF.Next())
      {
        isSeam = BRepTools::IsReallyClosed(anE, TopoDS::Face(itF.Value()));
      }
      if (!isOk || aSurf.IsNull() || !isSeam)
      {
        continue;
      }
      double aF3, aL3;
      if (BRep_Tool::Curve(anE, aF3, aL3).IsNull())
      {
        continue;
      }
      const double aTol = BRep_Tool::Tolerance(anE);
      aBB.UpdateEdge(anE, isU ? aSurf->UIso(aC) : aSurf->VIso(aC), aSurfLoc, aTol);
      // Each face's pcurves as lines on the same parameter: a seam's two.
      for (NCollection_List<TopoDS_Shape>::Iterator itF(anIsoFaces); itF.More(); itF.Next())
      {
        const TopoDS_Face& aF = TopoDS::Face(itF.Value());
        auto aLine = [&](const TopoDS_Edge& theE) -> occ::handle<Geom2d_Curve> {
          double                          aA, aB;
          const occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(theE, aF, aA, aB);
          bool                            isU1 = false;
          double                          aC1 = 0., aQ1 = 0., aQ2 = 0.;
          if (!anIsoOf(aC2d, aA, aB, isU1, aC1, aQ1, aQ2))
          {
            return occ::handle<Geom2d_Curve>();
          }
          return isU1 ? occ::handle<Geom2d_Curve>(new Geom2d_Line(gp_Pnt2d(aC1, 0.), gp_Dir2d(0., 1.)))
                      : occ::handle<Geom2d_Curve>(new Geom2d_Line(gp_Pnt2d(0., aC1), gp_Dir2d(1., 0.)));
        };
        if (BRepTools::IsReallyClosed(anE, aF))
        {
          const occ::handle<Geom2d_Curve> aC1 = aLine(anE);
          const occ::handle<Geom2d_Curve> aC2 = aLine(TopoDS::Edge(anE.Reversed()));
          if (!aC1.IsNull() && !aC2.IsNull())
          {
            aBB.UpdateEdge(anE, aC1, aC2, aF, aTol);
          }
        }
        else
        {
          const occ::handle<Geom2d_Curve> aC1 = aLine(anE);
          if (!aC1.IsNull())
          {
            aBB.UpdateEdge(anE, aC1, aF, aTol);
          }
        }
      }
      for (NCollection_List<TopoDS_Shape>::Iterator itF(aPlanes); itF.More(); itF.Next())
      {
        aBB.UpdateEdge(anE, occ::handle<Geom2d_Curve>(), TopoDS::Face(itF.Value()), aTol);
      }
      aBB.Range(anE, aP1, aP2);
      aBB.SameRange(anE, true);
      aBB.SameParameter(anE, true);
    }
  }
}

//=======================================================================
// function : TakeThickSolidOf
// purpose  : The thick solid an object made of a solid standing for this
//            one's: its shape, and its images under the faces and edges of
//            the solid given (theOrigin, from each part to what it is a part
//            of; theMore, what else it is a part of).
//=======================================================================
void BRepOffset_MakeOffset::TakeThickSolidOf(
  BRepOffset_MakeOffset&                                                          theMO,
  const NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>& theOrigin,
  const NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>&
    theMore)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(myInitialShape, TopAbs_FACE, aFaces);
  myOffsetShape = theMO.Shape();

  // History: each root of the object's images under the shape it is a part
  // of, a removed face's twin under the face.
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aTwinOf;
  for (NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator anIt(
         theMO.myFacePlanfaceMap);
       anIt.More();
       anIt.Next())
  {
    aTwinOf.Bind(anIt.Value(), anIt.Key());
  }
  auto aRebind = [&](const BRepAlgo_Image& theFrom, BRepAlgo_Image& theTo) {
    NCollection_IndexedDataMap<TopoDS_Shape,
                               NCollection_List<TopoDS_Shape>,
                               TopTools_ShapeMapHasher>
      anIm;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theFrom.Roots()); anIt.More(); anIt.Next())
    {
      TopoDS_Shape aRoot = anIt.Value();
      if (const TopoDS_Shape* aFace = aTwinOf.Seek(aRoot))
      {
        aRoot = *aFace;
      }
      NCollection_List<TopoDS_Shape> aRoots;
      if (const TopoDS_Shape* anOrig = theOrigin.Seek(aRoot))
      {
        aRoots.Append(*anOrig);
        if (const NCollection_List<TopoDS_Shape>* aMore = theMore.Seek(aRoot))
        {
          for (NCollection_List<TopoDS_Shape>::Iterator anItM(*aMore); anItM.More(); anItM.Next())
          {
            aRoots.Append(anItM.Value());
          }
        }
      }
      else
      {
        aRoots.Append(aRoot);
      }
      NCollection_List<TopoDS_Shape> aLIm;
      theFrom.LastImage(anIt.Value(), aLIm);
      for (NCollection_List<TopoDS_Shape>::Iterator anItR(aRoots); anItR.More(); anItR.Next())
      {
        NCollection_List<TopoDS_Shape>* aL = anIm.ChangeSeek(anItR.Value());
        if (!aL)
        {
          aL = &anIm(anIm.Add(anItR.Value(), NCollection_List<TopoDS_Shape>()));
        }
        for (NCollection_List<TopoDS_Shape>::Iterator anItIm(aLIm); anItIm.More();
             anItIm.Next())
        {
          aL->Append(anItIm.Value());
        }
      }
    }
    theTo.Clear();
    for (int i = 1; i <= anIm.Extent(); ++i)
    {
      if (!anIm(i).IsEmpty())
      {
        theTo.SetRoot(anIm.FindKey(i));
        theTo.Bind(anIm.FindKey(i), anIm(i));
      }
    }
  };
  aRebind(theMO.myInitOffsetFace, myInitOffsetFace);
  aRebind(theMO.myInitOffsetEdge, myInitOffsetEdge);

  // Vertices find their images through the edges they bound (Generated).
  TopoDS_Compound aStay;
  BRep_Builder().MakeCompound(aStay);
  for (int i = 1; i <= aFaces.Extent(); ++i)
  {
    if (!myOriginalFaces.Contains(aFaces(i)))
    {
      BRep_Builder().Add(aStay, aFaces(i));
    }
  }
  double aTol = myTol;
  EvalMax(myInitialShape, aTol);
  const double aTolAngleCoeff =
    std::min(aTol / (std::abs(myOffset * 0.5) + Precision::Confusion()), 1.0);
  {
    const TangencyOffset aTangencyOffset(myOffset, myFaceOffset);
    myAnalyse.Perform(aStay, 4 * std::asin(aTolAngleCoeff));
  }

  myResMap.Clear();
  myError = BRepOffset_NoError;
  myDone  = true;
}

//=======================================================================
// function : MakeThickSolidOfSplit
// purpose  : A face of a sphere that runs from pole to pole on half a turn
//            or more has a whole great circle, or more, for its outline: no
//            axis keeps both poles off it, and it cannot be put on a sphere
//            with its axis turned (BRepOffset_Tool::EnLargeFace). Grown past
//            its outline it holds its poles inside, and would need a seam no
//            edge of the shape stands for. Half a ball cut through both its
//            poles, a flat half removed with the Intersection join, or its
//            sphere removed outward, was refused.
//
//            Cut in two, each part is a face the loops know. Which way
//            depends on what is done with it:
//            - a face that stays, the Intersection join: along its equator,
//              into two domes, each reaching one pole and turned off it. The
//              equator ends on the edges of its neighbours, which are cut
//              there too.
//            - a removed face, outward: along meridians, into lunes of a
//              quarter turn at the most, each with a twin on a turned sphere
//              (BRepOffset_Tool::TurnedOffPole). The other way round fails
//              for each: the domes' walls, removed, come back as the domes,
//              and the lunes, staying, meet the flat faces at the poles with
//              a tangent edge between them.
//            With the Arc join a face that stays is not grown, and inward a
//            removed face's wall lies within its outline: they stay whole.
//
//            Exactly half a turn with one face across its whole outline --
//            the half ball with one disc for its flat -- is not cut: the
//            two domes meet the disc's offset in a rim of four arcs and the
//            loops find no end to it. It is put on a sphere turned onto its
//            middle instead (TurnHalfSphereOntoMiddle), in a solid made of
//            the other faces as they are -- whatever is done with it: the
//            face removed inward with the Intersection join, left whole,
//            gave 39.1401 for 39.1390.
//
//            The cut is a general fuse of the solid with the edges, which
//            leaves the solid given as it is. The thick solid is made of the
//            cut solid by an object of its own; its images come back here
//            under the faces and edges of the solid given, a face's from all
//            its parts.
//=======================================================================
// Set while the thick solid of a solid that was cut here is being made: its
// parts are not to be joined again.
static thread_local bool theIsMakingOfCut = false;
// Set while a solid is tried again as it came, its joined form having given
// no valid answer.
static thread_local bool theIsTakenAsGiven = false;
// Set while a solid with an edge in pieces is tried again as it came, the
// solid with the pieces joined having given no valid answer.
static thread_local bool theIsNotJoiningEdges = false;

bool BRepOffset_MakeOffset::MakeThickSolidOfSplit(const Message_ProgressRange& theRange)
{
  if (myThickening || myInitialShape.IsNull())
  {
    return false;
  }
  // The solid given, or the one solid of a compound: what a cut returns.
  TopoDS_Shape aGiven = myInitialShape;
  while (aGiven.ShapeType() == TopAbs_COMPOUND && aGiven.NbChildren() == 1)
  {
    aGiven = TopoDS_Iterator(aGiven).Value();
  }
  if (aGiven.ShapeType() != TopAbs_SOLID)
  {
    return false;
  }

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(aGiven, TopAbs_FACE, aFaces);
  NCollection_List<TopoDS_Shape> aCuts;
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aTurned;
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaces;
  TopExp::MapShapesAndAncestors(aGiven, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);

  // Faces of one sphere that meet along an edge and have one thing done with
  // them -- both removed, or both staying with the same offset -- are one
  // face first: the half ball that comes with its sphere in two lunes or two
  // domes is the half ball, and is cut, or turned, the way that suits what
  // is done with it, not the way it happened to come. The thick solid is made
  // of the solid with those faces joined.
  occ::handle<BRepTools_History> aUnified;
  TopoDS_Shape                   aUnion;
  {
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aJoined, aJoints, aKeep;
    for (int i = 1; i <= anEdgeFaces.Extent(); ++i)
    {
      const NCollection_List<TopoDS_Shape>& aLF = anEdgeFaces(i);
      if (aLF.Extent() != 2 || aLF.First().IsSame(aLF.Last()))
      {
        continue;
      }
      gp_Sphere aS1, aS2;
      if (!SphereOfFace(aLF.First(), aS1) || !SphereOfFace(aLF.Last(), aS2)
          || aS1.Location().Distance(aS2.Location()) > Precision::Confusion()
          || std::abs(aS1.Radius() - aS2.Radius()) > Precision::Confusion()
          || myOriginalFaces.Contains(aLF.First()) != myOriginalFaces.Contains(aLF.Last()))
      {
        continue;
      }
      const double* anO1 = myFaceOffset.Seek(aLF.First());
      const double* anO2 = myFaceOffset.Seek(aLF.Last());
      if ((anO1 ? *anO1 : myOffset) != (anO2 ? *anO2 : myOffset))
      {
        continue;
      }
      aJoined.Add(aLF.First());
      aJoined.Add(aLF.Last());
      aJoints.Add(anEdgeFaces.FindKey(i));
    }
    if (!aJoints.IsEmpty() && !theIsMakingOfCut && !theIsTakenAsGiven)
    {
      // Nothing else is joined: an edge stays unless it lies between two of
      // those faces, or beside one of them and a face of another surface --
      // where the pieces of an outline cut by the joint become one edge again.
      for (int i = 1; i <= anEdgeFaces.Extent(); ++i)
      {
        const TopoDS_Shape& anE = anEdgeFaces.FindKey(i);
        if (aJoints.Contains(anE) || BRep_Tool::Degenerated(TopoDS::Edge(anE)))
        {
          continue;
        }
        bool isBeside = false, areSpheres = true;
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(anEdgeFaces(i)); anIt.More(); anIt.Next())
        {
          gp_Sphere aSp;
          isBeside   = isBeside || aJoined.Contains(anIt.Value());
          areSpheres = areSpheres && SphereOfFace(anIt.Value(), aSp);
        }
        if (!isBeside || areSpheres)
        {
          aKeep.Add(anE);
        }
      }
      try
      {
        // The merge writes pcurves and ranges on the edges it is given, which
        // a frozen shape (a FreeCAD document's value) refuses: the merge
        // threw, and the lune ball, a sphere and its flat halves, its spheres
        // removed, was refused frozen where it was made unfrozen. A frozen
        // shape is merged as a copy, the copy's history before the merge's.
        TopoDS_Shape                   aToMerge = aGiven;
        occ::handle<BRepTools_History> aCopied;
        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aKeepCopied;
        if (aGiven.Immutable())
        {
          BRepBuilderAPI_Copy aCopy(aGiven, false, false);
          if (!aCopy.IsDone())
          {
            throw Standard_Failure("the frozen shape was not copied");
          }
          NCollection_List<TopoDS_Shape> anArgs;
          anArgs.Append(aGiven);
          aCopied  = new BRepTools_History(anArgs, aCopy);
          aToMerge = aCopy.Shape();
          for (NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator anIt(aKeep);
               anIt.More();
               anIt.Next())
          {
            aKeepCopied.Add(aCopy.ModifiedShape(anIt.Value()));
          }
        }
        ShapeUpgrade_UnifySameDomain aUSD(aToMerge, true, true, false);
        aUSD.KeepShapes(aCopied.IsNull() ? aKeep : aKeepCopied);
        aUSD.Build();
        TopoDS_Shape aU = aUSD.Shape();
        while (!aU.IsNull() && aU.ShapeType() == TopAbs_COMPOUND && aU.NbChildren() == 1)
        {
          aU = TopoDS_Iterator(aU).Value();
        }
        NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aUF;
        if (!aU.IsNull())
        {
          TopExp::MapShapes(aU, TopAbs_FACE, aUF);
        }
        if (!aU.IsNull() && aU.ShapeType() == TopAbs_SOLID && aUF.Extent() < aFaces.Extent()
            && !aUSD.History().IsNull() && BRepCheck_Analyzer(aU).IsValid())
        {
          aUnion   = aU;
          aUnified = aUSD.History();
          if (!aCopied.IsNull())
          {
            aCopied->Merge(aUnified);
            aUnified = aCopied;
          }
        }
      }
      catch (Standard_Failure const&)
      {
        aUnified.Nullify();
      }
    }
  }

  // The first removed face to be cut into lunes, and a point in its middle.
  TopoDS_Shape aLuneFace;
  gp_Pnt       aLuneMiddle;
  for (int i = 1; aUnified.IsNull() && i <= aFaces.Extent(); ++i)
  {
    const TopoDS_Face&        aGivenF   = TopoDS::Face(aFaces(i));
    const bool                isRemoved = myOriginalFaces.Contains(aGivenF);
    TopoDS_Face               aF        = aGivenF;
    TopLoc_Location           aLoc;
    occ::handle<Geom_Surface> aS = BRep_Tool::Surface(aF, aLoc);
    if (aS.IsNull())
    {
      continue;
    }
    if (aS->IsKind(STANDARD_TYPE(Geom_RectangularTrimmedSurface)))
    {
      aS = occ::down_cast<Geom_RectangularTrimmedSurface>(aS)->BasisSurface();
    }
    occ::handle<Geom_SphericalSurface> aSph = occ::down_cast<Geom_SphericalSurface>(aS);
    if (aSph.IsNull())
    {
      continue;
    }
    int  aNbPoles = 0, aNbEdges = 0;
    auto aCount   = [&]() {
      aNbPoles = aNbEdges = 0;
      for (TopExp_Explorer anExp(aF, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        ++aNbEdges;
        if (BRep_Tool::Degenerated(TopoDS::Edge(anExp.Current())))
        {
          ++aNbPoles;
        }
      }
    };
    aCount();
    // A face with its own pole inside and its outline on two meridians of
    // another axis -- half a sphere as a dome with its rim in two arcs, a
    // ball wedge made on an axis through its face -- is put on the sphere
    // with that axis: from pole to pole, as what follows knows it. A dome
    // with one face beside its rim the loops know (BRepAlgo_Loop,
    // FindLoopsInUV); with the flat in two halves, one removed, and the
    // Intersection join, the dome had to grow below its rim beside the wall
    // closing the edge between the halves, and the wall came out outside its
    // band -- refused. The ball wedge on such an axis was wrong every way:
    // inward with the Intersection join a valid solid of 264.29 for 41.6307.
    bool isTurned = false;
    if (aNbPoles == 1)
    {
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aBeside;
      for (TopExp_Explorer anExp(aF, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        if (const NCollection_List<TopoDS_Shape>* aLF = anEdgeFaces.Seek(anExp.Current()))
        {
          for (NCollection_List<TopoDS_Shape>::Iterator anIt(*aLF); anIt.More(); anIt.Next())
          {
            if (!anIt.Value().IsSame(aF))
            {
              aBeside.Add(anIt.Value());
            }
          }
        }
      }
      TopoDS_Face aNewF;
      double      anU2 = 0.;
      if (aBeside.Extent() > 1 && TurnSphereOntoMeridians(aF, aSph, aLoc, aNewF, anU2))
      {
        aTurned.Bind(aGivenF, aNewF);
        aF       = aNewF;
        aLoc     = TopLoc_Location();
        aSph     = occ::down_cast<Geom_SphericalSurface>(BRep_Tool::Surface(aNewF));
        isTurned = true;
        aCount();
      }
    }
    double aU1, aU2, aV1, aV2;
    BRepTools::UVBounds(aF, aU1, aU2, aV1, aV2);
    const double anExt = aU2 - aU1;
    if (aNbPoles != 2 || (aNbEdges != 4 && !isTurned) || aV1 > -M_PI / 2. + 1.e-7
        || aV2 < M_PI / 2. - 1.e-7 || anExt < 2. * M_PI / 3. + 1.e-7 || anExt > 2. * M_PI - 1.e-7)
    {
      continue;
    }
    if (std::abs(anExt - M_PI) < 1.e-7)
    {
      // One face across the whole outline?
      TopoDS_Shape aBeside;
      bool         isOne = true;
      for (TopExp_Explorer anExp(aF, TopAbs_EDGE); anExp.More() && isOne; anExp.Next())
      {
        if (BRep_Tool::Degenerated(TopoDS::Edge(anExp.Current())))
        {
          continue;
        }
        const NCollection_List<TopoDS_Shape>* aLF = anEdgeFaces.Seek(anExp.Current());
        isOne = aLF && aLF->Extent() == 2;
        if (!isOne)
        {
          break;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(*aLF); isOne && anIt.More(); anIt.Next())
        {
          if (anIt.Value().IsSame(aF))
          {
            continue;
          }
          isOne = aBeside.IsNull() || aBeside.IsSame(anIt.Value());
          aBeside = anIt.Value();
        }
      }
      TopoDS_Face aNewF;
      if (isOne && !aBeside.IsNull() && !isTurned
          && TurnHalfSphereOntoMiddle(aF, aSph, aLoc, aNewF))
      {
        aTurned.Bind(aGivenF, aNewF);
        continue;
      }
    }
    // The cuts are for the modes that grow the face past its outline.
    if (isRemoved ? myOffset <= 0. : myJoin != GeomAbs_Intersection)
    {
      continue;
    }
    if (isRemoved)
    {
      if (aLuneFace.IsNull())
      {
        aLuneFace   = aGivenF;
        aLuneMiddle = aSph->Value(0.5 * (aU1 + aU2), 0.).Transformed(aLoc.Transformation());
      }
      const int aNb = int(std::ceil(anExt / (M_PI / 2.) - 1.e-9));
      for (int k = 1; k < aNb; ++k)
      {
        BRepLib_MakeEdge aME(aSph->UIso(aU1 + anExt * k / aNb));
        if (!aME.IsDone())
        {
          return false;
        }
        aCuts.Append(aME.Edge().Moved(aLoc));
      }
    }
    else
    {
      BRepLib_MakeEdge aME(aSph->VIso(0.), aU1, aU2);
      if (!aME.IsDone())
      {
        return false;
      }
      aCuts.Append(aME.Edge().Moved(aLoc));
    }
  }
  // The thick solid an object made of a solid standing for the one given:
  // its shape, and its images under the faces and edges of the solid given
  // (theOrigin, from each part to what it is a part of).
  const NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
       aNoMoreOrigins;
  auto aTakeResult =
    [&](BRepOffset_MakeOffset&                                                          theMO,
        const NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>& theOrigin,
        const NCollection_DataMap<TopoDS_Shape,
                                  NCollection_List<TopoDS_Shape>,
                                  TopTools_ShapeMapHasher>&                             theMore) {
      TakeThickSolidOf(theMO, theOrigin, theMore);
    };

  // A sphere removed and grown outward, every face of it removed and the
  // solid within its ball: the thick solid is what lies in the ball, off the
  // solid, within the thickness of its other faces -- the thick solid of the
  // rest of the ball, those faces removed, inward. The wall is on the
  // sphere where the solid has no face: beside a wedge from pole to pole on
  // more than half a turn it is a lune with a hole in it, the image of none
  // of the lunes the face would be cut into (three lunes of a 270 degree
  // wedge: refused), and beside one on less, both poles and a tube round the
  // axis with the Arc join (150 degrees: refused). The joins answer each
  // other: outward the Arc join rounds a convex edge, inward a concave one,
  // and an edge of the solid is the other kind on the rest of the ball.
  // Where the rest gives no valid answer, the face is cut into lunes.
  if (!aLuneFace.IsNull())
  {
    gp_Sphere aSph;
    bool      isAll = SphereOfFace(aLuneFace, aSph);
    for (int i = 1; isAll && i <= aFaces.Extent(); ++i)
    {
      isAll = myOriginalFaces.Contains(aFaces(i)) == IsOnSphere(aFaces(i), aSph);
    }
    TopoDS_Shape                                                             aGap;
    NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aGapOrigin;
    try
    {
      if (isAll && MakeGapOfBall(aGiven, aSph, aLuneMiddle, aLuneFace, aGap, aGapOrigin))
      {
        BRepOffset_MakeOffset aMO;
        aMO.Initialize(aGap,
                       -myOffset,
                       myTol,
                       myMode,
                       myInter,
                       mySelfInter,
                       myJoin,
                       myThickening,
                       myRemoveIntEdges);
        aMO.AllowLinearization(myIsLinearizationAllowed);
        for (TopExp_Explorer anExp(aGap, TopAbs_FACE); anExp.More(); anExp.Next())
        {
          const TopoDS_Face& aF = TopoDS::Face(anExp.Current());
          if (IsOnSphere(aF, aSph))
          {
            aMO.AddFace(aF);
          }
          else if (const TopoDS_Shape* anOrig = aGapOrigin.Seek(aF))
          {
            if (const double* anOff = myFaceOffset.Seek(*anOrig))
            {
              aMO.SetOffsetOnFace(aF, -*anOff);
            }
          }
        }
        const bool wasMakingOfCut = theIsMakingOfCut;
        theIsMakingOfCut          = true;
        try
        {
          aMO.MakeThickSolid(theRange);
        }
        catch (Standard_Failure const&)
        {
          theIsMakingOfCut = wasMakingOfCut;
          throw;
        }
        theIsMakingOfCut = wasMakingOfCut;
        if (aMO.IsDone() && !aMO.Shape().IsNull() && BRepCheck_Analyzer(aMO.Shape()).IsValid())
        {
          aTakeResult(aMO, aGapOrigin, aNoMoreOrigins);
          return true;
        }
      }
    }
    catch (Standard_Failure const&)
    {
    }
  }

  // The solid with its turned faces in place of the ones they stand for.
  TopoDS_Shape aBase = aUnified.IsNull() ? aGiven : aUnion;
  if (!aTurned.IsEmpty())
  {
    int aNbShells = 0;
    for (TopExp_Explorer anExp(aGiven, TopAbs_SHELL); anExp.More(); anExp.Next())
    {
      ++aNbShells;
    }
    if (aNbShells != 1)
    {
      return false;
    }
    BRep_Builder aB;
    TopoDS_Shell aShell;
    aB.MakeShell(aShell);
    for (TopExp_Explorer anExp(aGiven, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      const TopoDS_Shape* aNewF = aTurned.Seek(anExp.Current());
      aB.Add(aShell, aNewF ? *aNewF : anExp.Current());
    }
    aShell.Closed(true);
    TopoDS_Solid aSolid;
    aB.MakeSolid(aSolid);
    aB.Add(aSolid, aShell);
    aBase = aSolid;
  }

  // An edge in pieces, cut by a vertex nothing else meets, is one edge: the
  // offsets of the pieces lie on one curve, stretched each over the others,
  // and the loops built faces of no area between them. A box with a vertex
  // on an edge, a face beside it removed: refused or the box itself back,
  // where upstream is right with the Arc join; a ball wedge with one on a
  // meridian, wrong every way -- a ball wedge made on an axis through its
  // face is that, once its face is turned, where its seam ended. The thick
  // solid is made of the solid with the pieces joined; the images of the
  // joined edge come back under each piece.
  occ::handle<BRepTools_History> aJoinedEdges;
  if (aUnified.IsNull() && !theIsNotJoiningEdges && HasSplitEdge(aBase))
  {
    try
    {
      ShapeUpgrade_UnifySameDomain aUSD(aBase, true, false, false);
      aUSD.Build();
      TopoDS_Shape aU = aUSD.Shape();
      while (!aU.IsNull() && aU.ShapeType() == TopAbs_COMPOUND && aU.NbChildren() == 1)
      {
        aU = TopoDS_Iterator(aU).Value();
      }
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdgesBefore, anEdgesAfter;
      TopExp::MapShapes(aBase, TopAbs_EDGE, anEdgesBefore);
      if (!aU.IsNull())
      {
        TopExp::MapShapes(aU, TopAbs_EDGE, anEdgesAfter);
      }
      if (!aU.IsNull() && aU.ShapeType() == TopAbs_SOLID
          && anEdgesAfter.Extent() < anEdgesBefore.Extent() && !aUSD.History().IsNull())
      {
        PutJoinedEdgesOnIsos(aU, aBase, aUSD.History());
      }
      if (!aU.IsNull() && aU.ShapeType() == TopAbs_SOLID
          && anEdgesAfter.Extent() < anEdgesBefore.Extent() && !aUSD.History().IsNull()
          && BRepCheck_Analyzer(aU).IsValid())
      {
        aBase        = aU;
        aJoinedEdges = aUSD.History();
      }
    }
    catch (Standard_Failure const&)
    {
      aJoinedEdges.Nullify();
    }
  }
  if (aCuts.IsEmpty() && aTurned.IsEmpty() && aUnified.IsNull() && aJoinedEdges.IsNull())
  {
    return false;
  }

  BOPAlgo_Builder aGF;
  const bool      isCut = !aCuts.IsEmpty();
  aGF.AddArgument(aBase);
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aCuts); anIt.More(); anIt.Next())
  {
    aGF.AddArgument(anIt.Value());
  }
  TopoDS_Shape aCut = aBase;
  if (isCut)
  {
    aGF.SetNonDestructive(true);
    aGF.SetRunParallel(false);
    aGF.Perform();
    if (aGF.HasErrors())
    {
      return false;
    }
    const NCollection_List<TopoDS_Shape>& aSolidIm = aGF.Modified(aBase);
    if (aSolidIm.Extent() != 1 || aSolidIm.First().ShapeType() != TopAbs_SOLID)
    {
      return false;
    }
    aCut = aSolidIm.First();
  }

  // The parts of each face and edge of the solid given; itself where it was
  // not touched.
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aCutShapes;
  TopExp::MapShapes(aCut, aCutShapes);
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> anOrigin;
  auto aParts = [&](const TopoDS_Shape& theS, NCollection_List<TopoDS_Shape>& theParts) {
    theParts.Clear();
    if (!aUnified.IsNull())
    {
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aUnified->Modified(theS)); anIt.More();
           anIt.Next())
      {
        if (aCutShapes.Contains(anIt.Value()))
        {
          theParts.Append(anIt.Value());
        }
      }
      if (theParts.IsEmpty() && aCutShapes.Contains(theS))
      {
        theParts.Append(theS);
      }
      return;
    }
    const TopoDS_Shape* aNewF = aTurned.Seek(theS);
    NCollection_List<TopoDS_Shape> aLS;
    if (!aJoinedEdges.IsNull())
    {
      aLS = aJoinedEdges->Modified(aNewF ? *aNewF : theS);
    }
    if (aLS.IsEmpty())
    {
      aLS.Append(aNewF ? *aNewF : theS);
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anItS(aLS); anItS.More(); anItS.Next())
    {
      const TopoDS_Shape& aS    = anItS.Value();
      const int           aNbIn = theParts.Extent();
      if (isCut)
      {
        for (NCollection_List<TopoDS_Shape>::Iterator anIt(aGF.Modified(aS)); anIt.More();
             anIt.Next())
        {
          if (aCutShapes.Contains(anIt.Value()))
          {
            theParts.Append(anIt.Value());
          }
        }
      }
      if (theParts.Extent() == aNbIn && aCutShapes.Contains(aS))
      {
        theParts.Append(aS);
      }
    }
  };
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anOld;
  TopExp::MapShapes(aGiven, TopAbs_EDGE, anOld);
  TopExp::MapShapes(aGiven, TopAbs_VERTEX, anOld);
  for (int i = 1; i <= aFaces.Extent(); ++i)
  {
    anOld.Add(aFaces(i));
  }
  // A joined edge stands for each of its pieces: the first is its origin,
  // the others more.
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aMoreOrigins;
  for (int i = 1; i <= anOld.Extent(); ++i)
  {
    NCollection_List<TopoDS_Shape> aL;
    aParts(anOld(i), aL);
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aL); anIt.More(); anIt.Next())
    {
      if (!anOrigin.IsBound(anIt.Value()))
      {
        anOrigin.Bind(anIt.Value(), anOld(i));
      }
      else if (!aJoinedEdges.IsNull() && !anOrigin(anIt.Value()).IsSame(anOld(i)))
      {
        NCollection_List<TopoDS_Shape>* aMore = aMoreOrigins.ChangeSeek(anIt.Value());
        if (!aMore)
        {
          aMore = aMoreOrigins.Bound(anIt.Value(), NCollection_List<TopoDS_Shape>());
        }
        aMore->Append(anOld(i));
      }
    }
  }

  BRepOffset_MakeOffset aMO;
  aMO.Initialize(aCut,
                 myOffset,
                 myTol,
                 myMode,
                 myInter,
                 mySelfInter,
                 myJoin,
                 myThickening,
                 myRemoveIntEdges);
  aMO.AllowLinearization(myIsLinearizationAllowed);
  for (int i = 1; i <= aFaces.Extent(); ++i)
  {
    const TopoDS_Face&             aF        = TopoDS::Face(aFaces(i));
    const bool                     isRemoved = myOriginalFaces.Contains(aF);
    const double*                  anOff     = myFaceOffset.Seek(aF);
    NCollection_List<TopoDS_Shape> aL;
    aParts(aF, aL);
    if (aL.IsEmpty())
    {
      return false;
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aL); anIt.More(); anIt.Next())
    {
      if (isRemoved)
      {
        aMO.AddFace(TopoDS::Face(anIt.Value()));
      }
      else if (anOff)
      {
        aMO.SetOffsetOnFace(TopoDS::Face(anIt.Value()), *anOff);
      }
    }
  }

  myDone = false;
  const bool wasMakingOfCut = theIsMakingOfCut;
  theIsMakingOfCut          = aUnified.IsNull();
  bool isFailed             = false;
  try
  {
    aMO.MakeThickSolid(theRange);
  }
  catch (Standard_Failure const&)
  {
    theIsMakingOfCut = wasMakingOfCut;
    if (aUnified.IsNull() && aJoinedEdges.IsNull())
    {
      myError = BRepOffset_UnknownError;
      return true;
    }
    isFailed = true;
  }
  theIsMakingOfCut = wasMakingOfCut;
  isFailed = isFailed || !aMO.IsDone() || !BRepCheck_Analyzer(aMO.Shape()).IsValid();
  // Joined, and no valid answer: the solid as it came may have one. A seam
  // in pieces joined is not a primitive's seam: a cylinder's side removed
  // outward with the Arc join was refused once its seam was joined, and is
  // right as given.
  if (isFailed && (!aUnified.IsNull() || !aJoinedEdges.IsNull()))
  {
    bool& aFlag = aUnified.IsNull() ? theIsNotJoiningEdges : theIsTakenAsGiven;
    aFlag       = true;
    bool isTaken = false;
    try
    {
      isTaken = MakeThickSolidOfSplit(theRange);
    }
    catch (Standard_Failure const&)
    {
      aFlag = false;
      throw;
    }
    aFlag = false;
    return isTaken;
  }
  if (!aMO.IsDone())
  {
    myError = aMO.Error() != BRepOffset_NoError ? aMO.Error() : BRepOffset_UnknownError;
    return true;
  }
  aTakeResult(aMO, anOrigin, aMoreOrigins);
  return true;
}

//=======================================================================
// function : IsRunaway
// purpose  : A thick solid that reaches far past the shape it is made of: a
//            face left unbounded, a plane 1e100 across. It is never right,
//            and it can be "valid" -- the half ball with its sphere in two
//            domes, one removed outward with the Arc join, was a valid solid
//            of a volume of -1.3e100. The skin lies within the thickness of
//            the shape, but for a sharp corner of the Intersection join, which
//            reaches t / sin(a / 2) past an edge of angle a -- 115 thicknesses
//            at a degree. The shape's box grown by a thousand times its own
//            diagonal and the thickness is room enough for any of them.
//=======================================================================
static bool IsRunaway(const TopoDS_Shape& theShape, const TopoDS_Shape& theResult, double theOffset)
{
  if (theShape.IsNull() || theResult.IsNull())
  {
    return false;
  }
  Bnd_Box aShapeBox, aResultBox;
  BRepBndLib::Add(theShape, aShapeBox);
  BRepBndLib::Add(theResult, aResultBox);
  if (aShapeBox.IsVoid() || aResultBox.IsVoid())
  {
    return false;
  }
  aShapeBox.Enlarge(1000. * (std::sqrt(aShapeBox.SquareExtent()) + std::abs(theOffset)));
  double aX1, aY1, aZ1, aX2, aY2, aZ2, aU1, aV1, aW1, aU2, aV2, aW2;
  aShapeBox.Get(aX1, aY1, aZ1, aX2, aY2, aZ2);
  aResultBox.Get(aU1, aV1, aW1, aU2, aV2, aW2);
  return aU1 < aX1 || aV1 < aY1 || aW1 < aZ1 || aU2 > aX2 || aV2 > aY2 || aW2 > aZ2;
}

//=======================================================================
// function : IsInsideOut
// purpose  : A thick solid of a volume below nothing. It is never right
//            either, and can be "valid" too: #363's cylinder with a slot
//            across it, the slot's ceiling removed, 1 or 0.5 outward with
//            the Arc join, is a closed shell of the offsets of one side of
//            the slot and half the cylinder's, -819.3205 (it was refused
//            by a fault since mended, BRepOffset_MakeLoops' AddCutImage;
//            upstream gives the input back). A solid only: a shell has
//            no volume. And one with a face removed: with none the solid
//            shrunk is the void of a hollow, and is asked for as such
//            (FreeCAD's thickness to both sides with no opening).
//=======================================================================
static bool IsInsideOut(const TopoDS_Shape& theResult)
{
  if (theResult.IsNull() || !TopExp_Explorer(theResult, TopAbs_SOLID).More())
  {
    return false;
  }
  GProp_GProps aG;
  BRepGProp::VolumeProperties(theResult, aG);
  return aG.Mass() < 0.;
}

//=======================================================================
// function : HoldsItsShape
// purpose  : A thick solid made outward that has the inside of the shape it
//            is made of for material. The skin lies outside the shape, and
//            a solid that holds what is behind the faces that stay is never
//            right; it can be "valid" too: a stadium with its top edge
//            filleted, an end fillet removed 1.15 outward, came back one
//            closed shell of 5798.4033 -- the skin and the stadium with it
//            -- between 1338.6259 at 1.1 and a refusal at 1.2. Read at
//            points a tenth of the thickness behind the faces that stay
//            (and inside the shape there): two of them in the result, and
//            it is wrong. At every fix level: nothing is released that
//            a document could have been saved with.
//=======================================================================
static bool HoldsItsShape(
  const TopoDS_Shape&                                                  theShape,
  const TopoDS_Shape&                                                  theResult,
  const double                                                         theOffset,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theRemoved)
{
  if (theOffset <= 0. || theRemoved.IsEmpty() || theShape.IsNull() || theResult.IsNull()
      || !TopExp_Explorer(theResult, TopAbs_SOLID).More())
  {
    return false;
  }
  // one solid, as it is or in a compound
  TopExp_Explorer aSolids(theShape, TopAbs_SOLID);
  if (!aSolids.More())
  {
    return false;
  }
  const TopoDS_Shape aSolid = aSolids.Current();
  aSolids.Next();
  if (aSolids.More())
  {
    return false;
  }
  try
  {
    occ::handle<IntTools_Context> aCtx = new IntTools_Context;
    BRepClass3d_SolidClassifier   aInShape(aSolid);
    BRepClass3d_SolidClassifier   aInResult(theResult);
    const double                  aDepth = 0.1 * theOffset;
    int                           aNbRead = 0, aNbHeld = 0;
    for (TopExp_Explorer anExp(aSolid, TopAbs_FACE); anExp.More() && aNbRead < 6; anExp.Next())
    {
      const TopoDS_Face& aF = TopoDS::Face(anExp.Current());
      if (theRemoved.Contains(aF))
      {
        continue;
      }
      const BRepAdaptor_Surface aSurf(aF);
      double                    aU1, aU2, aV1, aV2;
      BRepTools::UVBounds(aF, aU1, aU2, aV1, aV2);
      bool isRead = false;
      for (int i = 1; i <= 3 && !isRead; ++i)
      {
        for (int j = 1; j <= 3 && !isRead; ++j)
        {
          const gp_Pnt2d aP2d(aU1 + (aU2 - aU1) * (i - 0.5) / 3.,
                              aV1 + (aV2 - aV1) * (j - 0.5) / 3.);
          if (!aCtx->IsPointInFace(aF, aP2d))
          {
            continue;
          }
          gp_Pnt aP;
          gp_Vec aDU, aDV;
          aSurf.D1(aP2d.X(), aP2d.Y(), aP, aDU, aDV);
          gp_Vec aN = aDU.Crossed(aDV);
          if (aN.Magnitude() < gp::Resolution())
          {
            continue;
          }
          aN.Normalize();
          if (aF.Orientation() == TopAbs_REVERSED)
          {
            aN.Reverse();
          }
          const gp_Pnt aBehind = aP.Translated(-aDepth * aN);
          aInShape.Perform(aBehind, Precision::Confusion());
          if (aInShape.State() != TopAbs_IN)
          {
            continue;
          }
          isRead = true;
          ++aNbRead;
          aInResult.Perform(aBehind, Precision::Confusion());
          if (aInResult.State() == TopAbs_IN)
          {
            ++aNbHeld;
          }
        }
      }
    }
    return aNbHeld >= 2 && 2 * aNbHeld > aNbRead;
  }
  catch (Standard_Failure const&)
  {
    return false;
  }
}

//=================================================================================================

//! The angle up to which an edge of a removed face is closed by a tube in a
//! thick solid's last attempt (MakeThickSolid): the analysis' weak
//! tangency, as upstream has it.
static const double THE_CAP_TANGENT_ANGLE = 0.1;

//! Set for that last attempt: ToContext() takes the edges of a removed face
//! for tangent up to THE_CAP_TANGENT_ANGLE.
static thread_local bool theIsCapTangentWide = false;

//! Whether ToContext() met an edge of a removed face that is tangent within
//! THE_CAP_TANGENT_ANGLE and not within the analysis' own tolerance: the
//! last attempt has something to do otherwise.
static thread_local bool theHasNearTangentCapEdge = false;

//! Whether ToContext() found two tubes round tangent edges of one removed
//! face, with no vertex in common, passing through each other: the last
//! attempt has something to do then too.
static thread_local bool theHasTubesThroughEachOther = false;

//! Whether Intersection3D() cut such a pair.
static thread_local bool theHasCutTubePair = false;

//! Whether ToContext() met an edge of a removed face that is tangent to its
//! neighbour, closed by a tube: the attempt without tubes has something to
//! do otherwise.
static thread_local bool theHasTangentCapEdge = false;

//! Set for a thick solid's attempt without those tubes (MakeThickSolid):
//! ToContext() takes no edge of a removed face for tangent, and the
//! neighbour's offset is carried on to the removed face's surface as it is
//! at any other edge.
static thread_local bool theIsCapTangentFlush = false;

//! Set while a thick solid is made a second time with a tube round every
//! tangent edge of a removed face (MakeThickSolid): the first time, with the
//! neighbour's offset led on to a curved removed face where it reaches it,
//! gave no sound solid that opens there.
static thread_local bool theIsCapLedOnOff = false;

//! Set while MakeThickSolid() makes the two of them.
static thread_local bool theIsInLedOnPasses = false;

//! Set while MakeThickSolid() watches an Intersection join for an offset cut
//! back along its own face (BRepOffset_IsLedOnBack()).
static thread_local bool theIsWatchingCutBack = false;

//! Whether ToContext() left a tangent edge of a curved removed face without
//! its tube, the neighbour's offset reaching the removed face led on.
static thread_local bool theHasLedOnCapEdge = false;

//! What IsReachedLedOn() found for an edge, for the attempts of one thick
//! solid: each of them asks.
static thread_local NCollection_DataMap<TopoDS_Shape, bool, TopTools_ShapeMapHasher>
  theIsLedOnOfEdge;

//! Whether the offset of the face <theNF>, led on along its own surface
//! past its edge <theE>, reaches the removed faces: <theE> is an edge of a
//! removed face that is no plane, tangent to theNF there. A cup's wall
//! under a rounded rim, the top and the round removed: the wall's offset,
//! led on upward, meets the round a little above, and the wall runs up to
//! the opening -- as upstream makes it, and as "open here" is meant. A tube
//! round the edge instead ends the wall at the edge, rounded off inside the
//! part (1370.9177 for 1401.5211, a cylinder 10 by 20, its rim rounded 2,
//! wall 1), and is the answer where the offset led on comes to no opening:
//! beside a removed plane, which a fillet's offset never reaches, and where
//! another face's offset is crossed first -- a fillet 2 between two planes
//! removed, wall 1: the two walls led on meet each other and the hollow is
//! closed.
//! By geometry: from points of the edge the offset surface is walked along
//! the direction across the edge, in steps of an eighth of the offset, up
//! to 25 offsets far. A point is reached where it passes through a removed
//! face. The walk ends without that where the surface ends, where its
//! normal is lost, and where it comes nearer than the offset to the surface
//! of another face that stays (a point of the edge nearer than that from
//! the start, by the edge's end, is not asked). All points asked reach, or
//! the edge has its tube.
static bool IsReachedLedOn(
  const TopoDS_Edge&                                                   theE,
  const TopoDS_Face&                                                   theCF,
  const TopoDS_Face&                                                   theNF,
  const TopoDS_Shape&                                                  theFaceComp,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theRemoved,
  const double                                                         theOffset,
  const double                                                         theTol)
{
  if (BRepAdaptor_Surface(theCF, false).GetType() == GeomAbs_Plane || BRep_Tool::Degenerated(theE))
  {
    return false;
  }
  // the edge as the neighbour holds it: the face lies to its left
  const TopoDS_Face aFwdNF = TopoDS::Face(theNF.Oriented(TopAbs_FORWARD));
  TopoDS_Edge       anE;
  int               aNbE = 0;
  for (TopExp_Explorer anExp(aFwdNF, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    if (anExp.Current().IsSame(theE))
    {
      anE = TopoDS::Edge(anExp.Current());
      ++aNbE;
    }
  }
  if (aNbE != 1)
  {
    return false;
  }
  double                          aF = 0., aL = 0.;
  const occ::handle<Geom2d_Curve> aPC = BRep_Tool::CurveOnSurface(anE, aFwdNF, aF, aL);
  if (aPC.IsNull())
  {
    return false;
  }
  const BRepAdaptor_Surface aS(theNF, false);
  const double              aSide  = theNF.Orientation() == TopAbs_REVERSED ? -1. : 1.;
  const double              anOff  = std::abs(theOffset);
  const double              aSlack = std::max(10. * theTol, 1.e-6);
  // a point of the offset surface
  auto aPointAt = [&](const gp_Pnt2d& theUV, gp_Pnt& theP) {
    gp_Pnt aP;
    gp_Vec aDU, aDV;
    aS.D1(theUV.X(), theUV.Y(), aP, aDU, aDV);
    gp_Vec aN = aDU.Crossed(aDV);
    if (aN.Magnitude() < 1.e-12)
    {
      return false;
    }
    aN.Normalize();
    theP = aP.Translated(aN * (theOffset * aSide));
    return true;
  };

  // the other faces that stay, and the removed ones
  struct Other
  {
    TopoDS_Face                Face;
    Bnd_Box                    Box;
    GeomAPI_ProjectPointOnSurf Proj;
    bool                       IsInit   = false;
    bool                       IsBeside = false;
  };

  std::vector<std::unique_ptr<Other>> aKept, aRemoved;
  // a face beside a removed one may be led on to it too, and is asked for
  // its whole surface, however far its own edge is; any other where the
  // point is within two offsets of its box
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aRimE;
  for (int i = 1; i <= theRemoved.Extent(); ++i)
  {
    for (TopExp_Explorer anExp(theRemoved(i), TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      aRimE.Add(anExp.Current());
    }
  }
  for (TopExp_Explorer anExp(theFaceComp, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(anExp.Current());
    if (aFace.IsSame(theNF))
    {
      continue;
    }
    if (theRemoved.Contains(aFace))
    {
      continue;
    }
    std::unique_ptr<Other> anO(new Other);
    anO->Face = aFace;
    BRepBndLib::Add(aFace, anO->Box);
    anO->Box.Enlarge(2. * anOff);
    for (TopExp_Explorer anExpE(aFace, TopAbs_EDGE); anExpE.More() && !anO->IsBeside; anExpE.Next())
    {
      anO->IsBeside = aRimE.Contains(anExpE.Current());
    }
    aKept.push_back(std::move(anO));
  }
  for (int i = 1; i <= theRemoved.Extent(); ++i)
  {
    std::unique_ptr<Other> anO(new Other);
    anO->Face = TopoDS::Face(theRemoved(i));
    BRepBndLib::Add(anO->Face, anO->Box);
    anO->Box.Enlarge(anOff / 4. + aSlack);
    aRemoved.push_back(std::move(anO));
  }
  occ::handle<IntTools_Context> aCtx = new IntTools_Context;
  // nearer than the offset to the surface of another face that stays
  auto anIsBlocked = [&](const gp_Pnt& theP) {
    for (std::unique_ptr<Other>& anO : aKept)
    {
      if (!anO->IsBeside && anO->Box.IsOut(theP))
      {
        continue;
      }
      if (!anO->IsInit)
      {
        anO->Proj.Init(theP, BRep_Tool::Surface(anO->Face));
        anO->IsInit = true;
      }
      else
      {
        anO->Proj.Perform(theP);
      }
      if (anO->Proj.IsDone() && anO->Proj.NbPoints() > 0
          && anO->Proj.LowerDistance() < anOff - aSlack)
      {
        return true;
      }
    }
    return false;
  };
  // through a removed face: on the far side of it from where the walk began
  const double aStep       = anOff / 8.;
  auto         anIsThrough = [&](const gp_Pnt& theP) {
    for (std::unique_ptr<Other>& anO : aRemoved)
    {
      if (anO->Box.IsOut(theP))
      {
        continue;
      }
      GeomAPI_ProjectPointOnSurf& aProj = aCtx->ProjPS(anO->Face);
      aProj.Perform(theP);
      if (!aProj.IsDone() || aProj.NbPoints() == 0 || aProj.LowerDistance() > 2. * aStep)
      {
        continue;
      }
      double aU = 0., aV = 0.;
      aProj.LowerDistanceParameters(aU, aV);
      if (!aCtx->IsPointInFace(anO->Face, gp_Pnt2d(aU, aV)))
      {
        continue;
      }
      gp_Pnt aFoot;
      gp_Vec aDU, aDV;
      aCtx->SurfaceAdaptor(anO->Face).D1(aU, aV, aFoot, aDU, aDV);
      gp_Vec aN = aDU.Crossed(aDV);
      if (anO->Face.Orientation() == TopAbs_REVERSED)
      {
        aN.Reverse();
      }
      // inward the walk begins inside the part, outward outside it
      if (gp_Vec(aFoot, theP).Dot(aN) * theOffset <= 0.)
      {
        return true;
      }
    }
    return false;
  };
  const int aNbAsked = 5, aNbSteps = 200;
  int       aNbReached = 0;
  for (int i = 1; i <= aNbAsked; ++i)
  {
    const double aT = aF + (aL - aF) * i / (aNbAsked + 1.);
    gp_Pnt2d     aUV0;
    gp_Vec2d     aT2;
    aPC->D1(aT, aUV0, aT2);
    if (anE.Orientation() == TopAbs_REVERSED)
    {
      aT2.Reverse();
    }
    // across the edge, away from the face: to the right of the edge
    gp_Vec2d aD(aT2.Y(), -aT2.X());
    gp_Pnt   aP0;
    gp_Vec   aDU, aDV;
    aS.D1(aUV0.X(), aUV0.Y(), aP0, aDU, aDV);
    const double aSpeed = (aDU * aD.X() + aDV * aD.Y()).Magnitude();
    if (aSpeed < 1.e-12)
    {
      return false;
    }
    aD /= aSpeed;
    gp_Pnt aP;
    if (!aPointAt(aUV0, aP))
    {
      return false;
    }
    if (anIsBlocked(aP))
    {
      continue;
    }
    bool isReached = false;
    for (int k = 1; k <= aNbSteps && !isReached; ++k)
    {
      const gp_Pnt2d aUV = aUV0.Translated(aD * (aStep * k));
      if ((!aS.IsUPeriodic() && (aUV.X() < aS.FirstUParameter() || aUV.X() > aS.LastUParameter()))
          || (!aS.IsVPeriodic()
              && (aUV.Y() < aS.FirstVParameter() || aUV.Y() > aS.LastVParameter()))
          || !aPointAt(aUV, aP))
      {
        return false;
      }
      if (anIsThrough(aP))
      {
        isReached = true;
      }
      else if (anIsBlocked(aP))
      {
        return false;
      }
    }
    if (!isReached)
    {
      return false;
    }
    ++aNbReached;
  }
  return aNbReached > 0;
}

//! Set for a thick solid asked again after an answer that is not valid
//! (MakeThickSolid): the tubes and spheres round the edges and vertices of
//! a removed face's neighbours that are not on the removed face are cut by
//! its surface too.
static thread_local bool theIsCuttingFarRounds = false;
// Asked again for the hollow alone (MakeCoveredThickSolid): the offset's
// shells as they were glued, before the unwinding, are kept for it.
static thread_local bool         theIsKeepingHollow = false;
static thread_local TopoDS_Shape theGluedOffsetShells;

//! A solid that is valid and passes through itself nowhere. BRepCheck looks
//! at each face and at the shell's edges, two faces a side each: a skin whose
//! pockets were closed over, each a box of its own inside it, lid on lid with
//! the face that covers them, is valid by it.
static bool IsSoundSolid(const TopoDS_Shape& theShape)
{
  if (theShape.IsNull() || !BRepCheck_Analyzer(theShape).IsValid())
  {
    return false;
  }
  try
  {
    BOPAlgo_ArgumentAnalyzer aChecker;
    aChecker.SetShape1(theShape);
    aChecker.ArgumentTypeMode() = false;
    aChecker.SelfInterMode()    = true;
    aChecker.Perform();
    return !aChecker.HasFaulty();
  }
  catch (Standard_Failure const&)
  {
    return false;
  }
}

//! Whether every face of the shape is a plane.
static bool IsPolyhedron(const TopoDS_Shape& theShape)
{
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(anExp.Current()), false).GetType() != GeomAbs_Plane)
    {
      return false;
    }
  }
  return true;
}

//! Whether every face of the shape lies on a plane, a cylinder, a cone, a
//! sphere or a torus.
static bool IsOfElementarySurfaces(const TopoDS_Shape& theShape)
{
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const GeomAbs_SurfaceType aType =
      BRepAdaptor_Surface(TopoDS::Face(anExp.Current()), false).GetType();
    if (aType != GeomAbs_Plane && aType != GeomAbs_Cylinder && aType != GeomAbs_Cone
        && aType != GeomAbs_Sphere && aType != GeomAbs_Torus)
    {
      return false;
    }
  }
  return true;
}

//! Whether the solid weighs no more than a skin of its thickness can: half
//! the thickness times its area. A wall between a surface and its offset is
//! the thickness times the mean of the two areas, less where the offsets of
//! two faces cut each other and no more where a tube or a piece of sphere
//! joins them (Steiner's formula: t A + t^2 M + 4 pi t^3 / 3 for a convex
//! body, its offset's area A + 2 t M + 4 pi t^2); the rim is area too.
static bool IsNoHeavierThanASkin(const TopoDS_Shape& theShape, const double theThickness)
{
  GProp_GProps aVolume, anArea;
  BRepGProp::VolumeProperties(theShape, aVolume);
  BRepGProp::SurfaceProperties(theShape, anArea);
  return std::abs(aVolume.Mass()) <= 0.5 * std::abs(theThickness) * anArea.Mass() * 1.001;
}

//! Whether the thick solid opens through none of the faces removed: each of
//! them lies whole on its faces still, a grid of its points each on one of
//! them. By the points, not by areas: a T's arm top removed outward leaves,
//! of its plane, a rim of 12 round the opening and a strip of 4 under the
//! stem's wall -- the 16 of the face, which is open.
static bool OpensNowhere(
  const TopoDS_Shape&                                                  theResult,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theRemoved)
{
  if (theResult.IsNull() || theRemoved.IsEmpty())
  {
    return false;
  }
  occ::handle<IntTools_Context> aCtx = new IntTools_Context;
  const int                     aNb  = 7;
  const double                  aTol = 1.e-5;
  NCollection_Sequence<TopoDS_Face> aFaces;
  NCollection_Sequence<Bnd_Box>     aBoxes;
  for (TopExp_Explorer anExp(theResult, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    Bnd_Box aBox;
    BRepBndLib::Add(anExp.Current(), aBox);
    aBox.Enlarge(aTol);
    aFaces.Append(TopoDS::Face(anExp.Current()));
    aBoxes.Append(aBox);
  }
  for (int iF = 1; iF <= theRemoved.Extent(); ++iF)
  {
    const TopoDS_Face&        aRF = TopoDS::Face(theRemoved(iF));
    const BRepAdaptor_Surface aSurf(aRF);
    double                    aU1, aU2, aV1, aV2;
    BRepTools::UVBounds(aRF, aU1, aU2, aV1, aV2);
    int aNbIn = 0;
    for (int i = 1; i <= aNb; ++i)
    {
      for (int j = 1; j <= aNb; ++j)
      {
        const gp_Pnt2d aP2d(aU1 + (aU2 - aU1) * (i - 0.5) / aNb,
                            aV1 + (aV2 - aV1) * (j - 0.5) / aNb);
        if (!aCtx->IsPointInFace(aRF, aP2d))
        {
          continue;
        }
        ++aNbIn;
        const gp_Pnt aP   = aSurf.Value(aP2d.X(), aP2d.Y());
        bool         isOn = false;
        for (int k = 1; k <= aFaces.Length() && !isOn; ++k)
        {
          const TopoDS_Face& aF = aFaces(k);
          isOn = !aBoxes(k).IsOut(aP)
                 && aCtx->IsValidPointForFace(aP, aF, std::max(aTol, BRep_Tool::Tolerance(aF)));
        }
        if (!isOn)
        {
          return false;
        }
      }
    }
    if (aNbIn == 0)
    {
      return false;
    }
  }
  return true;
}

//! Whether an edge of the shape is on more than two faces, a seam counted
//! twice on its face: two sheets of the boundary touch along it, and what
//! they bound is no solid, though BRepCheck takes it -- a cylinder with its
//! top chamfered, the chamfer removed 1 inward, came back valid with its
//! cavity closed and touching the skin along a circle, four faces on it.
static bool HasEdgeOnMoreThanTwoFaces(const TopoDS_Shape& theShape)
{
  NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> aUses;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>          aFaces;
  for (TopExp_Explorer aFExp(theShape, TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    if (!aFaces.Add(aFExp.Current()))
    {
      continue;
    }
    for (TopExp_Explorer anEExp(aFExp.Current(), TopAbs_EDGE); anEExp.More(); anEExp.Next())
    {
      const TopoDS_Edge& anE = TopoDS::Edge(anEExp.Current());
      if (BRep_Tool::Degenerated(anE))
      {
        continue;
      }
      int* aN = aUses.ChangeSeek(anE);
      if (!aN)
      {
        aUses.Bind(anE, 1);
      }
      else if (++(*aN) > 2)
      {
        return true;
      }
    }
  }
  return false;
}

//! A vertex of a thick solid inside the wall of a face that stays: nearer to
//! the face than its thickness, on the wall's side of it, the foot of its
//! normal within the face. The wall is material and no boundary of the
//! solid passes through it: the offsets of two faces nearer each other than
//! twice the thickness have passed each other and were not cut by each
//! other.
static bool HasVertexInAWall(
  const TopoDS_Shape&                                                  theResult,
  const TopoDS_Shape&                                                  theGiven,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& theRemoved,
  const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>& theFaceOffsets,
  const double                                                         theOffset)
{
  struct Wall
  {
    TopoDS_Face               Face;
    Bnd_Box                   Box;
    double                    Offset;
  };
  NCollection_List<Wall> aWalls;
  for (TopExp_Explorer anExp(theGiven, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face& aF = TopoDS::Face(anExp.Current());
    if (theRemoved.Contains(aF))
    {
      continue;
    }
    const double* aOwn = theFaceOffsets.Seek(aF);
    Wall          aW;
    aW.Offset = aOwn ? *aOwn : theOffset;
    if (std::abs(aW.Offset) < Precision::Confusion())
    {
      continue;
    }
    if (BRep_Tool::Surface(aF).IsNull())
    {
      continue;
    }
    aW.Face = aF;
    BRepBndLib::Add(aF, aW.Box);
    aW.Box.Enlarge(std::abs(aW.Offset));
    aWalls.Append(aW);
  }
  // the surfaces of the faces removed: a wall ends on them, and a vertex
  // there is on the solid's boundary by that
  std::vector<std::unique_ptr<GeomAPI_ProjectPointOnSurf>> aRims;
  std::vector<TopoDS_Face>                                 aRimFaces;
  // whether a point is at a distance from one of a removed face's edges
  auto isAtDistanceOfAnEdge =
    [](const gp_Pnt& theP, const TopoDS_Face& theF, const double theD, const double theTol) {
      for (TopExp_Explorer anExpE(theF, TopAbs_EDGE); anExpE.More(); anExpE.Next())
      {
        const TopoDS_Edge& anE = TopoDS::Edge(anExpE.Current());
        double             aF = 0., aL = 0.;
        TopLoc_Location    aLoc;
        occ::handle<Geom_Curve> aC = BRep_Tool::Curve(anE, aLoc, aF, aL);
        if (aC.IsNull())
        {
          continue;
        }
        const gp_Pnt aQ = theP.Transformed(aLoc.Transformation().Inverted());
        double       aD = std::min(aQ.Distance(aC->Value(aF)), aQ.Distance(aC->Value(aL)));
        GeomAPI_ProjectPointOnCurve aProjC(aQ, aC, aF, aL);
        if (aProjC.NbPoints() > 0)
        {
          aD = std::min(aD, aProjC.LowerDistance());
        }
        if (std::abs(aD - theD) < theTol)
        {
          return true;
        }
      }
      return false;
    };
  for (int i = 1; i <= theRemoved.Extent(); ++i)
  {
    TopLoc_Location           aLoc;
    occ::handle<Geom_Surface> aS = BRep_Tool::Surface(TopoDS::Face(theRemoved(i)), aLoc);
    if (!aS.IsNull())
    {
      try
      {
        std::unique_ptr<GeomAPI_ProjectPointOnSurf> aPr(new GeomAPI_ProjectPointOnSurf);
        const occ::handle<Geom_Surface> aRS =
          occ::down_cast<Geom_Surface>(aS->Transformed(aLoc.Transformation()));
        double aU1 = 0., aU2 = 0., aV1 = 0., aV2 = 0.;
        aRS->Bounds(aU1, aU2, aV1, aV2);
        aPr->Init(aRS, aU1, aU2, aV1, aV2);
        aRims.push_back(std::move(aPr));
        aRimFaces.push_back(TopoDS::Face(theRemoved(i)));
      }
      catch (Standard_Failure const&)
      {
      }
    }
  }
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aGivenVertices, aVertices;
  TopExp::MapShapes(theGiven, TopAbs_VERTEX, aGivenVertices);
  TopExp::MapShapes(theResult, TopAbs_VERTEX, aVertices);
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aVE;
  TopExp::MapShapesAndAncestors(theResult, TopAbs_VERTEX, TopAbs_EDGE, aVE);
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aGivenEF;
  TopExp::MapShapesAndAncestors(theGiven, TopAbs_EDGE, TopAbs_FACE, aGivenEF);
  occ::handle<IntTools_Context> aCtx = new IntTools_Context();
  for (int i = 1; i <= aVertices.Extent(); ++i)
  {
    const TopoDS_Vertex& aV = TopoDS::Vertex(aVertices(i));
    if (aGivenVertices.Contains(aV))
    {
      continue;
    }
    const gp_Pnt aP    = BRep_Tool::Pnt(aV);
    const double aVTol = BRep_Tool::Tolerance(aV);
    // on a removed face's surface with every edge it has: the walls end
    // there, and where two have closed over the face the rim is all there is
    bool         isOnRim = false;
    const double aRimTol = std::max(1.e-3 * std::abs(theOffset), 10. * aVTol);
    for (size_t aR = 0; aR < aRims.size() && !isOnRim; ++aR)
    {
      try
      {
        GeomAPI_ProjectPointOnSurf& aProj = *aRims[aR];
        aProj.Perform(aP);
        isOnRim = aProj.NbPoints() > 0 && aProj.LowerDistance() < aRimTol;
        const NCollection_List<TopoDS_Shape>* anEdges = aVE.Seek(aV);
        const NCollection_List<TopoDS_Shape>  aNoEdges;
        for (NCollection_List<TopoDS_Shape>::Iterator itE(anEdges ? *anEdges : aNoEdges);
             itE.More() && isOnRim;
             itE.Next())
        {
          const TopoDS_Edge& anE = TopoDS::Edge(itE.Value());
          if (BRep_Tool::Degenerated(anE))
          {
            continue;
          }
          double                  aF = 0., aL = 0.;
          occ::handle<Geom_Curve> aC = BRep_Tool::Curve(anE, aF, aL);
          if (aC.IsNull())
          {
            continue;
          }
          const gp_Pnt aMid = aC->Value(0.5 * (aF + aL));
          aProj.Perform(aMid);
          isOnRim = aProj.NbPoints() > 0 && aProj.LowerDistance() < aRimTol;
          // Or an edge of the tube round a tangent edge of the removed
          // face, or of the piece of sphere at its end: at the thickness
          // from the face's edge. The lip such a tube leaves on the
          // removed face ends where the face's next edge is a sharp one,
          // on the face's surface carried on beyond it -- within the wall
          // of the face across that edge by its distance, and on the
          // solid's boundary, that wall cut by the surface there.
          if (!isOnRim && BRepOffset_FixLevel() >= 5)
          {
            isOnRim = isAtDistanceOfAnEdge(aMid, aRimFaces[aR], std::abs(theOffset), aRimTol);
          }
        }
      }
      catch (Standard_Failure const&)
      {
      }
    }
    if (isOnRim)
    {
      continue;
    }
    // On a removed face's surface, the vertex is in no wall of a face beside
    // that removed face: such a wall ends there, cut off by the surface, and
    // its end is the solid's boundary -- up to where the offset of a face
    // further off cuts it (the cup's floor removed by more than half its
    // wall: the rim on the floor's plane ends on the outer side's offset,
    // within the inner side's wall).
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aEndingHere;
    for (size_t aR = 0; aR < aRims.size(); ++aR)
    {
      try
      {
        GeomAPI_ProjectPointOnSurf& aProj = *aRims[aR];
        aProj.Perform(aP);
        if (!(aProj.NbPoints() > 0 && aProj.LowerDistance() < aRimTol))
        {
          continue;
        }
      }
      catch (Standard_Failure const&)
      {
        continue;
      }
      for (TopExp_Explorer anExpE(aRimFaces[aR], TopAbs_EDGE); anExpE.More(); anExpE.Next())
      {
        const NCollection_List<TopoDS_Shape>* aLF = aGivenEF.Seek(anExpE.Current());
        if (!aLF)
        {
          continue;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator itF(*aLF); itF.More(); itF.Next())
        {
          aEndingHere.Add(itF.Value());
        }
      }
    }
    for (NCollection_List<Wall>::Iterator it(aWalls); it.More(); it.Next())
    {
      const Wall& aW = it.Value();
      if (aW.Box.IsOut(aP) || aEndingHere.Contains(aW.Face))
      {
        continue;
      }
      const double aT      = std::abs(aW.Offset);
      const double aMargin = std::max(1.e-3 * aT, 10. * aVTol);
      try
      {
        GeomAPI_ProjectPointOnSurf& aProj = aCtx->ProjPS(aW.Face);
        aProj.Perform(aP);
        for (int k = 1; k <= aProj.NbPoints(); ++k)
        {
          const double aD = aProj.Distance(k);
          if (aD < aMargin || aD > aT - aMargin)
          {
            continue;
          }
          double aU = 0., aVv = 0.;
          aProj.Parameters(k, aU, aVv);
          gp_Dir aN;
          // (no normal at a pole or an apex of the wall's face: no side there)
          if (!BOPTools_AlgoTools3D::GetNormalToSurface(BRep_Tool::Surface(aW.Face), aU, aVv, aN))
          {
            continue;
          }
          gp_Vec aOut(aN);
          if (aW.Face.Orientation() == TopAbs_REVERSED)
          {
            aOut.Reverse();
          }
          // the wall is outside the face for a positive offset
          const double aSide = gp_Vec(aProj.Point(k), aP).Dot(aOut);
          if ((aSide > 0.) != (aW.Offset > 0.))
          {
            continue;
          }
          TopAbs_State aState = aCtx->FClass2d(aW.Face).Perform(gp_Pnt2d(aU, aVv));
          if (aState == TopAbs_ON)
          {
            // on the face's seam is within it: on its outline only where an
            // edge that is no seam is near
            aState = TopAbs_IN;
            const gp_Pnt aFoot = aProj.Point(k);
            for (TopExp_Explorer anExpE(aW.Face, TopAbs_EDGE);
                 anExpE.More() && aState == TopAbs_IN;
                 anExpE.Next())
            {
              const TopoDS_Edge& anE = TopoDS::Edge(anExpE.Current());
              if (BRep_Tool::Degenerated(anE) || BRep_Tool::IsClosed(anE, aW.Face))
              {
                continue;
              }
              double                  aF = 0., aL = 0.;
              occ::handle<Geom_Curve> aC = BRep_Tool::Curve(anE, aF, aL);
              if (aC.IsNull())
              {
                continue;
              }
              double aDE = std::min(aFoot.Distance(aC->Value(aF)), aFoot.Distance(aC->Value(aL)));
              GeomAPI_ProjectPointOnCurve aProjC(aFoot, aC, aF, aL);
              if (aProjC.NbPoints() > 0)
              {
                aDE = std::min(aDE, aProjC.LowerDistance());
              }
              if (aDE < aMargin)
              {
                aState = TopAbs_ON;
              }
            }
          }
          if (aState == TopAbs_IN)
          {
            return true;
          }
        }
      }
      catch (Standard_Failure const&)
      {
      }
    }
  }
  return false;
}

//! How convex a face is across one of its edges, at the edge's middle: the
//! normal curvature of its surface in the direction square to the edge,
//! positive where the surface bends away from the face's outer side (a
//! cylinder or a sphere seen from outside). False where it cannot be read.
static bool ConvexityAcross(const TopoDS_Edge& theE, const TopoDS_Face& theF, double& theC)
{
  double                    aF = 0., aL = 0.;
  occ::handle<Geom2d_Curve> aPC = BRep_Tool::CurveOnSurface(theE, theF, aF, aL);
  occ::handle<Geom_Surface> aS  = BRep_Tool::Surface(theF);
  if (aPC.IsNull() || aS.IsNull())
  {
    return false;
  }
  gp_Pnt2d aUV;
  gp_Vec2d aT2d;
  aPC->D1(0.5 * (aF + aL), aUV, aT2d);
  gp_Pnt aP;
  gp_Vec aDU, aDV, aD2U, aD2V, aDUV;
  aS->D2(aUV.X(), aUV.Y(), aP, aDU, aDV, aD2U, aD2V, aDUV);
  gp_Vec aN = aDU ^ aDV;
  if (aN.Magnitude() < gp::Resolution())
  {
    return false;
  }
  aN.Normalize();
  const gp_Vec aT = aDU * aT2d.X() + aDV * aT2d.Y();
  const gp_Vec aD = aN ^ aT;
  if (aD.Magnitude() < gp::Resolution())
  {
    return false;
  }
  // aD = a * aDU + b * aDV
  const double aE = aDU.Dot(aDU), aFF = aDU.Dot(aDV), aG = aDV.Dot(aDV);
  const double aDet = aE * aG - aFF * aFF;
  if (std::abs(aDet) < gp::Resolution())
  {
    return false;
  }
  const double a = (aD.Dot(aDU) * aG - aD.Dot(aDV) * aFF) / aDet;
  const double b = (aD.Dot(aDV) * aE - aD.Dot(aDU) * aFF) / aDet;
  const double aK =
    (aD2U.Dot(aN) * a * a + 2. * aDUV.Dot(aN) * a * b + aD2V.Dot(aN) * b * b) / aD.SquareMagnitude();
  theC = theF.Orientation() == TopAbs_REVERSED ? aK : -aK;
  return true;
}

//! The Arc join's thick solid and the Intersection join's differ nowhere:
//! no edge between two faces that stay would have a tube (none concave
//! inward, none convex outward), and where a removed face is tangent to a
//! face beside it, that face's offset carried on never comes to the removed
//! face -- no more convex across the edge than the removed face outward, no
//! less inward.
static bool JoinsDifferNowhere(
  const TopoDS_Shape&                                                       theShape,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>&      theRemoved,
  const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>& theFaceOffsets,
  const double                                                              theOffset,
  const double                                                              theTol)
{
  BRepOffset_Analyse anAnalyse;
  anAnalyse.Perform(theShape, analyseTolAngle(theTol, theOffset));
  const ChFiDS_TypeOfConcavity aTubeType = theOffset < 0. ? ChFiDS_Concave : ChFiDS_Convex;
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEF;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, anEF);
  for (int i = 1; i <= anEF.Extent(); ++i)
  {
    const TopoDS_Edge& anE = TopoDS::Edge(anEF.FindKey(i));
    if (BRep_Tool::Degenerated(anE) || anEF(i).Extent() != 2)
    {
      continue;
    }
    const TopoDS_Face& aF1  = TopoDS::Face(anEF(i).First());
    const TopoDS_Face& aF2  = TopoDS::Face(anEF(i).Last());
    const bool         isR1 = theRemoved.Contains(aF1), isR2 = theRemoved.Contains(aF2);
    if ((isR1 && isR2) || aF1.IsSame(aF2))
    {
      continue;
    }
    if (isR1 || isR2)
    {
      if (!ChFi3d::IsTangentFaces(anE, aF1, aF2, THE_CAP_TANGENT_ANGLE, GeomAbs_G1))
      {
        continue;
      }
      const TopoDS_Face& aRF  = isR1 ? aF1 : aF2;
      const TopoDS_Face& aNF  = isR1 ? aF2 : aF1;
      const double*      aOwn = theFaceOffsets.Seek(aNF);
      const double       aT   = aOwn ? *aOwn : theOffset;
      double             aCR = 0., aCN = 0.;
      if (!ConvexityAcross(anE, aRF, aCR) || !ConvexityAcross(anE, aNF, aCN)
          || aT * (aCN - aCR) > 1.e-9)
      {
        return false;
      }
      continue;
    }
    if (!anAnalyse.HasAncestor(anE))
    {
      return false;
    }
    const NCollection_List<BRepOffset_Interval>& aLT = anAnalyse.Type(anE);
    for (NCollection_List<BRepOffset_Interval>::Iterator itT(aLT); itT.More(); itT.Next())
    {
      const ChFiDS_TypeOfConcavity aType = itT.Value().Type();
      if (aType == aTubeType
          || (aType != ChFiDS_Convex && aType != ChFiDS_Concave && aType != ChFiDS_Tangential))
      {
        return false;
      }
    }
  }
  return true;
}

//! An edge of the result that lies further off one of its pcurves than its
//! tolerance says, by no more than 1e-6, is given the tolerance it has: by
//! the measure BOP's check of a shape takes (BOPTools_AlgoTools::
//! ComputeTolerance), 5 per cent over. A section's tolerance is what its
//! curve and pcurves part by at the points they were fitted or compared at,
//! and between those they part by a little more: a box with every edge
//! filleted, a fillet removed 1 outward, had four edges 1.4e-7 off under a
//! tolerance of 1.4e-7, and BOP named each (BOPAlgo_InvalidCurveOnSurface).
//! The edges of the shape given are left as they are, and those further
//! off: that is no rounding.
static void SettleEdgeTolerances(const TopoDS_Shape& theResult, const TopoDS_Shape& theGiven)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aGiven;
  TopExp::MapShapes(theGiven, TopAbs_EDGE, aGiven);
  BRep_Builder aB;
  for (TopExp_Explorer aFExp(theResult, TopAbs_FACE); aFExp.More(); aFExp.Next())
  {
    const TopoDS_Face& aF = TopoDS::Face(aFExp.Current());
    for (TopExp_Explorer anEExp(aF, TopAbs_EDGE); anEExp.More(); anEExp.Next())
    {
      const TopoDS_Edge& anE = TopoDS::Edge(anEExp.Current());
      if (aGiven.Contains(anE) || BRep_Tool::Degenerated(anE))
      {
        continue;
      }
      double aD = 0., aT = 0.;
      try
      {
        if (!BOPTools_AlgoTools::ComputeTolerance(aF, anE, aD, aT))
        {
          continue;
        }
      }
      catch (Standard_Failure const&)
      {
        continue;
      }
      if (aD > BRep_Tool::Tolerance(anE) && aD <= 1.e-6)
      {
        const double aTol = 1.05 * aD;
        aB.UpdateEdge(anE, aTol);
        for (TopoDS_Iterator anItV(anE); anItV.More(); anItV.Next())
        {
          aB.UpdateVertex(TopoDS::Vertex(anItV.Value()), aTol);
        }
      }
    }
  }
}

//! Set while a thick solid is made of an analytic twin (MakeThickSolid).
static thread_local bool theIsOnAnalyticTwin = false;

//=======================================================================
// function : MakeThickSolid
// purpose  : The thick solid of the shape as it is given; and, refused or
//            invalid, of its analytic twin where it has one
//            (BRepOffset_Tool::AnalyticTwin): a solid whose planes,
//            cylinders, cones, lines and circles are B-splines -- one scaled
//            or converted, or read from a file that has them so -- is offset
//            by what is made for B-splines, tubes swept along B-spline lines
//            and their sections found by approximation, and was refused
//            where the same solid in analytic form is made: half the runs
//            of the probe's shapes turned to B-splines. The twin's answer
//            is taken where it is valid and nowhere through itself, and its
//            images come back under the faces and edges given. What had an
//            answer keeps it.
//=======================================================================
void BRepOffset_MakeOffset::MakeThickSolid(const Message_ProgressRange& theRange)
{
  // The shape given is frozen while the thick solid is made, as a value of
  // a FreeCAD document is, and thawed after: what would change a vertex or
  // an edge of it -- a loop's wire merging two vertices it finds within each
  // other's tolerance, a tolerance widened -- changes a copy (the TKBRep
  // Immutable flag). Not frozen, the shape was changed behind its owner's
  // back where an attempt failed: the hexagon with its top edges filleted
  // 1.5, a fillet removed 1.5 inward, refused -- and a vertex of the shape
  // given moved 1.5 down, its tolerance 1.5, the shape broken for the next
  // operation on it. And an unfrozen shape is made as a frozen one, a
  // FreeCAD document's, is. From fix level 5; a shape frozen already stays
  // so.
  struct FreezeScope
  {
    NCollection_List<occ::handle<TopoDS_TShape>> myThawed;

    explicit FreezeScope(const TopoDS_Shape& theShape)
    {
      NCollection_Map<occ::handle<TopoDS_TShape>> aSeen;
      Freeze(theShape, aSeen);
    }

    void Freeze(const TopoDS_Shape&                          theShape,
                NCollection_Map<occ::handle<TopoDS_TShape>>& theSeen)
    {
      if (theShape.IsNull())
      {
        return;
      }
      const occ::handle<TopoDS_TShape>& aT = theShape.TShape();
      if (aT->Immutable() || !theSeen.Add(aT))
      {
        return;
      }
      for (TopoDS_Iterator anIt(theShape, false, false); anIt.More(); anIt.Next())
      {
        Freeze(anIt.Value(), theSeen);
      }
      aT->Immutable(true);
      myThawed.Append(aT);
    }

    ~FreezeScope()
    {
      for (NCollection_List<occ::handle<TopoDS_TShape>>::Iterator anIt(myThawed); anIt.More();
           anIt.Next())
      {
        anIt.Value()->Immutable(false);
      }
    }
  };
  std::unique_ptr<FreezeScope> aFreeze;
  if (theThickSolidDepth == 0 && !theIsOnAnalyticTwin && BRepOffset_FixLevel() >= 5)
  {
    aFreeze.reset(new FreezeScope(myInitialShape));
  }
  // From fix level 5, the Intersection join inward: no answer where an
  // offset led on over an edge it shares smoothly with a removed face was
  // cut back along its own face, by the removed face's surface carried on
  // (BRepOffset_SectionTie.pxx). The Arc join has its tubes to go back to
  // there; this join has nothing, and its answer was valid and wrong -- the
  // boss on a plate with a round of 2 at its foot, the boss's side removed
  // 0.5 inward: 1146.2603 where the wall led on is 1183.4885. Upstream
  // refuses it.
  if (theThickSolidDepth == 0 && !theIsOnAnalyticTwin && !theIsWatchingCutBack && !myThickening
      && !myOriginalFaces.IsEmpty() && myJoin == GeomAbs_Intersection && myOffset < 0.
      && BRepOffset_FixLevel() >= 5)
  {
    struct WatchScope
    {
      WatchScope()
      {
        theIsWatchingCutBack     = true;
        BRepOffset_IsLedOnBack() = false;
      }

      ~WatchScope()
      {
        theIsWatchingCutBack     = false;
        BRepOffset_IsLedOnBack() = false;
      }
    } aWatchScope;

    const BRepOffset_CutBackWatchScope aCutBackWatch(true);

    MakeThickSolid(theRange);
    if (myDone && BRepOffset_IsLedOnBack())
    {
      myDone  = false;
      myError = BRepOffset_UnknownError;
      myOffsetShape.Nullify();
    }
    return;
  }
  // With the Arc join an edge where a removed face runs on smoothly into a
  // face that stays is closed by a tube (ToContext) -- but not, inward,
  // where the removed faces are curved there and the neighbours' offsets,
  // led on, reach them at every such edge (IsReachedLedOn): there the wall
  // runs up to the opening, as upstream makes it. Made so first; where that
  // gives no sound solid that opens through the removed faces, once more
  // with the tubes, as before -- what had an answer keeps one. At every fix
  // level: a document made on upstream had the wall led on.
  if (theThickSolidDepth == 0 && !theIsOnAnalyticTwin && !theIsInLedOnPasses && !myThickening
      && !myOriginalFaces.IsEmpty() && myJoin == GeomAbs_Arc)
  {
    const TopoDS_Shape                                                  aShape   = myInitialShape;
    const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aRemoved = myOriginalFaces;
    const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> aFaceOffsets =
      myFaceOffset;
    const double anOffset               = myOffset;
    const double aTol                   = myTol;
    const bool   isInter                = myInter;
    const bool   isLinearizationAllowed = myIsLinearizationAllowed;

    struct LedOnScope
    {
      LedOnScope()
      {
        theIsInLedOnPasses = true;
        theIsCapLedOnOff   = false;
        theHasLedOnCapEdge = false;
        theIsLedOnOfEdge.Clear();
        BRepOffset_IsLedOnBack() = false;
      }

      ~LedOnScope()
      {
        theIsInLedOnPasses = false;
        theIsCapLedOnOff   = false;
        theHasLedOnCapEdge = false;
        theIsLedOnOfEdge.Clear();
        BRepOffset_IsLedOnBack() = false;
      }
    } aLedOnScope;

    MakeThickSolid(theRange);
    // (not where an offset led on was cut back along its own face, by a
    // removed face's surface carried on: BRepOffset_SectionTie.pxx)
    if (!theHasLedOnCapEdge
        || (!BRepOffset_IsLedOnBack() && myDone && IsSoundSolid(myOffsetShape)
            && !OpensNowhere(myOffsetShape, aRemoved)))
    {
      return;
    }
    // Stopped by the user: no answer, and no second pass, which nobody could
    // stop.
    if (myError == BRepOffset_UserBreak || theRange.UserBreak())
    {
      myDone  = false;
      myError = BRepOffset_UserBreak;
      myOffsetShape.Nullify();
      return;
    }
    theIsCapLedOnOff = true;
    Initialize(aShape,
               anOffset,
               aTol,
               myMode,
               isInter,
               mySelfInter,
               GeomAbs_Arc,
               myThickening,
               myRemoveIntEdges);
    AllowLinearization(isLinearizationAllowed);
    for (int i = 1; i <= aRemoved.Extent(); ++i)
    {
      AddFace(TopoDS::Face(aRemoved(i)));
    }
    for (NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>::Iterator anIt(
           aFaceOffsets);
         anIt.More();
         anIt.Next())
    {
      SetOffsetOnFace(TopoDS::Face(anIt.Key()), anIt.Value());
    }
    MakeThickSolid(Message_ProgressRange());
    return;
  }
  if (theThickSolidDepth != 0 || theIsOnAnalyticTwin || myThickening || myOriginalFaces.IsEmpty())
  {
    MakeThickSolidAsGiven(theRange);
    return;
  }
  // The answer, of the shape as given or of its twin; then, from level 5,
  // none where an edge of it is on more than two faces.
  const bool isManifoldAsked = BRepOffset_FixLevel() >= 5;
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aRemovedAsked =
    myOriginalFaces;
  const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> aFaceOffsetsAsked =
    myFaceOffset;
  const double       anOffsetAsked        = myOffset;
  const TopoDS_Shape aShapeAsked          = myInitialShape;
  const bool         isInterAsked         = myInter;
  const bool         isLinearizationAsked = myIsLinearizationAllowed;
  const double       aTolAsked            = myTol;
  auto               aMakeIt              = [&]() {
  // What it is asked for, to be asked of the twin.
  const TopoDS_Shape                                                  aShape   = myInitialShape;
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aRemoved = myOriginalFaces;
  const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> aFaceOffsets =
    myFaceOffset;
  const double           anOffset = myOffset;
  const bool             isInter  = myInter;
  const GeomAbs_JoinType aJoin    = myJoin;
  // (an attempt begins: whether an offset led on was cut back along its own
  // face, BRepOffset_SectionTie.pxx, is asked of the attempt whose answer is
  // given -- of all its pieces, and of no attempt before it)
  BRepOffset_IsLedOnBack() = false;
  MakeThickSolidAsGiven(theRange);
  if (myDone && BRepCheck_Analyzer(myOffsetShape).IsValid()
      && !(isManifoldAsked && HasEdgeOnMoreThanTwoFaces(myOffsetShape)))
  {
    return;
  }
  TopoDS_Shape aGiven = aShape;
  while (!aGiven.IsNull() && aGiven.ShapeType() == TopAbs_COMPOUND && aGiven.NbChildren() == 1)
  {
    aGiven = TopoDS_Iterator(aGiven).Value();
  }
  TopoDS_Shape                                                             aTwin;
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> anOrigin, aTwinOf;
  if (!BRepOffset_Tool::AnalyticTwin(aGiven, aTwin, anOrigin))
  {
    return;
  }
  for (NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator anIt(
         anOrigin);
       anIt.More();
       anIt.Next())
  {
    aTwinOf.Bind(anIt.Value(), anIt.Key());
  }
  BRepOffset_MakeOffset aMO;
  aMO.Initialize(aTwin,
                 anOffset,
                 myTol,
                 myMode,
                 isInter,
                 mySelfInter,
                 aJoin,
                 myThickening,
                 myRemoveIntEdges);
  aMO.AllowLinearization(myIsLinearizationAllowed);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aTwinRemoved;
  for (int i = 1; i <= aRemoved.Extent(); ++i)
  {
    const TopoDS_Shape* aF = aTwinOf.Seek(aRemoved(i));
    if (!aF)
    {
      return;
    }
    aMO.AddFace(TopoDS::Face(*aF));
    aTwinRemoved.Add(*aF);
  }
  for (NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>::Iterator anIt(
         aFaceOffsets);
       anIt.More();
       anIt.Next())
  {
    if (const TopoDS_Shape* aF = aTwinOf.Seek(anIt.Key()))
    {
      aMO.SetOffsetOnFace(TopoDS::Face(*aF), anIt.Value());
    }
  }
  // (the twin is an attempt of its own: where its answer is not taken, the
  // given shape's stands with what was found of it)
  struct CutBackOfGiven
  {
    const bool myWas;
    bool       myIsTwinTaken = false;

    CutBackOfGiven()
        : myWas(BRepOffset_IsLedOnBack())
    {
      BRepOffset_IsLedOnBack() = false;
    }

    ~CutBackOfGiven()
    {
      if (!myIsTwinTaken)
      {
        BRepOffset_IsLedOnBack() = myWas;
      }
    }
  } aCutBackOfGiven;

  theIsOnAnalyticTwin = true;
  try
  {
    aMO.MakeThickSolid(Message_ProgressRange());
  }
  catch (Standard_Failure const&)
  {
    theIsOnAnalyticTwin = false;
    return;
  }
  theIsOnAnalyticTwin = false;
  // An answer nothing asked to see before: sound, open through the faces
  // removed, and with the offset of a face that stays in it, or none. A
  // shaft in two steps with a fillet between them, as B-splines, its end
  // removed 1 inward: the twin's thick solid was valid, sound and 4131.4075
  // where the skin is 1424.3925 -- the shaft with a dent, every offset
  // dropped and the rim's faces left.
  if (!aMO.IsDone() || !IsSoundSolid(aMO.Shape()) || OpensNowhere(aMO.Shape(), aTwinRemoved))
  {
    return;
  }
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResultFaces;
  TopExp::MapShapes(aMO.Shape(), TopAbs_FACE, aResultFaces);
  bool hasOffset = false;
  for (TopExp_Explorer anExp(aTwin, TopAbs_FACE); anExp.More() && !hasOffset; anExp.Next())
  {
    if (aTwinRemoved.Contains(anExp.Current()))
    {
      continue;
    }
    const NCollection_List<TopoDS_Shape>& aLIm = aMO.Generated(anExp.Current());
    for (NCollection_List<TopoDS_Shape>::Iterator it(aLIm); it.More() && !hasOffset; it.Next())
    {
      hasOffset = aResultFaces.Contains(it.Value()) && !it.Value().IsSame(anExp.Current());
    }
  }
  if (!hasOffset)
  {
    return;
  }
  const NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aNoMore;
  // The twin's faces and edges that stay, or what the twin's thick solid
  // made of them, are the shape's own made again: Modified() answers with
  // them, by myImageOffset, so that a face of the result on a plane or a
  // cylinder is known for the B-spline face it stands for.
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> aKept;
  for (int aPass = 0; aPass < 2; ++aPass)
  {
    for (TopExp_Explorer anExp(aTwin, aPass == 0 ? TopAbs_FACE : TopAbs_EDGE); anExp.More();
         anExp.Next())
    {
      const TopoDS_Shape& aT = anExp.Current();
      const TopoDS_Shape* anO = anOrigin.Seek(aT);
      if (!anO || aTwinRemoved.Contains(aT) || aKept.IsBound(*anO))
      {
        continue;
      }
      NCollection_List<TopoDS_Shape> aLIm = aMO.Modified(aT);
      if (aLIm.IsEmpty() && !aMO.IsDeleted(aT))
      {
        aLIm.Append(aT);
      }
      if (!aLIm.IsEmpty())
      {
        aKept.Bind(*anO, aLIm);
      }
    }
  }
  aCutBackOfGiven.myIsTwinTaken = true;
  TakeThickSolidOf(aMO, anOrigin, aNoMore);
  myImageOffset.Clear();
  for (NCollection_DataMap<TopoDS_Shape,
                           NCollection_List<TopoDS_Shape>,
                           TopTools_ShapeMapHasher>::Iterator anIt(aKept);
       anIt.More();
       anIt.Next())
  {
    myImageOffset.SetRoot(anIt.Key());
    myImageOffset.Bind(anIt.Key(), anIt.Value());
  }
  };
  aMakeIt();
  const GeomAbs_JoinType aJoinAsked = myJoin;
  auto                   anAskAgain = [&](const bool theIsInter, const GeomAbs_JoinType theJoin) {
    // (the analysis keeps the types of its edges from one Perform to the
    // next, the Intersection join's tangent caps among them)
    myAnalyse.Clear();
    Initialize(aShapeAsked,
               anOffsetAsked,
               aTolAsked,
               myMode,
               theIsInter,
               mySelfInter,
               theJoin,
               myThickening,
               myRemoveIntEdges);
    AllowLinearization(isLinearizationAsked);
    for (int i = 1; i <= aRemovedAsked.Extent(); ++i)
    {
      AddFace(TopoDS::Face(aRemovedAsked(i)));
    }
    for (NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>::Iterator anIt(
           aFaceOffsetsAsked);
         anIt.More();
         anIt.Next())
    {
      SetOffsetOnFace(TopoDS::Face(anIt.Key()), anIt.Value());
    }
    try
    {
      aMakeIt();
    }
    catch (Standard_Failure const&)
    {
      myDone = false;
    }
    myInter = isInterAsked;
    myJoin  = aJoinAsked;
  };
  // From fix level 5: the Intersection join with no valid answer, where the
  // two joins differ nowhere (JoinsDifferNowhere), is given the Arc join's,
  // made with all the Arc join has. The checks below judge it as any other.
  if (isManifoldAsked && aJoinAsked == GeomAbs_Intersection
      && !(myDone && BRepCheck_Analyzer(myOffsetShape).IsValid())
      && JoinsDifferNowhere(aShapeAsked, aRemovedAsked, aFaceOffsetsAsked, anOffsetAsked, myTol))
  {
    anAskAgain(isInterAsked, GeomAbs_Arc);
    if (!(myDone && BRepCheck_Analyzer(myOffsetShape).IsValid()))
    {
      myDone  = false;
      myError = BRepOffset_UnknownError;
    }
  }
  // From fix level 5: refused still, made again with the loops
  // taking two vertices for one only within 100 x Precision::Confusion(),
  // not BRepAlgo_Loop's own 0.001 -- a distance that knows nothing of the
  // shape's size. A tube with its top edges filleted 1, its outer wall
  // removed 1.0005 inward: the offset of its top cuts the offset of the
  // inner wall 0.0005 below where the fillet's offset ended it, the loop
  // took the two vertices on the wall's seam for one, the wall was never cut
  // and the offset came apart -- refused from just over the fillets' radius
  // to 0.001 over it. Smaller everywhere, the loops leave apart vertices
  // that are one (a loose end 0.00066 in the join of the suite's dome, and
  // the dome outward refused): only an attempt refused is made so, and one
  // with an answer, valid or not, keeps it. And only where a face kept is a
  // cylinder, a torus or a sphere whose offset turns inside out by less than
  // twice that 0.001 (BRepOffset_Reversed, and not so offset 0.002 less):
  // made again for every refusal, the corpus at level 5 took a quarter
  // longer. Twice, for the loop drops a piece of an edge whose ends are
  // within 0.001 in the face's (u, v), not in space (BRepAlgo_Loop::CutEdge,
  // held to the smaller distance too): the tube's inner wall removed was
  // refused to 0.0013 over the radius.
  auto aIsAHairOverARadius = [&]() -> bool {
    constexpr double aHair = 2.e-3;
    for (TopExp_Explorer anExp(aShapeAsked, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      const TopoDS_Face& aF = TopoDS::Face(anExp.Current());
      if (aRemovedAsked.Contains(aF))
      {
        continue;
      }
      const double* aOwn  = aFaceOffsetsAsked.Seek(aF);
      double        anOff = aOwn ? *aOwn : anOffsetAsked;
      if (std::abs(anOff) <= aHair)
      {
        continue;
      }
      if (aF.Orientation() == TopAbs_REVERSED)
      {
        anOff = -anOff;
      }
      TopLoc_Location           aLoc;
      occ::handle<Geom_Surface> aS = BRep_Tool::Surface(aF, aLoc);
      if (aS.IsNull())
      {
        continue;
      }
      if (occ::handle<Geom_RectangularTrimmedSurface> aRT =
            occ::down_cast<Geom_RectangularTrimmedSurface>(aS))
      {
        aS = aRT->BasisSurface();
      }
      if (!aS->IsKind(STANDARD_TYPE(Geom_ToroidalSurface))
          && !aS->IsKind(STANDARD_TYPE(Geom_CylindricalSurface))
          && !aS->IsKind(STANDARD_TYPE(Geom_SphericalSurface)))
      {
        continue;
      }
      BRepOffset_Status aStatus = BRepOffset_Good;
      BRepOffset::Surface(aS, anOff, aStatus);
      if (aStatus != BRepOffset_Reversed)
      {
        continue;
      }
      BRepOffset::Surface(aS, anOff > 0. ? anOff - aHair : anOff + aHair, aStatus);
      if (aStatus != BRepOffset_Reversed)
      {
        return true;
      }
    }
    return false;
  };
  if (isManifoldAsked && !myDone && aIsAHairOverARadius())
  {
    struct TolConfScope
    {
      const double myOld;

      explicit TolConfScope(const double theTolConf)
          : myOld(BRepOffset_MakeLoops_TolConf(theTolConf))
      {
      }

      ~TolConfScope() { BRepOffset_MakeLoops_TolConf(myOld); }
    };
    // (and, refused so too, at Precision::Confusion(): within 1e-5 of the
    // radius the two vertices are closer than the first distance. The first
    // stays, for what it made stays as it was made)
    for (const double aTolConf : {100. * Precision::Confusion(), Precision::Confusion()})
    {
      {
        const TolConfScope aScope(aTolConf);
        anAskAgain(isInterAsked, aJoinAsked);
      }
      if (myDone)
      {
        break;
      }
    }
    if (!(myDone && BRepCheck_Analyzer(myOffsetShape).IsValid()))
    {
      myDone  = false;
      myError = BRepOffset_UnknownError;
    }
  }
  // An answer that is not valid, or none, is asked again with the tubes and
  // spheres of the removed faces' neighbours, those not on a removed face,
  // cut by the removed faces' surfaces (theIsCuttingFarRounds), and with the
  // crossings of two edges at an end taken by distance (the sections' ends
  // on the arcs between those tubes and spheres); not valid so too, it is
  // made again as it was, or refused as it was. (None, and the offset of a
  // face beside a removed plane wholly beyond it: the box chamfered 1
  // down and 3 across, its top removed outward by 1.055 or more -- the
  // chamfers' offsets pass wholly above the top's plane, and the wall ends
  // there in the tubes round the chamfers' lower edges, cut by the plane.)
  // The validity is looked at only where a tube or sphere can reach a removed
  // face's surface at all: a point of an edge with no vertex on that face
  // (ends and three points between), or a vertex not on it, within the
  // thickness of the surface; a surface that is no plane, cylinder, cone,
  // sphere or torus counts as reached.
  auto aHasFarRoundAtACap = [&]() {
    double aReach = std::abs(anOffsetAsked);
    for (NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>::Iterator itO(
           aFaceOffsetsAsked);
         itO.More();
         itO.Next())
    {
      aReach = std::max(aReach, std::abs(itO.Value()));
    }
    aReach += 10. * myTol;
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
    TopExp::MapShapes(aShapeAsked, TopAbs_EDGE, anEdges);
    for (int i = 1; i <= aRemovedAsked.Extent(); ++i)
    {
      const TopoDS_Face&  aCF = TopoDS::Face(aRemovedAsked(i));
      GeomAdaptor_Surface aGAS(BRep_Tool::Surface(aCF));
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anOwn;
      TopExp::MapShapes(aCF, TopAbs_VERTEX, anOwn);
      for (int j = 1; j <= anEdges.Extent(); ++j)
      {
        const TopoDS_Edge& anE = TopoDS::Edge(anEdges(j));
        if (BRep_Tool::Degenerated(anE))
        {
          continue;
        }
        TopoDS_Vertex aV1, aV2;
        TopExp::Vertices(anE, aV1, aV2);
        const bool isOn1 = !aV1.IsNull() && anOwn.Contains(aV1);
        const bool isOn2 = !aV2.IsNull() && anOwn.Contains(aV2);
        if (isOn1 && isOn2)
        {
          continue;
        }
        BRepAdaptor_Curve aBAC(anE);
        if (Precision::IsInfinite(aBAC.FirstParameter())
            || Precision::IsInfinite(aBAC.LastParameter()))
        {
          return true;
        }
        for (int k = 0; k <= 4; ++k)
        {
          gp_Pnt aP;
          if (isOn1 || isOn2)
          {
            // the edge ends on the removed face: its far vertex alone
            if (k > 0 || (isOn1 ? aV2 : aV1).IsNull())
            {
              break;
            }
            aP = BRep_Tool::Pnt(isOn1 ? aV2 : aV1);
          }
          else
          {
            aP = aBAC.Value(aBAC.FirstParameter()
                            + (aBAC.LastParameter() - aBAC.FirstParameter()) * k / 4.);
          }
          Extrema_ExtPElS anExt;
          switch (aGAS.GetType())
          {
            case GeomAbs_Plane:
              anExt.Perform(aP, aGAS.Plane(), Precision::Confusion());
              break;
            case GeomAbs_Cylinder:
              anExt.Perform(aP, aGAS.Cylinder(), Precision::Confusion());
              break;
            case GeomAbs_Cone:
              anExt.Perform(aP, aGAS.Cone(), Precision::Confusion());
              break;
            case GeomAbs_Sphere:
              anExt.Perform(aP, aGAS.Sphere(), Precision::Confusion());
              break;
            case GeomAbs_Torus:
              anExt.Perform(aP, aGAS.Torus(), Precision::Confusion());
              break;
            default:
              return true;
          }
          if (!anExt.IsDone() || anExt.NbExt() == 0)
          {
            return true;
          }
          for (int m = 1; m <= anExt.NbExt(); ++m)
          {
            if (anExt.SquareDistance(m) <= aReach * aReach)
            {
              return true;
            }
          }
        }
      }
    }
    return false;
  };
  // After a refusal that is asked only where the offset of a face beside a
  // removed face, a plane, lies wholly beyond that plane: each vertex of the
  // neighbour, moved by the offset along the neighbour's normal there, on
  // the far side of it. (On #613's part the retry cost 17 s on a refusal of
  // 13, twice, and made nothing.)
  auto aHasNeighbourBeyondACap = [&]() {
    NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
      aMEF;
    TopExp::MapShapesAndAncestors(aShapeAsked, TopAbs_EDGE, TopAbs_FACE, aMEF);
    for (int i = 1; i <= aRemovedAsked.Extent(); ++i)
    {
      const TopoDS_Face&  aCF = TopoDS::Face(aRemovedAsked(i));
      BRepAdaptor_Surface aCap(aCF);
      if (aCap.GetType() != GeomAbs_Plane)
      {
        continue;
      }
      const gp_Pln aPln = aCap.Plane();
      gp_Dir       aOut = aPln.Axis().Direction();
      if (!aPln.Direct())
      {
        aOut.Reverse();
      }
      if (aCF.Orientation() == TopAbs_REVERSED)
      {
        aOut.Reverse();
      }
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
      for (TopExp_Explorer anExpE(aCF, TopAbs_EDGE); anExpE.More(); anExpE.Next())
      {
        const NCollection_List<TopoDS_Shape>* aLF = aMEF.Seek(anExpE.Current());
        if (!aLF)
        {
          continue;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator itF(*aLF); itF.More(); itF.Next())
        {
          const TopoDS_Face& aNF = TopoDS::Face(itF.Value());
          if (aRemovedAsked.Contains(aNF) || !aSeen.Add(aNF))
          {
            continue;
          }
          const double*       aOwn  = aFaceOffsetsAsked.Seek(aNF);
          const double        anOff = aOwn ? *aOwn : anOffsetAsked;
          BRepAdaptor_Surface aSurf(aNF);
          bool                isBeyond = true;
          int                 aNbV     = 0;
          for (TopExp_Explorer anExpV(aNF, TopAbs_VERTEX); anExpV.More() && isBeyond;
               anExpV.Next())
          {
            const TopoDS_Vertex& aV = TopoDS::Vertex(anExpV.Current());
            gp_Pnt2d             aUV;
            try
            {
              aUV = BRep_Tool::Parameters(aV, aNF);
            }
            catch (Standard_Failure const&)
            {
              isBeyond = false;
              break;
            }
            gp_Pnt aP;
            gp_Vec aDu, aDv;
            aSurf.D1(aUV.X(), aUV.Y(), aP, aDu, aDv);
            gp_Vec aN = aDu.Crossed(aDv);
            if (aN.Magnitude() < gp::Resolution())
            {
              isBeyond = false;
              break;
            }
            aN.Normalize();
            if (aNF.Orientation() == TopAbs_REVERSED)
            {
              aN.Reverse();
            }
            const gp_Pnt aMoved = aP.Translated(aN * anOff);
            isBeyond = gp_Vec(aPln.Location(), aMoved).Dot(gp_Vec(aOut)) > 10. * myTol;
            ++aNbV;
          }
          if (isBeyond && aNbV > 0)
          {
            return true;
          }
        }
      }
    }
    return false;
  };
  // (the validity last: looked at for every answer, it cost the bench 4
  // percent)
  if (isManifoldAsked && aJoinAsked == GeomAbs_Arc && !aRemovedAsked.IsEmpty()
      && aHasFarRoundAtACap() && (myDone || aHasNeighbourBeyondACap())
      && !(myDone && BRepCheck_Analyzer(myOffsetShape).IsValid()))
  {
    const bool             wasMade   = myDone;
    const BRepOffset_Error aWasError = myError;
    {
      struct FarRoundsScope
      {
        FarRoundsScope()
        {
          theIsCuttingFarRounds = true;
          BRepOffset_Inter2d_EndsByDistance(true);
        }

        ~FarRoundsScope()
        {
          theIsCuttingFarRounds = false;
          BRepOffset_Inter2d_EndsByDistance(false);
        }
      } aScope;
      anAskAgain(isInterAsked, aJoinAsked);
    }
    if (!(myDone && BRepCheck_Analyzer(myOffsetShape).IsValid()))
    {
      if (wasMade)
      {
        anAskAgain(isInterAsked, aJoinAsked);
      }
      else
      {
        myDone  = false;
        myError = aWasError != BRepOffset_NoError ? aWasError : BRepOffset_UnknownError;
        myOffsetShape.Nullify();
      }
    }
  }
  auto isCovered = [&](const double theReach) {
    return IsCoveredByTubes(aShapeAsked, TopoDS::Face(aRemovedAsked(1)), anOffsetAsked, theReach);
  };
  // Refused, at fix level 5, where the tubes cover the one removed face
  // whole: asked once more for the hollow alone (MakeCoveredThickSolid).
  if (BRepOffset_FixLevel() >= 5 && isManifoldAsked && !myDone && aJoinAsked == GeomAbs_Arc
      && aRemovedAsked.Extent() == 1 && isCovered(1.))
  {
    const BRepOffset_Error aWasError = myError;
    {
      struct HollowScope
      {
        HollowScope() { theIsKeepingHollow = true; }

        ~HollowScope()
        {
          theIsKeepingHollow = false;
          theGluedOffsetShells.Nullify();
        }
      } aScope;
      anAskAgain(isInterAsked, aJoinAsked);
    }
    if (!(myDone && BRepCheck_Analyzer(myOffsetShape).IsValid()))
    {
      myDone  = false;
      myError = aWasError != BRepOffset_NoError ? aWasError : BRepOffset_UnknownError;
      myOffsetShape.Nullify();
    }
  }
  // Where the tubes round a removed face's edges cover it whole -- every
  // edge of it tangent to the face across, every point of it nearer than the
  // thickness to one of its edges -- the walls close over it, the hollow has
  // a shell of its own and the other shell is the part's skin, the removed
  // face whole. The loops may leave it a pit there, between the pieces of
  // the tubes that cut each other off (the box with all its edges filleted
  // 2, a corner removed 1.35: the hollow right, the skin 0.1523 short of the
  // part inward and 0.0153 over outward, at some corners and not at others).
  // From fix level 5 the skin is then the part's own shell.
  if (isManifoldAsked && myDone && aJoinAsked == GeomAbs_Arc && aRemovedAsked.Extent() == 1)
  {
    NCollection_Sequence<TopoDS_Shape> aShells;
    for (TopExp_Explorer anExp(myOffsetShape, TopAbs_SHELL); anExp.More(); anExp.Next())
    {
      aShells.Append(anExp.Current());
    }
    TopExp_Explorer aPartShells(aShapeAsked, TopAbs_SHELL);
    TopoDS_Shape    aPartShell;
    if (aPartShells.More())
    {
      aPartShell = aPartShells.Current();
      aPartShells.Next();
    }
    if (aShells.Length() == 2 && !aPartShell.IsNull() && !aPartShells.More())
    {
      // the shell with a face of the part in it, and the part's volume
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aPartFaces;
      for (TopExp_Explorer anExp(aShapeAsked, TopAbs_FACE); anExp.More(); anExp.Next())
      {
        aPartFaces.Add(anExp.Current());
      }
      int aSkin = 0;
      for (int i = 1; i <= 2; ++i)
      {
        for (TopExp_Explorer anExp(aShells(i), TopAbs_FACE); anExp.More(); anExp.Next())
        {
          if (aPartFaces.Contains(anExp.Current()))
          {
            aSkin = aSkin == 0 || aSkin == i ? i : -1;
            break;
          }
        }
      }
      if (aSkin > 0)
      {
        GProp_GProps aSkinV, aPartV;
        BRepGProp::VolumeProperties(aShells(aSkin), aSkinV);
        BRepGProp::VolumeProperties(aPartShell, aPartV);
        if (std::abs(std::abs(aSkinV.Mass()) - std::abs(aPartV.Mass()))
              > 1.e-7 * std::abs(aPartV.Mass())
            && isCovered(1. - 1.e-2))
        {
          TopoDS_Shape aNewSkin = aPartShell;
          if ((aSkinV.Mass() < 0.) != (aPartV.Mass() < 0.))
          {
            aNewSkin.Reverse();
          }
          BRep_Builder aBB;
          TopoDS_Solid aSolid;
          aBB.MakeSolid(aSolid);
          aBB.Add(aSolid, aNewSkin);
          aBB.Add(aSolid, aShells(3 - aSkin));
          if (BRepCheck_Analyzer(aSolid).IsValid())
          {
            myOffsetShape = aSolid;
          }
        }
      }
    }
  }
  if (isManifoldAsked && myDone && HasEdgeOnMoreThanTwoFaces(myOffsetShape))
  {
    myDone  = false;
    myError = BRepOffset_UnknownError;
  }
  // Nor one with a face's offset on the wrong side of it: the wall between
  // a face and its offset lies behind the offset, the face one thickness
  // back along the offset's normal. A cup turned of a wall 1.955 thick,
  // its bottom removed 1 inward: the offsets of the wall's two sides pass
  // each other, never meeting, and the ring between them under the rim came
  // out facing up -- valid, 2509.0262 for 2438.3, a slit in the wall counted
  // as material twice. The face lay one thickness in front of the ring.
  auto aIsThroughAWall = [&]() -> bool {
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResultFaces;
    TopExp::MapShapes(myOffsetShape, TopAbs_FACE, aResultFaces);
    occ::handle<IntTools_Context> aCtx      = new IntTools_Context();
    bool                          isFlipped = false;
    for (TopExp_Explorer anExp(myInitialShape, TopAbs_FACE); anExp.More() && !isFlipped;
         anExp.Next())
    {
      const TopoDS_Face& aF = TopoDS::Face(anExp.Current());
      if (aRemovedAsked.Contains(aF))
      {
        continue;
      }
      const double* aOwn = aFaceOffsetsAsked.Seek(aF);
      const double  aT   = std::abs(aOwn ? *aOwn : anOffsetAsked);
      if (aT < Precision::Confusion())
      {
        continue;
      }
      TopLoc_Location           aLoc;
      occ::handle<Geom_Surface> aS = BRep_Tool::Surface(aF, aLoc);
      if (aS.IsNull())
      {
        continue;
      }
      aS = occ::down_cast<Geom_Surface>(aS->Transformed(aLoc.Transformation()));
      const NCollection_List<TopoDS_Shape> aLIm = Generated(aF);
      GeomAPI_ProjectPointOnSurf           aOnF;
      bool                                 isOnF = false;
      for (NCollection_List<TopoDS_Shape>::Iterator it(aLIm); it.More() && !isFlipped; it.Next())
      {
        const int anIdx = aResultFaces.FindIndex(it.Value());
        if (anIdx == 0 || it.Value().IsSame(aF))
        {
          continue;
        }
        const TopoDS_Face& anIm = TopoDS::Face(aResultFaces(anIdx));
        try
        {
          gp_Pnt   aP;
          gp_Pnt2d aP2d;
          gp_Dir   aN;
          if (BOPTools_AlgoTools3D::PointInFace(anIm, aP, aP2d, aCtx) != 0)
          {
            continue;
          }
          // (no normal there: the image is not asked)
          if (!BOPTools_AlgoTools3D::GetNormalToSurface(BRep_Tool::Surface(anIm),
                                                        aP2d.X(),
                                                        aP2d.Y(),
                                                        aN))
          {
            continue;
          }
          // (the surface BRep_Tool gives of a face is where the face is:
          // its normal is not to be moved by the face's location again --
          // moved twice, the box with its upright and its bottom edges
          // rounded, turned half round, had its top "in front of its
          // offset" with an upright fillet removed 0.5 outward, and was
          // refused)
          gp_Vec aM(aN);
          if (anIm.Orientation() == TopAbs_REVERSED)
          {
            aM.Reverse();
          }
          // the face in front of its offset first: it is there in no
          // right answer, and the second projection is not made
          if (!isOnF)
          {
            double aU1 = 0., aU2 = 0., aV1 = 0., aV2 = 0.;
            aS->Bounds(aU1, aU2, aV1, aV2);
            aOnF.Init(aS, aU1, aU2, aV1, aV2);
            isOnF = true;
          }
          aOnF.Perform(aP.Translated(aT * aM));
          if (aOnF.NbPoints() == 0 || aOnF.LowerDistance() >= 1.e-3 * aT)
          {
            continue;
          }
          aOnF.Perform(aP.Translated(-aT * aM));
          isFlipped = aOnF.NbPoints() > 0 && aOnF.LowerDistance() > 0.5 * aT;
        }
        catch (Standard_Failure const&)
        {
        }
      }
    }
    return isFlipped
           || HasVertexInAWall(myOffsetShape,
                               myInitialShape,
                               aRemovedAsked,
                               aFaceOffsetsAsked,
                               anOffsetAsked);
  };
  // Such an answer is made again with every pair of faces intersected, not
  // only those across an edge (the caller's Intersection, which it did not
  // ask for): the offsets of two walls that pass each other share no edge,
  // and nothing else cuts one by the other. Taken where it is valid, has
  // no edge on more than two faces and is through no wall; refused
  // otherwise. The cup's bottom removed 0.95, 1 and 1.2 inward: 2388.3108,
  // 2433.3864 and 2527.0493, the wall solid and a pocket in the bottom.
  if (isManifoldAsked && myDone && !aRemovedAsked.IsEmpty() && aIsThroughAWall())
  {
    bool isMade = false;
    if (!isInterAsked)
    {
      anAskAgain(true, aJoinAsked);
      isMade = myDone && BRepCheck_Analyzer(myOffsetShape).IsValid()
               && !HasEdgeOnMoreThanTwoFaces(myOffsetShape) && !aIsThroughAWall();
    }
    if (!isMade)
    {
      myDone  = false;
      myError = BRepOffset_UnknownError;
    }
  }
  if (isManifoldAsked && myDone)
  {
    SettleEdgeTolerances(myOffsetShape, myInitialShape);
  }
}

//=======================================================================
// function : MakeThickSolidAsGiven
// purpose  : MakeThickSolid of the shape as it is given.
//=======================================================================
void BRepOffset_MakeOffset::MakeThickSolidAsGiven(const Message_ProgressRange& theRange)
{
  // What it is asked for, to be asked again.
  const TopoDS_Shape                                                  aShape  = myInitialShape;
  const double                                                        anOffset = myOffset;
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aRemoved = myOriginalFaces;
  const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> aFaceOffsets =
    myFaceOffset;
  const bool isLinearizationAllowed = myIsLinearizationAllowed;
  auto       aMake = [&](BRepOffset_MakeOffset& theMO, const Message_ProgressRange& theR) {
    ++theThickSolidDepth;
    try
    {
      theMO.MakeThickSolidOrRunaway(theR);
    }
    catch (Standard_Failure const&)
    {
      --theThickSolidDepth;
      throw;
    }
    --theThickSolidDepth;
    if (theMO.myDone
        && (IsRunaway(theMO.myInitialShape, theMO.myOffsetShape, theMO.myOffset)
            || (!aRemoved.IsEmpty() && IsInsideOut(theMO.myOffsetShape))
            || HoldsItsShape(theMO.myInitialShape,
                             theMO.myOffsetShape,
                             theMO.myOffset,
                             aRemoved)))
    {
      theMO.myDone  = false;
      theMO.myError = BRepOffset_UnknownError;
      theMO.myOffsetShape.Nullify();
    }
  };
  const bool               isInter    = myInter;
  bool                     isAllPairs = false;
  const GeomAbs_JoinType   aJoinAsked = myJoin;
  GeomAbs_JoinType         aJoin      = myJoin;
  auto aSetUp = [&](BRepOffset_MakeOffset& theMO) {
    theMO.Initialize(aShape,
                     anOffset,
                     myTol,
                     myMode,
                     isInter || isAllPairs,
                     mySelfInter,
                     aJoin,
                     myThickening,
                     myRemoveIntEdges);
    theMO.AllowLinearization(isLinearizationAllowed);
    for (int i = 1; i <= aRemoved.Extent(); ++i)
    {
      theMO.AddFace(TopoDS::Face(aRemoved(i)));
    }
    for (NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>::Iterator anIt(
           aFaceOffsets);
         anIt.More();
         anIt.Next())
    {
      theMO.SetOffsetOnFace(TopoDS::Face(anIt.Key()), anIt.Value());
    }
  };

  // The thick solid with every pair of faces intersected, either way of the
  // loops: an answer is taken where it is sound, opens through the faces
  // removed and weighs no more than a skin can.
  auto aMakeAllPairs = [&](BRepOffset_MakeOffset& theMO) {
    bool isMade = false;
    isAllPairs  = true;
    for (int aWay = 0; aWay < 2 && !isMade; ++aWay)
    {
      std::unique_ptr<BRepAlgo_LoopByOrientation> aByOrientation;
      if (aWay == 1)
      {
        aByOrientation.reset(new BRepAlgo_LoopByOrientation);
      }
      aSetUp(theMO);
      try
      {
        aMake(theMO, Message_ProgressRange());
      }
      catch (Standard_Failure const&)
      {
        theMO.myDone = false;
      }
      // (From fix level 5 a solid that opens nowhere is an answer too: the
      // walls closed over the whole of a removed face narrower than twice
      // the thickness, the part hollow with no way in. And one as heavy as
      // twice a skin: where the part is thinner than twice the thickness
      // the walls of its two sides fill it, and it stays solid there, up to
      // twice a wall thick -- the cup of a wall 1.9 thick, its floor or its
      // bottom removed 1.2 inward, is the cup whole but for a pocket, 2513.7533
      // and 2527.0493 of 2824.2918, where half the thickness times the area
      // is less. What is through a wall is refused after this, as any answer.)
      isMade = theMO.myDone && IsSoundSolid(theMO.myOffsetShape)
               && (BRepOffset_FixLevel() >= 5 || !OpensNowhere(theMO.myOffsetShape, aRemoved))
               && IsNoHeavierThanASkin(theMO.myOffsetShape,
                                       BRepOffset_FixLevel() >= 5 ? 2. * anOffset : anOffset);
      if (isMade && aWay == 1)
      {
        theMO.JoinEdgePieces();
      }
    }
    isAllPairs    = false;
    theMO.myInter = isInter;
    if (!isMade)
    {
      theMO.myDone = false;
    }
    return isMade;
  };

  const bool isOutermost = theThickSolidDepth == 0;
  if (isOutermost)
  {
    theHasNearTangentCapEdge    = false;
    theHasTubesThroughEachOther = false;
    theHasTangentCapEdge        = false;
    BRepOffset_Tool::HasNearSectionEnd(true);
  }
  // An exception out of the computation is a refusal, as an error it sets
  // is: nothing was made. Thrown on, it left the caller with a message of
  // some curve or surface evaluated where it is not, and the other way
  // below untried. (#613's part, a flat of its roof or a blend removed
  // with the Intersection join: a pcurve trimmed to no range in
  // TrimEdge's SameParameter, an offset surface with no normal where a
  // vertex's tolerance is read, a curve on a surface evaluated outside it
  // in the edges' intersection.) An inner computation's goes on to the
  // outermost, which makes the refusal.
  try
  {
    aMake(*this, theRange);
  }
  catch (Standard_Failure const&)
  {
    if (!isOutermost)
    {
      throw;
    }
    myDone  = false;
    myError = BRepOffset_UnknownError;
    myOffsetShape.Nullify();
  }

  // The Intersection join with no valid answer, where the Arc join's is the
  // same solid: no edge between two faces that stay would have a tube (none
  // concave inward, none convex outward) and no removed face is tangent to
  // a face beside it, so that the two joins differ nowhere -- the offsets
  // of the faces cut each other and reach the removed faces alike. A box
  // with every edge chamfered, a face removed inward with the Intersection
  // join, was invalid or refused where the Arc join is right. The Arc
  // join's answer, then: made on another object first, so that this one
  // keeps what it has where there is none.
  if (isOutermost && !myThickening && !aRemoved.IsEmpty() && aJoinAsked == GeomAbs_Intersection
      && !(myDone && BRepCheck_Analyzer(myOffsetShape).IsValid()) && myAnalyse.IsDone())
  {
    const ChFiDS_TypeOfConcavity aTubeType = anOffset < 0. ? ChFiDS_Concave : ChFiDS_Convex;
    bool                         isSame    = true;
    NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
      anEF;
    TopExp::MapShapesAndAncestors(aShape, TopAbs_EDGE, TopAbs_FACE, anEF);
    for (int i = 1; i <= anEF.Extent() && isSame; ++i)
    {
      const TopoDS_Edge& anE = TopoDS::Edge(anEF.FindKey(i));
      if (BRep_Tool::Degenerated(anE) || anEF(i).Extent() != 2)
      {
        continue;
      }
      const TopoDS_Face& aF1  = TopoDS::Face(anEF(i).First());
      const TopoDS_Face& aF2  = TopoDS::Face(anEF(i).Last());
      const bool         isR1 = aRemoved.Contains(aF1), isR2 = aRemoved.Contains(aF2);
      if (isR1 && isR2)
      {
        continue;
      }
      if (isR1 || isR2)
      {
        isSame = !ChFi3d::IsTangentFaces(anE, aF1, aF2, THE_CAP_TANGENT_ANGLE, GeomAbs_G1);
        continue;
      }
      if (!myAnalyse.HasAncestor(anE))
      {
        isSame = false;
        continue;
      }
      const NCollection_List<BRepOffset_Interval>& aLT = myAnalyse.Type(anE);
      for (NCollection_List<BRepOffset_Interval>::Iterator itT(aLT); itT.More() && isSame;
           itT.Next())
      {
        const ChFiDS_TypeOfConcavity aType = itT.Value().Type();
        isSame = aType != aTubeType
                 && (aType == ChFiDS_Convex || aType == ChFiDS_Concave
                     || aType == ChFiDS_Tangential);
      }
    }
    if (isSame)
    {
      aJoin = GeomAbs_Arc;
      BRepOffset_MakeOffset aTry;
      aSetUp(aTry);
      bool hasArc = false;
      try
      {
        aMake(aTry, Message_ProgressRange());
        hasArc = aTry.myDone && BRepCheck_Analyzer(aTry.myOffsetShape).IsValid();
      }
      catch (Standard_Failure const&)
      {
      }
      if (hasArc)
      {
        aSetUp(*this);
        try
        {
          aMake(*this, Message_ProgressRange());
        }
        catch (Standard_Failure const&)
        {
          myDone = false;
        }
        myJoin = aJoinAsked;
        if (myDone && BRepCheck_Analyzer(myOffsetShape).IsValid())
        {
          return;
        }
        myDone  = false;
        myError = BRepOffset_UnknownError;
        myOffsetShape.Nullify();
      }
      else if (!isInter && IsPolyhedron(aShape))
      {
        // or the Arc join's answer with every pair of faces intersected,
        // which is how it makes a chamfered box (below)
        BRepOffset_MakeOffset aTryPairs;
        if (aMakeAllPairs(aTryPairs))
        {
          const bool isMade = aMakeAllPairs(*this);
          myJoin            = aJoinAsked;
          if (isMade)
          {
            return;
          }
          myError = BRepOffset_UnknownError;
          myOffsetShape.Nullify();
        }
      }
      aJoin = aJoinAsked;
    }
  }

  // No valid answer: once more with the loops' wires taken by the way their
  // edges run (BRepAlgo_LoopByOrientation). The loops keep every piece of
  // an edge and choose among the regions the pieces bound by what they
  // share, which cannot tell a pocket from the strip where the offsets of
  // two walls have passed each other: a plate with two holes nearer each
  // other than twice the thickness, or one nearer the outline, a face
  // removed inward, was refused or came out invalid, every one of them.
  // What had a valid answer keeps it: nothing is made here that was made
  // before.
  if (!isOutermost || myThickening || aRemoved.IsEmpty())
  {
    return;
  }
  const bool wasDone = myDone;
  if (wasDone && BRepCheck_Analyzer(myOffsetShape).IsValid())
  {
    return;
  }
  const BRepOffset_Error anError = myError;
  bool                   isInvalidKept = false;
  {
    BRepAlgo_LoopByOrientation aByOrientation;
    if (wasDone)
    {
      // An answer, though invalid: it stays unless the other way has a valid
      // one.
      BRepOffset_MakeOffset aTry;
      aSetUp(aTry);
      bool hasOther = false;
      try
      {
        aMake(aTry, Message_ProgressRange());
        hasOther = aTry.myDone && IsSoundSolid(aTry.myOffsetShape);
      }
      catch (Standard_Failure const&)
      {
      }
      if (!hasOther)
      {
        // It stays, but for one that opens nowhere, from level 4: invalid, and
        // not a thick solid of the faces removed either. #613's part, a blend
        // of its roof removed inward: of the offsets only the bottom's and
        // the cylinder's were made, and the cone's with the crease alone for
        // its bounds, a face of no area that closed the two into a void --
        // the blend back whole, 21192 for a wall of some 3400. Below level 4,
        // the crease not cut, a result of 24 faces too weighs no less than
        // the part and is refused for that (MakeThickSolidOrRunaway).
        if (BRepOffset_FixLevel() >= 4 && OpensNowhere(myOffsetShape, aRemoved))
        {
          myDone  = false;
          myError = BRepOffset_UnknownError;
          myOffsetShape.Nullify();
          return;
        }
        isInvalidKept = true;
      }
    }
    if (!isInvalidKept)
    {
      aSetUp(*this);
      try
      {
        aMake(*this, Message_ProgressRange());
      }
      catch (Standard_Failure const&)
      {
        myDone = false;
      }
      // The answer of this way is taken where it is sound, and no other: it
      // is one nothing asked to see before.
      if (myDone && !IsSoundSolid(myOffsetShape))
      {
        myDone  = false;
        myError = BRepOffset_UnknownError;
        myOffsetShape.Nullify();
      }
      if (!myDone && !wasDone && anError != BRepOffset_NoError)
      {
        // refused both ways: for the reason it was refused first
        myError = anError;
      }
      if (myDone)
      {
        JoinEdgePieces();
      }
    }
  }
  if (isInvalidKept)
  {
    // The invalid answer stays, unless every face of the shape is a plane
    // and the thick solid with every pair of faces intersected (below) is an
    // answer: made on another first, so that this one keeps what it has
    // where it is none. The box with all its edges chamfered, a face removed
    // inward with the Intersection join: invalid, 4730.3015 for 844.9916.
    if (!isInter && IsPolyhedron(aShape))
    {
      BRepOffset_MakeOffset aTry;
      if (aMakeAllPairs(aTry) && !aMakeAllPairs(*this))
      {
        myError = BRepOffset_UnknownError;
        myOffsetShape.Nullify();
      }
    }
    return;
  }
  if (myDone || wasDone)
  {
    return;
  }
  if (theHasNearTangentCapEdge || theHasTubesThroughEachOther
      || BRepOffset_Tool::HasNearSectionEnd(false))
  {
    // Refused both ways, and a removed face has an edge along which its
    // neighbour is nearly tangent to it: past what the analysis takes for
    // tangent, so that the neighbour's offset was carried on to the removed
    // face's surface, which it reaches far off or never. Once more with such
    // edges closed by a tube, as the tangent ones are; either way of the
    // loops, and a sound answer only. #613's part: its long blends meet the
    // corner blends 0.9 deg off, tangent by the tolerance at a thickness of
    // 0.5 and not at 1; its cylinder meets the cone 1.5 deg off, and the
    // cone's offset carried down never comes to the cylinder's surface.
    // What had an answer keeps it: this is tried after a refusal only.
    // And with a section of two faces ending near a vertex both have put on
    // that vertex from further off (BRepOffset_Tool::SetWideSectionSnap).
    // And with two tubes of one removed face that pass through each other
    // cut by each other (theTubePairs): a blend narrower than twice the
    // thickness, which the two rims close over where it is -- #613's long
    // blends, 3.21 wide at their ends and 1.75 in the middle, at 1.
    struct WideScope
    {
      WideScope()
      {
        theIsCapTangentWide = true;
        BRepOffset_Tool::SetWideSectionSnap(true);
      }

      ~WideScope()
      {
        theTubePairs.Clear();
        theIsCapTangentWide = false;
        BRepOffset_Tool::SetWideSectionSnap(false);
      }
    } aWide;
    for (int aWay = 0; aWay < 2 && !myDone; ++aWay)
    {
      std::unique_ptr<BRepAlgo_LoopByOrientation> aByOrientation;
      if (aWay == 1)
      {
        aByOrientation.reset(new BRepAlgo_LoopByOrientation);
      }
      aSetUp(*this);
      theHasCutTubePair = false;
      try
      {
        aMake(*this, Message_ProgressRange());
      }
      catch (Standard_Failure const&)
      {
        myDone = false;
      }
      if (myDone && !IsSoundSolid(myOffsetShape))
      {
        myDone = false;
      }
      // Nor is it an answer where, with two tubes cut by each other, the
      // solid opens through none of the faces removed: one narrower all
      // along than twice the thickness, the rims closed over the whole of
      // it and the part hollow with no way in (#613's blends up to the
      // ridge, 1.8 wide, at 1). Refused, as it was.
      if (myDone && theHasCutTubePair && BRepOffset_FixLevel() < 5
          && OpensNowhere(myOffsetShape, aRemoved))
      {
        myDone = false;
      }
      // Nor, with two tubes cut by each other, a solid heavier than a skin
      // can be: the tube's top removed inward by more than its fillets'
      // radius, each of the two tubes cut by the other and by the wall
      // beyond its fillet, the first way of the loops took of each the two
      // pieces at its ends for the one between -- the part whole but for a
      // groove along the top, a valid solid of 2390.0910 where the part is
      // 2391.1690. The other way is tried then. From fix level 5.
      if (myDone && theHasCutTubePair && BRepOffset_FixLevel() >= 5
          && !IsNoHeavierThanASkin(myOffsetShape, anOffset))
      {
        myDone = false;
      }
      if (myDone && aWay == 1)
      {
        JoinEdgePieces();
      }
    }
  }
  // Refused still, and every face of the shape a plane: once more with every
  // pair of faces intersected, not only those across an edge (the caller's
  // Intersection, which it did not ask for). At a corner of a removed face
  // where three faces that stay meet, the offsets of two of them that share
  // only that vertex cut each other, and nothing else intersects them: a
  // box with its top edges chamfered, a side removed inward, was refused,
  // and so was every face of the box with all its edges chamfered. Either
  // way of the loops; an answer is taken where it is sound, opens through
  // the faces removed and weighs no more than a skin can. Of planes only:
  // tried on any shape, three of #613's blends at 1 came back sound solids
  // of 43667, the part being 21192.
  if (!myDone && !isInter
      && (IsPolyhedron(aShape)
          || (BRepOffset_FixLevel() >= 5 && aJoinAsked == GeomAbs_Arc
              && IsOfElementarySurfaces(aShape))))
  {
    aMakeAllPairs(*this);
  }
  // Refused still, with the Arc join, and a removed face is tangent to a
  // neighbour along an edge: once more without the tube round that edge, the
  // neighbour's offset carried on to the removed face's surface as at any
  // other edge (theIsCapTangentFlush). A fillet removed that mitres with the
  // fillets beside it: at the vertex where the mitre fades out the tube ends,
  // the next fillet's offset carried on to the removed one begins, and the
  // two only touch -- while the offset of the flat the fillet rounds, carried
  // on, comes to the fillet's surface inward (not outward: it runs away from
  // it) and closes the rim with the next fillet's. The wall is then as thick
  // as the offset or thicker beside that edge, cut off flush by the removed
  // face's surface. With every pair of faces intersected, on the shapes that
  // is tried on above: the box with its four top edges filleted, a fillet
  // removed inward, is made so and not otherwise -- the two ways of the
  // loops without it made nothing of what this makes, and cost #613's part
  // 8 s on a refusal of 14. From fix level 5.
  //
  // Not where the tubes cover the one removed face whole: there is no rim to
  // cut the wall off flush at, the walls close over the face, and this
  // attempt's hollow, closed by the neighbours' offsets carried on, is short
  // of the one the tubes bound (the box with its uprights filleted 5 and its
  // bottom edges 2, a bottom corner fillet removed, 1.6 inward: 0.0975 of
  // 11516.6 counted as wall, up to 1.68 from every face that stays -- at one
  // corner, where this attempt happened to be made, and not at its mirror).
  // Left refused here, the hollow is taken out by itself after
  // (MakeCoveredThickSolid).
  // Nor where they all but cover it, to 1.05 of the thickness: the same
  // hollow there, the same box at 1.52, 5780.3954 at two corners where the
  // other two have a pit left in the skin and 5780.2083, on the line of the
  // values before; left refused.
  if (!myDone && !isInter && BRepOffset_FixLevel() >= 5 && aJoinAsked == GeomAbs_Arc
      && theHasTangentCapEdge && IsOfElementarySurfaces(aShape)
      && !(aRemoved.Extent() == 1
           && IsCoveredByTubes(aShape, TopoDS::Face(aRemoved(1)), anOffset, 1.05)))
  {
    struct FlushScope
    {
      FlushScope() { theIsCapTangentFlush = true; }

      ~FlushScope() { theIsCapTangentFlush = false; }
    } aFlush;
    aMakeAllPairs(*this);
  }
  if (!myDone)
  {
    myError = anError != BRepOffset_NoError ? anError : BRepOffset_UnknownError;
    myOffsetShape.Nullify();
  }
}

//=======================================================================
// function : JoinEdgePieces
// purpose  : The second way keeps every piece of an edge and chooses among
//            them by the way they run. An edge that the offset of a wall
//            crossed, where that wall's offset has passed another's and is
//            thrown away, stays in the result in the pieces the crossing
//            cut it in: one curve, two edges, a vertex between them that
//            nothing else comes to. #360's plate, 4 inward, came out with
//            642 edges and 496 vertices for the 438 and 292 the first way
//            makes where it can (and upstream) -- the same 152 faces, the
//            same volume -- and a sketch in the issue's file that held one
//            of those edges, 17.5 long, found it in three.
//            Pieces are joined where a vertex of the result has just two
//            edges, they lie on one curve (the same curve, by its handle)
//            and on the same pcurves in the same faces, and their ranges
//            meet there; a run of them becomes one edge. Not at a vertex
//            of the input, nor round a closed run, nor a seam. The faces
//            holding them are made again with the edge whole, and the
//            images say so: what an edge or a face of the input became is
//            asked of them (Generated, Modified).
//=======================================================================
void BRepOffset_MakeOffset::JoinEdgePieces()
{
  if (myOffsetShape.IsNull())
  {
    return;
  }
  typedef NCollection_IndexedDataMap<TopoDS_Shape,
                                     NCollection_List<TopoDS_Shape>,
                                     TopTools_ShapeMapHasher>
                                                                Ancestors;
  typedef NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> ShapeMap;
  Ancestors aVE, anEF;
  TopExp::MapShapesAndAncestors(myOffsetShape, TopAbs_VERTEX, TopAbs_EDGE, aVE);
  TopExp::MapShapesAndAncestors(myOffsetShape, TopAbs_EDGE, TopAbs_FACE, anEF);
  ShapeMap anInputV;
  for (TopExp_Explorer anExp(myInitialShape, TopAbs_VERTEX); anExp.More(); anExp.Next())
  {
    anInputV.Add(anExp.Current());
  }
  // The faces of an edge, each once.
  auto aFacesOf = [&](const TopoDS_Shape& theE, NCollection_List<TopoDS_Shape>& theFaces) {
    ShapeMap aSeen;
    if (const NCollection_List<TopoDS_Shape>* aLF = anEF.Seek(theE))
    {
      for (NCollection_List<TopoDS_Shape>::Iterator it(*aLF); it.More(); it.Next())
      {
        if (aSeen.Add(it.Value()))
        {
          theFaces.Append(it.Value());
        }
      }
    }
  };
  // Whether a pcurve is another over a range: defined there, and the same
  // points at its ends and its middle. A piece may carry a pcurve of its
  // own on one of its faces, a copy made when it was cut.
  auto isSamePCurve = [](const occ::handle<Geom2d_Curve>& theOver,
                         const occ::handle<Geom2d_Curve>& theOther,
                         const double                     theF,
                         const double                     theL) {
    if (theOver->FirstParameter() > theF + Precision::PConfusion()
        || theOver->LastParameter() < theL - Precision::PConfusion())
    {
      return false;
    }
    for (int k = 0; k <= 2; ++k)
    {
      const double aT = theF + (theL - theF) * k / 2.;
      if (theOver->Value(aT).Distance(theOther->Value(aT)) > Precision::PConfusion())
      {
        return false;
      }
    }
    return true;
  };
  // Whether two edges are pieces of one: one curve, the same pcurves in the
  // same faces, none of them closed there.
  auto isOneEdge = [&](const TopoDS_Edge& theE1, const TopoDS_Edge& theE2) {
    if (BRep_Tool::Degenerated(theE1) || BRep_Tool::Degenerated(theE2))
    {
      return false;
    }
    TopLoc_Location               aL1, aL2;
    double                        aF, aL;
    const occ::handle<Geom_Curve> aC1 = BRep_Tool::Curve(theE1, aL1, aF, aL);
    const occ::handle<Geom_Curve> aC2 = BRep_Tool::Curve(theE2, aL2, aF, aL);
    if (aC1.IsNull() || aC1 != aC2 || aL1 != aL2)
    {
      return false;
    }
    NCollection_List<TopoDS_Shape> aF1, aF2;
    aFacesOf(theE1, aF1);
    aFacesOf(theE2, aF2);
    if (aF1.IsEmpty() || aF1.Extent() != aF2.Extent())
    {
      return false;
    }
    for (NCollection_List<TopoDS_Shape>::Iterator it(aF1); it.More(); it.Next())
    {
      const TopoDS_Face& aFace   = TopoDS::Face(it.Value());
      bool               isOther = false;
      for (NCollection_List<TopoDS_Shape>::Iterator it2(aF2); it2.More() && !isOther; it2.Next())
      {
        isOther = it2.Value().IsSame(aFace);
      }
      if (!isOther || BRep_Tool::IsClosed(theE1, aFace) || BRep_Tool::IsClosed(theE2, aFace))
      {
        return false;
      }
      double                          aPF1, aPL1, aPF2, aPL2;
      const occ::handle<Geom2d_Curve> aP1 = BRep_Tool::CurveOnSurface(theE1, aFace, aPF1, aPL1);
      const occ::handle<Geom2d_Curve> aP2 = BRep_Tool::CurveOnSurface(theE2, aFace, aPF2, aPL2);
      if (aP1.IsNull() || aP2.IsNull()
          || (aP1 != aP2 && !isSamePCurve(aP1, aP2, aPF2, aPL2)
              && !isSamePCurve(aP2, aP1, aPF1, aPL1)))
      {
        return false;
      }
    }
    return true;
  };
  // The vertices pieces are joined at, and each piece's two neighbours.
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aNext, aPrev;
  for (int i = 1; i <= aVE.Extent(); ++i)
  {
    const TopoDS_Shape& aV = aVE.FindKey(i);
    if (anInputV.Contains(aV))
    {
      continue;
    }
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
    for (NCollection_List<TopoDS_Shape>::Iterator it(aVE(i)); it.More(); it.Next())
    {
      anEdges.Add(it.Value());
    }
    if (anEdges.Extent() != 2)
    {
      continue;
    }
    TopoDS_Edge aE1 = TopoDS::Edge(anEdges(1).Oriented(TopAbs_FORWARD));
    TopoDS_Edge aE2 = TopoDS::Edge(anEdges(2).Oriented(TopAbs_FORWARD));
    if (!isOneEdge(aE1, aE2))
    {
      continue;
    }
    // the vertex ends one and starts the other, where their ranges meet
    TopoDS_Vertex aV11, aV12, aV21, aV22;
    TopExp::Vertices(aE1, aV11, aV12);
    TopExp::Vertices(aE2, aV21, aV22);
    if (aV11.IsSame(aV) && aV22.IsSame(aV) && !aV12.IsSame(aV) && !aV21.IsSame(aV))
    {
      std::swap(aE1, aE2);
    }
    else if (!(aV12.IsSame(aV) && aV21.IsSame(aV) && !aV11.IsSame(aV) && !aV22.IsSame(aV)))
    {
      continue;
    }
    double aF1, aL1, aF2, aL2;
    BRep_Tool::Range(aE1, aF1, aL1);
    BRep_Tool::Range(aE2, aF2, aL2);
    if (std::abs(aL1 - aF2) > Precision::PConfusion() || aNext.IsBound(aE1) || aPrev.IsBound(aE2))
    {
      continue;
    }
    aNext.Bind(aE1, aE2);
    aPrev.Bind(aE2, aE1);
  }
  if (aNext.IsEmpty())
  {
    return;
  }
  // The runs, each from the piece nothing comes before; a closed run has
  // none and stays.
  BRep_Builder                                                             aBB;
  BRepTools_ReShape                                                        aReShape;
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aJoined;
  NCollection_List<TopoDS_Shape>                                           aFirsts;
  for (NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator it(aNext);
       it.More();
       it.Next())
  {
    if (!aPrev.IsBound(it.Key()))
    {
      aFirsts.Append(it.Key());
    }
  }
  for (NCollection_List<TopoDS_Shape>::Iterator itF(aFirsts); itF.More(); itF.Next())
  {
    const TopoDS_Edge              aFirst = TopoDS::Edge(itF.Value());
    NCollection_List<TopoDS_Shape> aRun;
    TopoDS_Edge                    aLast = aFirst;
    double                         aTol  = 0.;
    for (TopoDS_Shape aE = aFirst;; aE = aNext(aE))
    {
      aRun.Append(aE);
      aLast = TopoDS::Edge(aE);
      aTol  = std::max(aTol, BRep_Tool::Tolerance(aLast));
      if (!aNext.IsBound(aE))
      {
        break;
      }
    }
    TopLoc_Location               aLoc;
    double                        aF, aL, aDummy;
    const occ::handle<Geom_Curve> aC = BRep_Tool::Curve(aFirst, aLoc, aF, aDummy);
    BRep_Tool::Range(aLast, aDummy, aL);
    TopoDS_Vertex aV1, aV2, aSkip;
    TopExp::Vertices(aFirst, aV1, aSkip);
    TopExp::Vertices(aLast, aSkip, aV2);
    // On each face, a pcurve of the run's that is defined over all of it.
    NCollection_List<TopoDS_Shape> aFaces;
    aFacesOf(aFirst, aFaces);
    NCollection_List<occ::handle<Geom2d_Curve>> aPCurves;
    for (NCollection_List<TopoDS_Shape>::Iterator it(aFaces); it.More(); it.Next())
    {
      const TopoDS_Face&        aFace = TopoDS::Face(it.Value());
      occ::handle<Geom2d_Curve> aWhole;
      for (NCollection_List<TopoDS_Shape>::Iterator itR(aRun); itR.More() && aWhole.IsNull();
           itR.Next())
      {
        double                          aPF, aPL;
        const occ::handle<Geom2d_Curve> aPC =
          BRep_Tool::CurveOnSurface(TopoDS::Edge(itR.Value()), aFace, aPF, aPL);
        if (!aPC.IsNull() && aPC->FirstParameter() <= aF + Precision::PConfusion()
            && aPC->LastParameter() >= aL - Precision::PConfusion())
        {
          aWhole = aPC;
        }
      }
      if (aWhole.IsNull())
      {
        break;
      }
      aPCurves.Append(aWhole);
    }
    if (aPCurves.Extent() != aFaces.Extent())
    {
      continue;
    }
    TopoDS_Edge aNew;
    aBB.MakeEdge(aNew, aC, aLoc, aTol);
    NCollection_List<occ::handle<Geom2d_Curve>>::Iterator itPC(aPCurves);
    for (NCollection_List<TopoDS_Shape>::Iterator it(aFaces); it.More(); it.Next(), itPC.Next())
    {
      aBB.UpdateEdge(aNew, itPC.Value(), TopoDS::Face(it.Value()), aTol);
    }
    aBB.Range(aNew, aF, aL);
    aBB.Add(aNew, aV1.Oriented(TopAbs_FORWARD));
    aBB.Add(aNew, aV2.Oriented(TopAbs_REVERSED));
    aBB.SameRange(aNew, BRep_Tool::SameRange(aFirst));
    aBB.SameParameter(aNew, BRep_Tool::SameParameter(aFirst));
    for (NCollection_List<TopoDS_Shape>::Iterator it(aRun); it.More(); it.Next())
    {
      aJoined.Bind(it.Value(), aNew);
      if (it.Value().IsSame(aFirst))
      {
        aReShape.Replace(aFirst, aNew);
      }
      else
      {
        aReShape.Remove(it.Value());
      }
    }
  }
  if (aJoined.IsEmpty())
  {
    return;
  }
  const TopoDS_Shape aNewShape = aReShape.Apply(myOffsetShape);
  int                aNbOld = 0, aNbNew = 0;
  for (TopExp_Explorer anExp(myOffsetShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    ++aNbOld;
  }
  for (TopExp_Explorer anExp(aNewShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    ++aNbNew;
  }
  if (aNewShape.IsNull() || aNbOld != aNbNew || !BRepCheck_Analyzer(aNewShape).IsValid())
  {
    SHOW_TOPO_SHAPE(aNewShape, "JoinEdgePiecesRefused");
    return;
  }

  // The images: a face made again is its old one's image; a run's first
  // piece that an image knows becomes the joined edge, its others go.
  const occ::handle<BRepTools_History> aHistory = aReShape.History();
  BRepAlgo_Image*                      anImages[3] = {&myInitOffsetFace,
                                                      &myInitOffsetEdge,
                                                      &myImageOffset};
  for (BRepAlgo_Image* anImage : anImages)
  {
    ShapeMap aRoots;
    for (NCollection_List<TopoDS_Shape>::Iterator it(anImage->Roots()); it.More(); it.Next())
    {
      aRoots.Add(it.Value());
    }
    for (TopExp_Explorer anExp(myOffsetShape, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      const TopoDS_Shape& aFace = anExp.Current();
      if (anImage->HasImage(aFace) || !(anImage->IsImage(aFace) || aRoots.Contains(aFace)))
      {
        continue;
      }
      const NCollection_List<TopoDS_Shape>& aMod = aHistory->Modified(aFace);
      if (aMod.Extent() == 1 && !aMod.First().IsSame(aFace))
      {
        anImage->Bind(aFace, aMod.First().Oriented(aFace.Orientation()));
      }
    }
    ShapeMap aBound;
    for (NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator it(
           aJoined);
         it.More();
         it.Next())
    {
      const TopoDS_Shape& aPiece = it.Key();
      if (anImage->HasImage(aPiece) || !(anImage->IsImage(aPiece) || aRoots.Contains(aPiece)))
      {
        continue;
      }
      if (aBound.Add(it.Value()))
      {
        anImage->Bind(aPiece, it.Value().Oriented(aPiece.Orientation()));
      }
      else if (anImage->IsImage(aPiece))
      {
        anImage->Remove(aPiece);
      }
    }
  }
  myOffsetShape = aNewShape;
  myResMap.Clear();
}

//=================================================================================================

void BRepOffset_MakeOffset::MakeThickSolidOrRunaway(const Message_ProgressRange& theRange)
{
  // Every face removed: no face stays to be thickened, and there is no
  // answer. A sphere with its face removed came back as the sphere itself,
  // "valid" and unhollowed (a torus was refused, further down).
  if (!myOriginalFaces.IsEmpty() && !myThickening)
  {
    bool isAnyLeft = false;
    for (TopExp_Explorer anExp(myInitialShape, TopAbs_FACE); anExp.More() && !isAnyLeft;
         anExp.Next())
    {
      isAnyLeft = !myOriginalFaces.Contains(anExp.Current());
    }
    if (!isAnyLeft)
    {
      myDone  = false;
      myError = BRepOffset_UnknownError;
      myOffsetShape.Nullify();
      return;
    }
  }

  if (MakeThickSolidOfSplit(theRange) || MakeThickSolidByPieces(theRange))
  {
    return;
  }

  //--------------------------------------------------------------
  // Construction of shell parallel to shell (initial without cap).
  //--------------------------------------------------------------
  theGluedOffsetShells.Nullify();
  MakeOffsetShape(theRange);
  if (theIsKeepingHollow)
  {
    // the hollow alone, of the offset's faces as they were glued
    const TopoDS_Shape aGlued = theGluedOffsetShells;
    theGluedOffsetShells.Nullify();
    TopoDS_Shape aCovered;
    if (MakeCoveredThickSolid(myShape, myFaces, myImageOffset, aGlued, myOffset, aCovered))
    {
      // (the tolerances as MakeOffsetShape settles them after the shells:
      // the glued faces were kept from before that, and two of them were
      // invalid as they stood -- the stadium's fillet removed 1.4 outward)
      TopoDS_Shape aNoShape;
      UpdateTolerance(aCovered, myFaces, aNoShape);
      BRepLib::UpdateTolerances(aCovered);
      myOffsetShape = aCovered;
      SHOW_TOPO_SHAPE(myOffsetShape, "ThickGlued");
      myError       = BRepOffset_NoError;
      myDone        = true;
      return;
    }
  }

  if (!myDone)
  {
    // Save return code and myDone state.
    return;
  }

  //--------------------------------------------------------------------
  // Construction of a solid with the initial shell, parallel shell
  // limited by caps.
  //--------------------------------------------------------------------
  bool isOriented = false;
  TopoDS_Shape aSealed;
  if (MakeSealedThickSolid(myShape, myFaces, myImageOffset, myOffsetShape, myOffset, aSealed))
  {
    myOffsetShape = aSealed;
    myDone        = true;
    return;
  }
  if (!myFaces.IsEmpty())
  {
    TopoDS_Solid    Res;
    TopExp_Explorer exp;
    BRep_Builder    B;
    int             NbF = myFaces.Extent();

    B.MakeSolid(Res);

    BRepTools_Quilt Glue;
    for (exp.Init(myShape, TopAbs_FACE); exp.More(); exp.Next())
    {
      NbF++;
      TopoDS_Shape F = exp.Current();
      // A face that was made planar (IsPlanar) was rebuilt under its plane.
      const TopoDS_Shape* aPlanface = myFacePlanfaceMap.Seek(F);
      const TopoDS_Shape& aKey      = aPlanface ? *aPlanface : F;
      if (myImageOffset.HasImage(aKey))
      {
        F = myImageOffset.Image(aKey).First();
      }
      Glue.Add(F);
    }
    bool YaResult = false;
    if (!myOffsetShape.IsNull())
    {
      for (exp.Init(myOffsetShape, TopAbs_FACE); exp.More(); exp.Next())
      {
        YaResult = true;
        Glue.Add(exp.Current().Reversed());
      }
#ifdef OCCT_DEBUG
      if (YaResult == 0)
      {
        std::cout << "OffsetShape does not contain a FACES." << std::endl;
      }
#endif
    }
#ifdef OCCT_DEBUG
    else
    {
      std::cout << "OffsetShape is null!" << std::endl;
    }
#endif

    if (YaResult == 0)
    {
      myDone  = false;
      myError = BRepOffset_UnknownError;
      return;
    }

    myOffsetShape = Glue.Shells();
    // Several closed shells -- the walls closed over the removed face, a
    // skin and a hollow that share no edge -- are each oriented by the faces
    // the quilt met first, one whatever the other is: the hollow came out
    // facing in or out by the order of the faces (the box with all its edges
    // filleted 2, a corner removed 1.35 inward: right at one corner, at the
    // next the same two shells with the hollow counted as material, 9233.8
    // for 2375.4, invalid and refused). From fix level 5 the largest is the
    // outside and the others face the other way.
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aTurned;
    int aNbGlued = 0;
    for (exp.Init(myOffsetShape, TopAbs_SHELL); exp.More() && aNbGlued < 2; exp.Next())
    {
      ++aNbGlued;
    }
    if (BRepOffset_FixLevel() >= 5 && aNbGlued > 1)
    {
      int                 aNbShells = 0, aLargest = 0;
      bool                isAllClosed = true;
      std::vector<double> aVolumes;
      for (exp.Init(myOffsetShape, TopAbs_SHELL); exp.More() && isAllClosed; exp.Next())
      {
        isAllClosed = BRep_Tool::IsClosed(exp.Current());
        if (isAllClosed)
        {
          TopoDS_Solid aOne;
          B.MakeSolid(aOne);
          B.Add(aOne, exp.Current());
          GProp_GProps aProps;
          BRepGProp::VolumeProperties(aOne, aProps);
          aVolumes.push_back(aProps.Mass());
          if (std::abs(aVolumes[aNbShells]) > std::abs(aVolumes[aLargest]))
          {
            aLargest = aNbShells;
          }
          ++aNbShells;
        }
      }
      if (isAllClosed && aNbShells > 1 && std::abs(aVolumes[aLargest]) > Precision::Confusion())
      {
        int i = 0;
        for (exp.Init(myOffsetShape, TopAbs_SHELL); exp.More(); exp.Next(), ++i)
        {
          if (i != aLargest && std::abs(aVolumes[i]) > Precision::Confusion()
              && (aVolumes[i] > 0.) == (aVolumes[aLargest] > 0.))
          {
            aTurned.Add(exp.Current());
          }
        }
      }
    }
    for (exp.Init(myOffsetShape, TopAbs_SHELL); exp.More(); exp.Next())
    {
      B.Add(Res, aTurned.Contains(exp.Current()) ? exp.Current().Reversed() : exp.Current());
    }
    Res.Closed(true);
    // The quilt orients each shell by the faces it met first and reverses a
    // shell it joins to it when they disagree, so which way the result faces
    // depends on the order the shells meet, not on the sign of the offset:
    // the T's right bar top removed, inward with the Intersection join, came
    // out inside out where its mirror image did not. Set the material inside.
    isOriented = BRepLib::OrientClosedSolid(Res);
    myOffsetShape = Res;
    SHOW_TOPO_SHAPE(myOffsetShape, "ThickGlued");

    // Test of Validity of the result of thick Solid
    // more face than the initial solid.
    int NbOF = 0;
    for (exp.Init(myOffsetShape, TopAbs_FACE); exp.More(); exp.Next())
    {
      NbOF++;
    }
    if (NbOF < NbF)
    {
      myDone  = false;
      myError = BRepOffset_UnknownError;
      return;
    }
    if (NbOF == NbF)
    {
      myOffset = 0;
    }
    // The shape itself is no thick solid. Where the offset never met a
    // removed face, the face was rebuilt whole and the result was the input,
    // unhollowed and "valid": a cone with its apex, a face tangent to a
    // coplanar neighbour. Inward the skin is less than the shape; either way,
    // a result of the shape's own faces and volume is the shape. A solid
    // only: an open shell (a piece, MakeThickSolidByPieces) has no volume to
    // compare with.
    if (TopExp_Explorer(myInitialShape, TopAbs_SOLID).More())
    {
      GProp_GProps aGRes, aGInit;
      BRepGProp::VolumeProperties(myOffsetShape, aGRes);
      BRepGProp::VolumeProperties(myInitialShape, aGInit);
      const double aVRes = std::abs(aGRes.Mass()), aVInit = std::abs(aGInit.Mass());
      const double aVTol = 1.e-7 * std::max(aVInit, 1.);
      // Outward the skin can weigh what the shape does (a box 10 x 8 x 6 by
      // 1, no face removed, has a skin of 480 too), so there the removed
      // faces must be back as well, each whole.
      bool isUnhollowed = myOffset < 0. && aVRes > aVInit - aVTol;
      if (!isUnhollowed && std::abs(aVRes - aVInit) < aVTol)
      {
        isUnhollowed = NbOF == NbF;
        if (!isUnhollowed)
        {
          isUnhollowed = true;
          for (int iF = 1; iF <= myFaces.Extent() && isUnhollowed; ++iF)
          {
            const TopoDS_Shape& aRF = myFaces(iF);
            GProp_GProps        aGF, aGIm;
            BRepGProp::SurfaceProperties(aRF, aGF);
            double anImArea = 0.;
            if (myImageOffset.HasImage(aRF))
            {
              for (NCollection_List<TopoDS_Shape>::Iterator itIm(myImageOffset.Image(aRF));
                   itIm.More();
                   itIm.Next())
              {
                BRepGProp::SurfaceProperties(itIm.Value(), aGIm);
                anImArea += aGIm.Mass();
                aGIm = GProp_GProps();
              }
            }
            isUnhollowed = std::abs(anImArea - aGF.Mass()) < 1.e-7 * std::max(aGF.Mass(), 1.);
          }
        }
        // Or back in pieces: a skin outward reaches past the shape by the
        // offset wherever a face stays, and the shape's own bounds are the
        // shape's faces (#613's part, a blend at its top removed, 0.5 out
        // with the Intersection join: the blend split in two, the input back).
        if (!isUnhollowed && myOffset > 0.)
        {
          Bnd_Box aBRes, aBInit;
          BRepBndLib::AddOptimal(myOffsetShape, aBRes, false, false);
          BRepBndLib::AddOptimal(myInitialShape, aBInit, false, false);
          if (!aBRes.IsVoid() && !aBInit.IsVoid())
          {
            double aR[6], aI[6];
            aBRes.Get(aR[0], aR[1], aR[2], aR[3], aR[4], aR[5]);
            aBInit.Get(aI[0], aI[1], aI[2], aI[3], aI[4], aI[5]);
            isUnhollowed = true;
            for (int k = 0; k < 6 && isUnhollowed; ++k)
            {
              isUnhollowed = std::abs(aR[k] - aI[k]) < 1.e-3 * myOffset;
            }
          }
        }
      }
      if (aVInit > aVTol && isUnhollowed)
      {
        myDone  = false;
        myError = BRepOffset_UnknownError;
        myOffsetShape.Nullify();
        return;
      }
    }
  }

  if (myOffset > 0 && !isOriented)
  {
    myOffsetShape.Reverse();
  }

  myDone = true;
}

//=================================================================================================

bool BRepOffset_MakeOffset::IsDone() const
{
  return myDone;
}

//=================================================================================================

BRepOffset_Error BRepOffset_MakeOffset::Error() const
{
  return myError;
}

//=================================================================================================

const TopoDS_Shape& BRepOffset_MakeOffset::Shape() const
{
  return myOffsetShape;
}

//=================================================================================================

// Whether the offsets of the faces around the vertex all meet in one point
// there: each face's offset of it within the vertex's tolerance of every
// other's. So they do where every edge at the vertex is tangential, and
// also where an edge between two of the faces is a crease that fades out at
// the vertex -- two fillets meeting in a mitre that ends where both meet a
// third face tangentially. Their offsets are then to share the vertex, or
// the tube of the crease ends in an edge of no length that nothing else
// shares.
static bool offsetsMeetAt(
  const TopoDS_Vertex&                                                     theV,
  const BRepOffset_Analyse&                                                theAnalyse,
  const NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>& theFaceOffset,
  const double                                                             theOffset)
{
  const gp_Pnt                                           aP   = BRep_Tool::Pnt(theV);
  const double                                           aTol = BRep_Tool::Tolerance(theV);
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  NCollection_Sequence<gp_Pnt>                           aPts;
  try
  {
    for (NCollection_List<TopoDS_Shape>::Iterator aItE(theAnalyse.Ancestors(theV)); aItE.More();
         aItE.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(aItE.Value());
      for (NCollection_List<TopoDS_Shape>::Iterator aItF(theAnalyse.Ancestors(aE)); aItF.More();
           aItF.Next())
      {
        const TopoDS_Face& aF = TopoDS::Face(aItF.Value());
        if (!aFaces.Add(aF))
        {
          continue;
        }
        // the vertex on the face: at its end of the edge's pcurve
        double                          aT1, aT2;
        const occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(aE, aF, aT1, aT2);
        if (aC2d.IsNull())
        {
          return false;
        }
        const gp_Pnt2d      aUV = aC2d->Value(BRep_Tool::Parameter(theV, aE, aF));
        BRepAdaptor_Surface aS(aF, false);
        gp_Pnt              aPS;
        gp_Vec              aDU, aDV;
        aS.D1(aUV.X(), aUV.Y(), aPS, aDU, aDV);
        // no normal of its own where the surface is singular -- a sphere's pole
        gp_Vec       aN = aDU.Crossed(aDV);
        const double aM = std::max(aDU.Magnitude(), aDV.Magnitude());
        if (aN.Magnitude() <= 1.e-6 * aM * aM || aN.Magnitude() < gp::Resolution())
        {
          return false;
        }
        aN.Normalize();
        if (aF.Orientation() == TopAbs_REVERSED)
        {
          aN.Reverse();
        }
        const double aOff = theFaceOffset.IsBound(aF) ? theFaceOffset(aF) : theOffset;
        aPts.Append(aP.Translated(aN * aOff));
      }
    }
  }
  catch (Standard_Failure const&)
  {
    return false;
  }
  for (int i = 1; i <= aPts.Length(); ++i)
  {
    for (int j = i + 1; j <= aPts.Length(); ++j)
    {
      if (aPts(i).Distance(aPts(j)) > aTol)
      {
        return false;
      }
    }
  }
  return aPts.Length() > 1;
}

//=================================================================================================

// The two long edges of a face whose offset is no surface but a curve: a
// torus or cylinder offset by its radius (BRepOffset_Degenerated). They are
// the edges that are no seam, not degenerated, and -- where
// theIsWithPointEdges -- do not shrink to a point with the face, as the arc
// does at either end of a round between two flats. Only where there are
// two, running alike: the same range, and at five parameters the same point
// once moved by the offset along the face's normal. And only where no edge
// that shrinks to a point would be given a tube (a convex one outward, a
// concave one inward): the tube of an arc whose radius is its own is no
// surface either.
static bool longEdgesOfVanishedFace(const TopoDS_Face&        theF,
                                    const double              theOffset,
                                    const BRepOffset_Analyse& theAnalyse,
                                    const bool                theIsWithPointEdges,
                                    TopoDS_Edge               theLong[2])
{
  const double              anOff = theF.Orientation() == TopAbs_REVERSED ? -theOffset : theOffset;
  TopLoc_Location           aLoc;
  occ::handle<Geom_Surface> aS = BRep_Tool::Surface(theF, aLoc);
  if (aS.IsNull())
  {
    return false;
  }
  if (occ::handle<Geom_RectangularTrimmedSurface> aRT =
        occ::down_cast<Geom_RectangularTrimmedSurface>(aS))
  {
    aS = aRT->BasisSurface();
  }
  if (!aS->IsKind(STANDARD_TYPE(Geom_ToroidalSurface))
      && !aS->IsKind(STANDARD_TYPE(Geom_CylindricalSurface)))
  {
    return false;
  }
  BRepOffset_Status aStatus = BRepOffset_Good;
  BRepOffset::Surface(aS, anOff, aStatus);
  if (aStatus != BRepOffset_Degenerated)
  {
    return false;
  }
  // a point of an edge's pcurve moved by the offset; false where the face
  // has no normal there
  const auto aMoved = [&](const occ::handle<Geom2d_Curve>& theC, const double theU, gp_Pnt& theP) {
    const gp_Pnt2d aUV = theC->Value(theU);
    gp_Vec         aD1U, aD1V;
    aS->D1(aUV.X(), aUV.Y(), theP, aD1U, aD1V);
    const gp_Vec aN = aD1U.Crossed(aD1V);
    if (aN.Magnitude() < gp::Resolution())
    {
      return false;
    }
    theP.Translate(aN.Normalized() * anOff);
    return true;
  };
  const ChFiDS_TypeOfConcavity aTubeType = theOffset > 0. ? ChFiDS_Convex : ChFiDS_Concave;
  int                          aNbLong   = 0;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
  for (TopExp_Explorer anExp(theF, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anE = TopoDS::Edge(anExp.Current());
    if (!aSeen.Add(anE) || BRep_Tool::Degenerated(anE) || BRepTools::IsReallyClosed(anE, theF))
    {
      continue;
    }
    double                          aPF, aPL;
    const occ::handle<Geom2d_Curve> aPC     = BRep_Tool::CurveOnSurface(anE, theF, aPF, aPL);
    bool                            isPoint = theIsWithPointEdges && !aPC.IsNull();
    gp_Pnt                          aFirst;
    for (int k = 0; k <= 4 && isPoint; ++k)
    {
      gp_Pnt aP;
      isPoint = aMoved(aPC, aPF + (aPL - aPF) * k / 4., aP);
      if (k == 0)
      {
        aFirst = aP;
      }
      isPoint = isPoint && aP.Distance(aFirst) <= 10. * Precision::Confusion();
    }
    if (isPoint)
    {
      const NCollection_List<BRepOffset_Interval>& aType = theAnalyse.Type(anE);
      if (aType.IsEmpty() || aType.First().Type() == aTubeType)
      {
        return false;
      }
      continue;
    }
    if (aNbLong < 2)
    {
      theLong[aNbLong] = anE;
    }
    ++aNbLong;
  }
  if (aNbLong != 2)
  {
    return false;
  }
  double                          aF1, aL1, aF2, aL2;
  const occ::handle<Geom2d_Curve> aC1 = BRep_Tool::CurveOnSurface(theLong[0], theF, aF1, aL1);
  const occ::handle<Geom2d_Curve> aC2 = BRep_Tool::CurveOnSurface(theLong[1], theF, aF2, aL2);
  if (aC1.IsNull() || aC2.IsNull() || std::abs(aF1 - aF2) > Precision::PConfusion()
      || std::abs(aL1 - aL2) > Precision::PConfusion())
  {
    return false;
  }
  for (int k = 0; k <= 4; ++k)
  {
    const double u = aF1 + (aL1 - aF1) * k / 4.;
    gp_Pnt       aP1, aP2;
    if (!aMoved(aC1, u, aP1) || !aMoved(aC2, u, aP2)
        || aP1.Distance(aP2) > 10. * Precision::Confusion())
    {
      return false;
    }
  }
  return true;
}

//=================================================================================================

// Whether theF is a round -- a face of a cylinder -- that theOffset shrinks
// to a line, its axis, and that mitres with the rounds beside it: two
// straight edges along the axis of different length, the longer one the
// flat's that runs on past the rounds at either end. Those two get no one
// image (longEdgesOfVanishedFace: they do not run alike), the offset of the
// flat on either side keeps its own edge along theLine, and the two edges
// are made one where the shells are (sewAlongShrunkRounds). Not where
// another edge of the face is one a tube is built round: see
// longEdgesOfVanishedFace.
static bool isMitredVanishedRound(const TopoDS_Face&        theF,
                                  const double              theOffset,
                                  const BRepOffset_Analyse& theAnalyse,
                                  gp_Lin&                   theLine)
{
  const BRepAdaptor_Surface aBAS(theF, false);
  if (aBAS.GetType() != GeomAbs_Cylinder)
  {
    return false;
  }
  occ::handle<Geom_Surface> aS = BRep_Tool::Surface(theF);
  if (occ::handle<Geom_RectangularTrimmedSurface> aRT =
        occ::down_cast<Geom_RectangularTrimmedSurface>(aS))
  {
    aS = aRT->BasisSurface();
  }
  BRepOffset_Status aStatus = BRepOffset_Good;
  BRepOffset::Surface(aS, theF.Orientation() == TopAbs_REVERSED ? -theOffset : theOffset, aStatus);
  if (aStatus != BRepOffset_Degenerated)
  {
    return false;
  }
  theLine                                 = gp_Lin(aBAS.Cylinder().Axis());
  const ChFiDS_TypeOfConcavity aTubeType  = theOffset > 0. ? ChFiDS_Convex : ChFiDS_Concave;
  int                          aNbLong    = 0;
  double                       aLength[2] = {0., 0.};
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
  for (TopExp_Explorer anExp(theF, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anE = TopoDS::Edge(anExp.Current());
    if (!aSeen.Add(anE) || BRep_Tool::Degenerated(anE))
    {
      continue;
    }
    if (BRepTools::IsReallyClosed(anE, theF))
    {
      return false;
    }
    const BRepAdaptor_Curve aBAC(anE);
    if (aBAC.GetType() == GeomAbs_Line
        && aBAC.Line().Direction().IsParallel(theLine.Direction(), Precision::Angular()))
    {
      if (aNbLong < 2)
      {
        aLength[aNbLong] = aBAC.LastParameter() - aBAC.FirstParameter();
      }
      ++aNbLong;
      continue;
    }
    const NCollection_List<BRepOffset_Interval>& aType = theAnalyse.Type(anE);
    if (aType.IsEmpty() || aType.First().Type() == aTubeType)
    {
      return false;
    }
  }
  return aNbLong == 2 && std::abs(aLength[0] - aLength[1]) > Precision::Confusion();
}

// The offsets of the two flats beside a round that shrank to a line and
// mitres with the next (isMitredVanishedRound) each keep their own edge along
// that line: the faces are all there and right, and the shell is open along
// it. Where edges of theFaces held by one face alone lie on such lines of
// theOwner, the faces are sewn, with a tolerance twice the largest of those
// edges and their vertices and no wider: the two edges on a line become one.
// Nothing else is taken. A face the sewing made again must touch one of
// those edges; none of them may be left with one face; and the other edges
// with one face -- the edges of theShape itself apart, the rim of an opening
// that the part's own faces come to later -- must be the same edges after
// as before (the offset of a face that its neighbours' offsets have passed
// lies loose among theFaces until the shells are chosen). Otherwise theFaces
// stay as they are and the answer is refused as it was. theImage is told
// what the faces and edges became.
static void sewAlongShrunkRounds(const BRepOffset_MakeOffset*    theOwner,
                                 const TopoDS_Shape&             theShape,
                                 NCollection_List<TopoDS_Shape>& theFaces,
                                 BRepAlgo_Image&                 theImage)
{
  std::vector<gp_Lin> aLines;
  for (const ShrunkRoundLine& aLine : theShrunkRoundLines)
  {
    if (aLine.myOwner == theOwner)
    {
      aLines.push_back(aLine.myLine);
    }
  }
  if (aLines.empty())
  {
    return;
  }
  typedef NCollection_IndexedDataMap<TopoDS_Shape,
                                     NCollection_List<TopoDS_Shape>,
                                     TopTools_ShapeMapHasher>
    Ancestors;
  // the edges with one face, seams, degenerated edges and the shape's own
  // edges apart
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anOwnEdges;
  TopExp::MapShapes(theShape, TopAbs_EDGE, anOwnEdges);
  const auto aLoneEdges = [&](const NCollection_List<TopoDS_Shape>& theLF,
                              NCollection_List<TopoDS_Shape>&       theLone) {
    Ancestors anEF;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theLF); anIt.More(); anIt.Next())
    {
      TopExp::MapShapesAndAncestors(anIt.Value(), TopAbs_EDGE, TopAbs_FACE, anEF);
    }
    for (int i = 1; i <= anEF.Extent(); ++i)
    {
      if (anEF(i).Extent() == 1 && !BRep_Tool::Degenerated(TopoDS::Edge(anEF.FindKey(i)))
          && !anOwnEdges.Contains(anEF.FindKey(i)))
      {
        theLone.Append(anEF.FindKey(i));
      }
    }
  };
  // (the sewing may throw: then nothing is taken either, and theFaces and
  // theImage are as they were)
  NCollection_List<TopoDS_Shape>                     aSewn;
  std::vector<std::pair<TopoDS_Shape, TopoDS_Shape>> anImages;
  try
  {
    NCollection_List<TopoDS_Shape> aLone;
    aLoneEdges(theFaces, aLone);
    if (aLone.IsEmpty())
    {
      return;
    }
    double                                                 aTol = 0.;
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aLoneVertices, aLoneElsewhere;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aLone); anIt.More(); anIt.Next())
    {
      const TopoDS_Edge& anE   = TopoDS::Edge(anIt.Value());
      double             aTolE = BRep_Tool::Tolerance(anE);
      for (TopoDS_Iterator aVIt(anE); aVIt.More(); aVIt.Next())
      {
        aTolE = std::max(aTolE, BRep_Tool::Tolerance(TopoDS::Vertex(aVIt.Value())));
      }
      const BRepAdaptor_Curve aBAC(anE);
      bool                    isOnLine = false;
      for (size_t k = 0; k < aLines.size() && !isOnLine; ++k)
      {
        isOnLine = true;
        for (int j = 0; j <= 2 && isOnLine; ++j)
        {
          const gp_Pnt aP = aBAC.Value(aBAC.FirstParameter()
                                       + (aBAC.LastParameter() - aBAC.FirstParameter()) * j / 2.);
          isOnLine        = aLines[k].Distance(aP) <= aTolE + Precision::Confusion();
        }
      }
      if (!isOnLine)
      {
        aLoneElsewhere.Add(anE);
        continue;
      }
      aTol = std::max(aTol, aTolE);
      for (TopoDS_Iterator aVIt(anE); aVIt.More(); aVIt.Next())
      {
        aLoneVertices.Add(aVIt.Value());
      }
    }
    if (aLoneVertices.IsEmpty())
    {
      return;
    }
    BRepBuilderAPI_Sewing aSew(2. * aTol, true, false, true, false);
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theFaces); anIt.More(); anIt.Next())
    {
      aSew.Add(anIt.Value());
    }
    aSew.Perform();
    if (aSew.NbContigousEdges() == 0)
    {
      return;
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theFaces); anIt.More(); anIt.Next())
    {
      const TopoDS_Shape& aF = anIt.Value();
      if (!aSew.IsModified(aF))
      {
        aSewn.Append(aF);
        continue;
      }
      const TopoDS_Shape aNewF    = aSew.Modified(aF);
      bool               isAtLine = false;
      for (TopExp_Explorer anExp(aF, TopAbs_VERTEX); anExp.More() && !isAtLine; anExp.Next())
      {
        isAtLine = aLoneVertices.Contains(anExp.Current());
      }
      if (aNewF.IsNull() || aNewF.ShapeType() != TopAbs_FACE || !isAtLine)
      {
        return;
      }
      aSewn.Append(aNewF.Oriented(aF.Orientation()));
    }
    NCollection_List<TopoDS_Shape> aLoneNow;
    aLoneEdges(aSewn, aLoneNow);
    if (aLoneNow.Extent() != aLoneElsewhere.Extent())
    {
      return;
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aLoneNow); anIt.More(); anIt.Next())
    {
      if (!aLoneElsewhere.Contains(anIt.Value()))
      {
        return;
      }
    }
    // what the faces and their edges became
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aRoots, aDone;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theImage.Roots()); anIt.More(); anIt.Next())
    {
      aRoots.Add(anIt.Value());
    }
    const auto aNote = [&](const TopoDS_Shape& theOld, const TopoDS_Shape& theNew) {
      if (!theNew.IsNull() && !theNew.IsSame(theOld) && theNew.ShapeType() == theOld.ShapeType()
          && !theImage.HasImage(theOld) && (theImage.IsImage(theOld) || aRoots.Contains(theOld)))
      {
        anImages.push_back({theOld, theNew.Oriented(theOld.Orientation())});
      }
    };
    NCollection_List<TopoDS_Shape>::Iterator aNewIt(aSewn);
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theFaces); anIt.More();
         anIt.Next(), aNewIt.Next())
    {
      aNote(anIt.Value(), aNewIt.Value());
      for (TopExp_Explorer anExp(anIt.Value(), TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        const TopoDS_Shape& anE = anExp.Current();
        if (aDone.Add(anE) && aSew.IsModifiedSubShape(anE))
        {
          aNote(anE, aSew.ModifiedSubShape(anE));
        }
      }
    }
  }
  catch (Standard_Failure const&)
  {
    return;
  }
  for (const std::pair<TopoDS_Shape, TopoDS_Shape>& anImage : anImages)
  {
    if (!theImage.HasImage(anImage.first))
    {
      theImage.Bind(anImage.first, anImage.second);
    }
  }
  theFaces = aSewn;
  ++theNbSewnAlongShrunkRounds;
}

//=================================================================================================

void BRepOffset_MakeOffset::MakeOffsetFaces(
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theMapSF,
  const Message_ProgressRange&                                                   theRange)
{
  double                                                                   aCurOffset;
  NCollection_List<TopoDS_Shape>                                           aLF;
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> ShapeTgt;
  NCollection_List<TopoDS_Shape>::Iterator                                 aItLF;
  //
  bool OffsetOutside = (myOffset > 0.);
  //
  BRepLib::SortFaces(myFaceComp, aLF);
  //
  // A face whose offset is no surface but a curve -- a fillet offset inward
  // by its radius -- has no offset face, and its two long edges have one
  // image between them: the faces either side of it meet there. Each built
  // that image for itself, and nothing joined the two. From fix level 5 the
  // one made first is the other's too (aTwins: each of the two edges to the
  // other). Only where the two run alike (longEdgesOfVanishedFace). With the
  // Arc join a round between two flats is such a face as well, the arcs at
  // its ends shrinking to points; the Intersection join keeps a face of no
  // area for it, and what comes of that differs from a corner to its mirror
  // image, so there the rule stays with the faces that have no such arcs.
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aTwins;
  if (BRepOffset_FixLevel() >= 5)
  {
    for (aItLF.Initialize(aLF); aItLF.More(); aItLF.Next())
    {
      const TopoDS_Face& aF = TopoDS::Face(aItLF.Value());
      TopoDS_Edge        aLong[2];
      if (longEdgesOfVanishedFace(aF,
                                  myFaceOffset.IsBound(aF) ? myFaceOffset(aF) : myOffset,
                                  myAnalyse,
                                  myJoin == GeomAbs_Arc,
                                  aLong)
          && !aTwins.IsBound(aLong[0]) && !aTwins.IsBound(aLong[1]))
      {
        aTwins.Bind(aLong[0], aLong[1]);
        aTwins.Bind(aLong[1], aLong[0]);
      }
    }
  }
  // A round that shrinks to a line and mitres with the next has two long
  // edges of different length and no one image for them: its line is noted
  // for MakeShells(), where the two edges left along it are made one.
  forgetShrunkRoundLines(this);
  if (BRepOffset_FixLevel() >= 5 && myJoin == GeomAbs_Arc)
  {
    for (aItLF.Initialize(aLF); aItLF.More(); aItLF.Next())
    {
      const TopoDS_Face& aF = TopoDS::Face(aItLF.Value());
      gp_Lin             aLine;
      if (isMitredVanishedRound(aF,
                                myFaceOffset.IsBound(aF) ? myFaceOffset(aF) : myOffset,
                                myAnalyse,
                                aLine))
      {
        theShrunkRoundLines.push_back({this, aLine});
      }
    }
  }
  //
  Message_ProgressScope aPS(theRange, "Making offset faces", aLF.Extent());
  aItLF.Initialize(aLF);
  for (; aItLF.More(); aItLF.Next(), aPS.Next())
  {
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    const TopoDS_Face& aF = TopoDS::Face(aItLF.Value());
    aCurOffset            = myFaceOffset.IsBound(aF) ? myFaceOffset(aF) : myOffset;
    BRepOffset_Offset              OF(aF, aCurOffset, ShapeTgt, OffsetOutside, myJoin);
    NCollection_List<TopoDS_Shape> Let;
    myAnalyse.Edges(aF, ChFiDS_Tangential, Let);
    NCollection_List<TopoDS_Shape>::Iterator itl(Let);
    for (; itl.More(); itl.Next())
    {
      const TopoDS_Edge& Cur = TopoDS::Edge(itl.Value());
      if (!ShapeTgt.IsBound(Cur) && !myAnalyse.HasGenerated(Cur))
      {
        TopoDS_Shape       aLocalShape = OF.Generated(Cur);
        const TopoDS_Edge& OTE         = TopoDS::Edge(aLocalShape);
        ShapeTgt.Bind(Cur, OF.Generated(Cur));
        TopoDS_Vertex V1, V2, OV1, OV2;
        TopExp::Vertices(Cur, V1, V2);
        TopExp::Vertices(OTE, OV1, OV2);
        NCollection_List<TopoDS_Shape> LE;
        if (!ShapeTgt.IsBound(V1))
        {
          myAnalyse.Edges(V1, ChFiDS_Tangential, LE);
          const NCollection_List<TopoDS_Shape>& LA = myAnalyse.Ancestors(V1);
          if (LE.Extent() == LA.Extent() || offsetsMeetAt(V1, myAnalyse, myFaceOffset, myOffset))
          {
            ShapeTgt.Bind(V1, OV1);
          }
        }
        if (!ShapeTgt.IsBound(V2))
        {
          LE.Clear();
          myAnalyse.Edges(V2, ChFiDS_Tangential, LE);
          const NCollection_List<TopoDS_Shape>& LA = myAnalyse.Ancestors(V2);
          if (LE.Extent() == LA.Extent() || offsetsMeetAt(V2, myAnalyse, myFaceOffset, myOffset))
          {
            ShapeTgt.Bind(V2, OV2);
          }
        }
        if (const TopoDS_Shape* pTwin = aTwins.Seek(Cur))
        {
          // the other long edge of a face with no offset: this image
          const TopoDS_Edge& aTwin = TopoDS::Edge(*pTwin);
          if (!ShapeTgt.IsBound(aTwin) && !myAnalyse.HasGenerated(aTwin))
          {
            ShapeTgt.Bind(aTwin, OTE);
            TopoDS_Vertex aTV1, aTV2;
            TopExp::Vertices(aTwin, aTV1, aTV2);
            // (its ends as any tangent edge's: the image is the vertex's for
            // every face only where their offsets of it meet -- at the end of
            // a round between two flats the face across the end has its own)
            const TopoDS_Vertex aTV[2]  = {aTV1, aTV2};
            const TopoDS_Vertex anOV[2] = {OV1, OV2};
            for (int k = 0; k < 2; ++k)
            {
              if (ShapeTgt.IsBound(aTV[k]))
              {
                continue;
              }
              NCollection_List<TopoDS_Shape> aTgtE;
              myAnalyse.Edges(aTV[k], ChFiDS_Tangential, aTgtE);
              if (aTgtE.Extent() == myAnalyse.Ancestors(aTV[k]).Extent()
                  || offsetsMeetAt(aTV[k], myAnalyse, myFaceOffset, myOffset))
              {
                ShapeTgt.Bind(aTV[k], anOV[k]);
              }
            }
          }
        }
      }
    }
    theMapSF.Bind(aF, OF);
  }
  //
  const NCollection_List<TopoDS_Shape>& aNewFaces = myAnalyse.NewFaces();
  for (NCollection_List<TopoDS_Shape>::Iterator it(aNewFaces); it.More(); it.Next())
  {
    const TopoDS_Face& aF = TopoDS::Face(it.Value());
    BRepOffset_Offset  OF(aF, myAnalyse.NewFaceOffset(aF), ShapeTgt, OffsetOutside, myJoin);
    theMapSF.Bind(aF, OF);
  }
}

//=======================================================================
// function : DropCellsBeyondTangentEdges
// purpose  : An offset face does not reach across the offset of an edge it
//            shares with a face tangent to it: what lies beyond is the
//            neighbour's. The loops make a face of every cell their edges
//            close (BRepAlgo_Loop), whichever way an edge is run, and a
//            section three faces share is cut for all of them, each keeping
//            the pieces the others take (BRepOffset_MakeLoops::Build). The
//            flat of a half ball in two halves, the lune beside one of them
//            removed: the offset of the other lune cuts both halves along one
//            circle, the half beside the removed lune holds the arc that
//            bounds the other half too, and closed it with the line between
//            them -- the other half's face a second time. Which of the two
//            the shell kept was a matter of the order the solid's faces came
//            in: with the flat halves before the lune, both, an invalid
//            solid of 87.4583 for 91.1786, where a vertex on the meridian or
//            on the rim was refused, its edges joined.
//            A cell is told by the side it lies on: in a face the material is
//            to the left of an edge run forward, and a face's cell lies on
//            the side of the edge's image the face lies of the edge. The
//            last cell of a face stays.
//=======================================================================
static void DropCellsBeyondTangentEdges(
  const NCollection_List<TopoDS_Shape>&                                                theFaces,
  const NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theMapSF,
  const NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theMES,
  const BRepOffset_Analyse&                                                            theAnalyse,
  BRepAlgo_Image&                                                                      theImage)
{
  // The side of an edge its face lies on, at the point of the edge nearest to
  // thePnt: the surface's normal crossed with the edge's direction.
  auto anInward = [](const TopoDS_Edge& theE,
                     const TopoDS_Face& theF,
                     const gp_Pnt&      thePnt,
                     gp_Vec&            theIn) {
    double                          aF, aL;
    const occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(theE, theF, aF, aL);
    if (aC2d.IsNull())
    {
      return false;
    }
    BRepAdaptor_Curve aBAC(theE);
    double            aPar = 0.5 * (aF + aL);
    Extrema_ExtPC     anExt(thePnt, aBAC);
    if (anExt.IsDone() && anExt.NbExt() > 0)
    {
      int aBest = 1;
      for (int i = 2; i <= anExt.NbExt(); ++i)
      {
        if (anExt.SquareDistance(i) < anExt.SquareDistance(aBest))
        {
          aBest = i;
        }
      }
      aPar = anExt.Point(aBest).Parameter();
    }
    else
    {
      aPar =
        aBAC.Value(aF).SquareDistance(thePnt) < aBAC.Value(aL).SquareDistance(thePnt) ? aF : aL;
    }
    gp_Pnt aP;
    gp_Vec aT;
    aBAC.D1(aPar, aP, aT);
    const gp_Pnt2d      aUV = aC2d->Value(aPar);
    BRepAdaptor_Surface aBAS(theF, false);
    gp_Vec              aDU, aDV;
    aBAS.D1(aUV.X(), aUV.Y(), aP, aDU, aDV);
    gp_Vec aN = aDU.Crossed(aDV);
    if (aT.Magnitude() < gp::Resolution() || aN.Magnitude() < gp::Resolution())
    {
      return false;
    }
    if (theE.Orientation() == TopAbs_REVERSED)
    {
      aT.Reverse();
    }
    theIn = aN.Normalized().Crossed(aT.Normalized());
    return theIn.Magnitude() > 0.5;
  };

  for (NCollection_List<TopoDS_Shape>::Iterator itF(theFaces); itF.More(); itF.Next())
  {
    const TopoDS_Face        aFI     = TopoDS::Face(itF.Value().Oriented(TopAbs_FORWARD));
    const BRepOffset_Offset* pOffset = theMapSF.Seek(itF.Value());
    if (!pOffset)
    {
      continue;
    }
    TopoDS_Shape aNF = pOffset->Face();
    if (const TopoDS_Shape* pNF = theMES.Seek(aNF))
    {
      aNF = *pNF;
    }
    if (!theImage.HasImage(aNF) || theImage.Image(aNF).Extent() < 2)
    {
      continue;
    }
    // The pieces of the images of the face's tangent edges, each under the
    // edge as the face holds it; an edge the face runs along twice has it on
    // both sides.
    NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aPieceOf;
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>                   aSeen, aTwice;
    for (TopExp_Explorer anExp(aFI, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      if (!aSeen.Add(anExp.Current()))
      {
        aTwice.Add(anExp.Current());
      }
    }
    for (TopExp_Explorer anExp(aFI, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const TopoDS_Edge& anE = TopoDS::Edge(anExp.Current());
      if (aTwice.Contains(anE) || BRep_Tool::Degenerated(anE)
          || theAnalyse.Ancestors(anE).Extent() != 2)
      {
        continue;
      }
      const NCollection_List<BRepOffset_Interval>& aLI = theAnalyse.Type(anE);
      if (aLI.Extent() != 1 || aLI.First().Type() != ChFiDS_Tangential)
      {
        continue;
      }
      TopoDS_Shape anOE = pOffset->Generated(anE);
      if (anOE.IsNull() || anOE.ShapeType() != TopAbs_EDGE)
      {
        continue;
      }
      if (const TopoDS_Shape* pNE = theMES.Seek(anOE))
      {
        anOE = *pNE;
      }
      NCollection_List<TopoDS_Shape> aPieces;
      if (theImage.HasImage(anOE))
      {
        theImage.LastImage(anOE, aPieces);
      }
      else
      {
        aPieces.Append(anOE);
      }
      for (NCollection_List<TopoDS_Shape>::Iterator itP(aPieces); itP.More(); itP.Next())
      {
        if (!aPieceOf.IsBound(itP.Value()))
        {
          aPieceOf.Bind(itP.Value(), anE);
        }
      }
    }
    if (aPieceOf.IsEmpty())
    {
      continue;
    }
    NCollection_List<TopoDS_Shape> aBeyond;
    const NCollection_List<TopoDS_Shape>& aCells = theImage.Image(aNF);
    for (NCollection_List<TopoDS_Shape>::Iterator itC(aCells); itC.More(); itC.Next())
    {
      const TopoDS_Face aCell    = TopoDS::Face(itC.Value().Oriented(TopAbs_FORWARD));
      bool              isBeyond = false, isWithin = false;
      for (TopExp_Explorer anExp(aCell, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        const TopoDS_Edge&  aP  = TopoDS::Edge(anExp.Current());
        const TopoDS_Shape* anE = aPieceOf.Seek(aP);
        if (!anE || BRep_Tool::Degenerated(aP))
        {
          continue;
        }
        BRepAdaptor_Curve aBAC(aP);
        const gp_Pnt aMid = aBAC.Value(0.5 * (aBAC.FirstParameter() + aBAC.LastParameter()));
        gp_Vec       anInP, anInE;
        if (!anInward(aP, aCell, aMid, anInP) || !anInward(TopoDS::Edge(*anE), aFI, aMid, anInE))
        {
          continue;
        }
        (anInP.Dot(anInE) < 0. ? isBeyond : isWithin) = true;
      }
      if (isBeyond && !isWithin)
      {
        aBeyond.Append(itC.Value());
      }
    }
    if (aBeyond.IsEmpty() || aBeyond.Extent() == aCells.Extent())
    {
      continue;
    }
    for (NCollection_List<TopoDS_Shape>::Iterator itB(aBeyond); itB.More(); itB.Next())
    {
      SHOW_TOPO_SHAPE(itB.Value(), "CellBeyondTangentEdge");
      theImage.Remove(itB.Value());
    }
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::BuildOffsetByInter(const Message_ProgressRange& theRange)
{
#ifdef OCCT_DEBUG
  if (ChronBuild)
  {
    std::cout << " CONSTRUCTION OF OFFSETS :" << std::endl;
    Clock.Reset();
    Clock.Start();
  }
#endif

  Message_ProgressScope aPSOuter(theRange, "Connect offset faces by intersection", 100);

  // just for better management and visualization of the progress steps
  // define a nested enum listing all the steps of the current method.
  enum BuildOffsetByInter_PISteps
  {
    BuildOffsetByInter_MakeOffsetFaces = 0,
    BuildOffsetByInter_ConnexIntByInt,
    BuildOffsetByInter_ContextIntByInt,
    BuildOffsetByInter_IntersectEdges,
    BuildOffsetByInter_CompleteEdgesIntersection,
    BuildOffsetByInter_BuildFaces,
    BuildOffsetByInter_FillHistoryForOffsets,
    BuildOffsetByInter_FillHistoryForDeepenings,
    BuildOffsetByInter_Last
  };

  double aNbFaces      = myFaceComp.NbChildren() + myAnalyse.NewFaces().Extent() + myFaces.Extent();
  double anOffsetsPart = (myFaceComp.NbChildren() + myAnalyse.NewFaces().Extent()) / aNbFaces;
  // double aDeepeningsPart = myFaces.Extent() / aNbFaces;
  double aDeepeningsPart = 0;

  NCollection_Array1<double> aSteps(0, BuildOffsetByInter_Last - 1);
  {
    aSteps.Init(0);

    bool   isInter                                       = myJoin == GeomAbs_Intersection;
    double aFaceInter                                    = isInter ? 25. : 50.;
    double aBuildFaces                                   = isInter ? 50. : 25.;
    aSteps(BuildOffsetByInter_MakeOffsetFaces)           = 5.;
    aSteps(BuildOffsetByInter_ConnexIntByInt)            = aFaceInter * anOffsetsPart;
    aSteps(BuildOffsetByInter_ContextIntByInt)           = aFaceInter * aDeepeningsPart;
    aSteps(BuildOffsetByInter_IntersectEdges)            = 10.;
    aSteps(BuildOffsetByInter_CompleteEdgesIntersection) = 5.;
    aSteps(BuildOffsetByInter_BuildFaces)                = aBuildFaces;
    aSteps(BuildOffsetByInter_FillHistoryForOffsets)     = 5. * anOffsetsPart;
    aSteps(BuildOffsetByInter_FillHistoryForDeepenings)  = 5. * aDeepeningsPart;
    normalizeSteps(100., aSteps);
  }

  TopExp_Explorer                          Exp, Exp2, ExpC;
  NCollection_List<TopoDS_Shape>::Iterator itLF;

  //--------------------------------------------------------
  // Construction of faces parallel to initial faces
  //--------------------------------------------------------
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher> MapSF;
  MakeOffsetFaces(MapSF, aPSOuter.Next(aSteps(BuildOffsetByInter_MakeOffsetFaces)));
  if (!aPSOuter.More())
  {
    myError = BRepOffset_UserBreak;
    return;
  }
  //--------------------------------------------------------------------
  // MES   : Map of OffsetShape -> Extended Shapes.
  // Build : Map of Initial SS  -> OffsetShape build by Inter.
  //                               can be an edge or a compound of edges
  //---------------------------------------------------------------------
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> MES;
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> Build;
  NCollection_List<TopoDS_Shape>                                           Failed;
  TopAbs_State                                                             Side = TopAbs_IN;
  occ::handle<BRepAlgo_AsDes> AsDes = new BRepAlgo_AsDes();

  //-------------------------------------------------------------------
  // Extension of faces and calculation of new edges of intersection.
  //-------------------------------------------------------------------
  bool ExtentContext = false;
  if (myOffset > 0)
  {
    ExtentContext = true;
  }

  BRepOffset_Inter3d Inter3(AsDes, Side, myTol);
  // Intersection between parallel faces, told for the length of the call
  // whether the pieces will be made by the splits or by the loops.
  {
    const BRepOffset_BySplitsScope aBySplits(myJoin == GeomAbs_Intersection && myInter
                                             && myIsPlanar);
    Inter3.ConnexIntByInt(myFaceComp,
                          MapSF,
                          myAnalyse,
                          MES,
                          Build,
                          Failed,
                          aPSOuter.Next(aSteps(BuildOffsetByInter_ConnexIntByInt)),
                          myIsPlanar);
  }
  if (!aPSOuter.More())
  {
    myError = BRepOffset_UserBreak;
    return;
  }
  // Intersection with caps.
  {
    // (inward a tie of two sections goes to the removed face itself:
    // BRepOffset_SectionTie.pxx)
    BRepOffset_RemovedCutInwardScope anInwardScope(myOffset < 0.);
    Inter3.ContextIntByInt(myFaces,
                           ExtentContext,
                           MapSF,
                           myAnalyse,
                           MES,
                           Build,
                           Failed,
                           aPSOuter.Next(aSteps(BuildOffsetByInter_ContextIntByInt)),
                           myIsPlanar);
  }
  if (!aPSOuter.More())
  {
    myError = BRepOffset_UserBreak;
    return;
  }
  // A face whose every edge is tangent meets no section and is not extended:
  // it kept the edges its offset was made with, while a neighbour across a
  // tangent edge -- extended, cut and rebuilt by the loops -- took new ones
  // along the same line, and the shell had edges only one face held (a box's
  // top with all four of its edges filleted, the Intersection join). Such a
  // face is extended with its neighbours, and rebuilt with them.
  for (bool isAdded = true; isAdded;)
  {
    isAdded = false;
    for (Exp.Init(myFaceComp, TopAbs_FACE); Exp.More(); Exp.Next())
    {
      const TopoDS_Face&       aF  = TopoDS::Face(Exp.Current());
      const BRepOffset_Offset* pOF = MapSF.Seek(aF);
      if (!pOF || MES.IsBound(pOF->Face()) || myFaces.Contains(aF))
      {
        continue;
      }
      bool isBesideExtended = false;
      for (Exp2.Init(aF, TopAbs_EDGE); Exp2.More() && !isBesideExtended; Exp2.Next())
      {
        const TopoDS_Edge&                           aE = TopoDS::Edge(Exp2.Current());
        const NCollection_List<BRepOffset_Interval>& aL = myAnalyse.Type(aE);
        if (aL.IsEmpty() || aL.First().Type() != ChFiDS_Tangential || !myAnalyse.HasAncestor(aE))
        {
          continue;
        }
        for (itLF.Initialize(myAnalyse.Ancestors(aE)); itLF.More(); itLF.Next())
        {
          const BRepOffset_Offset* pON = MapSF.Seek(itLF.Value());
          if (!itLF.Value().IsSame(aF) && pON && MES.IsBound(pON->Face()))
          {
            isBesideExtended = true;
            break;
          }
        }
      }
      if (!isBesideExtended)
      {
        continue;
      }
      bool enlargeU = true, enlargeVfirst = true, enlargeVlast = true;
      BRepOffset_Tool::CheckBounds(aF, myAnalyse, enlargeU, enlargeVfirst, enlargeVlast);
      TopoDS_Face aNF;
      BRepOffset_Tool::EnLargeFace(pOF->Face(), aNF, true, true, enlargeU, enlargeVfirst,
                                   enlargeVlast);
      SHOW_TOPO_SHAPE(aNF, "ExtendedBesideTangent");
      MES.Bind(pOF->Face(), aNF);
      isAdded = true;
    }
  }

  NCollection_List<TopoDS_Shape> aLFaces;
  for (Exp.Init(myFaceComp, TopAbs_FACE); Exp.More(); Exp.Next())
  {
    SHOW_TOPO_SHAPE(Exp.Current(), "FaceComp");
    aLFaces.Append(Exp.Current());
  }
  for (NCollection_List<TopoDS_Shape>::Iterator it(myAnalyse.NewFaces()); it.More(); it.Next())
  {
    SHOW_TOPO_SHAPE(it.Value(), "FaceCompNew");
    aLFaces.Append(it.Value());
  }
  for (NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator it(myFaces);
       it.More();
       it.Next())
  {
    SHOW_TOPO_SHAPE(it.Value(), "FaceContext");
    aLFaces.Append(it.Value());
    // MES.UnBind(it.Value());
  }
  //---------------------------------------------------------------------------------
  // Extension of neighbor edges of new edges and intersection between neighbors.
  //--------------------------------------------------------------------------------
  occ::handle<BRepAlgo_AsDes> AsDes2d = new BRepAlgo_AsDes();
  IntersectEdges(aLFaces,
                 MapSF,
                 MES,
                 Build,
                 AsDes,
                 AsDes2d,
                 aPSOuter.Next(aSteps(BuildOffsetByInter_IntersectEdges)));
  if (myError != BRepOffset_NoError)
  {
    return;
  }
  //-----------------------------------------------------------
  // Great restriction of new edges and update of AsDes.
  //------------------------------------------ ----------------
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgesOrigins; // offset edge - initial edges
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> NewEdges;
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>
    aETrimEInf; // trimmed - not trimmed edges
  //
  // Map of edges obtained after FACE-FACE (offsetted) intersection.
  // Key1 is edge trimmed by intersection points with other edges;
  // Item is not-trimmed edge.
  if (!TrimEdges(aLFaces,
                 myOffset,
                 myAnalyse,
                 MapSF,
                 MES,
                 Build,
                 AsDes,
                 AsDes2d,
                 NewEdges,
                 aETrimEInf,
                 anEdgesOrigins))
  {
    myError = BRepOffset_CannotTrimEdges;
    return;
  }
  //
  //---------------------------------
  // Intersection 2D on //
  //---------------------------------
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aDMVV;
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>
                                 aFacesOrigins; // offset face - initial face
  NCollection_List<TopoDS_Shape> LFE;
  BRepAlgo_Image                 IMOE;
  GetEnlargedFaces(aLFaces, MapSF, MES, aFacesOrigins, IMOE, LFE);
  //
  NCollection_List<TopoDS_Shape>::Iterator itLFE(LFE);
  Message_ProgressScope aPS2d(aPSOuter.Next(aSteps(BuildOffsetByInter_CompleteEdgesIntersection)),
                              nullptr,
                              2);
  Message_ProgressScope aPS2dOffsets(aPS2d.Next(2. * anOffsetsPart), nullptr, LFE.Extent());
  for (; itLFE.More(); itLFE.Next())
  {
    if (!aPS2dOffsets.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    const TopoDS_Face& NEF          = TopoDS::Face(itLFE.Value());
    double             aCurrFaceTol = BRep_Tool::Tolerance(NEF);
    BRepOffset_Inter2d::Compute(AsDes,
                                NEF,
                                NewEdges,
                                aCurrFaceTol,
                                myEdgeIntEdges,
                                aDMVV,
                                aPS2dOffsets.Next());
  }
  //----------------------------------------------
  // Intersections 2d on caps.
  //----------------------------------------------
  int                   i;
  Message_ProgressScope aPS2dCaps(aPS2d.Next(2. * aDeepeningsPart), nullptr, myFaces.Extent());
  for (i = 1; i <= myFaces.Extent(); i++)
  {
    if (!aPS2dCaps.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    const TopoDS_Face& Cork         = TopoDS::Face(myFaces(i));
    double             aCurrFaceTol = BRep_Tool::Tolerance(Cork);
    BRepOffset_Inter2d::Compute(AsDes,
                                Cork,
                                NewEdges,
                                aCurrFaceTol,
                                myEdgeIntEdges,
                                aDMVV,
                                aPS2dCaps.Next());
  }
  //
  BRepOffset_Inter2d::FuseVertices(aDMVV, AsDes, myImageVV);
  //-------------------------------
  // Unwinding of extended Faces.
  //-------------------------------
  //
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aMFDone;
  //
  if ((myJoin == GeomAbs_Intersection) && myInter && myIsPlanar)
  {
    BuildSplitsOfExtendedFaces(LFE,
                               myAnalyse,
                               AsDes,
                               anEdgesOrigins,
                               aFacesOrigins,
                               aETrimEInf,
                               IMOE,
                               aPSOuter.Next(aSteps(BuildOffsetByInter_BuildFaces)));
    if (myError != BRepOffset_NoError)
    {
      return;
    }
    //
    NCollection_List<TopoDS_Shape>::Iterator aItLF(LFE);
    for (; aItLF.More(); aItLF.Next())
    {
      const TopoDS_Shape& aS = aItLF.Value();
      aMFDone.Add(aS);
    }
  }
  else
  {
    myMakeLoops.Build(LFE,
                      AsDes,
                      IMOE,
                      myImageVV,
                      aPSOuter.Next(aSteps(BuildOffsetByInter_BuildFaces)));
    if (!aPSOuter.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    DropCellsBeyondTangentEdges(aLFaces, MapSF, MES, myAnalyse, IMOE);
  }
  //
#ifdef OCCT_DEBUG
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> COES;
#endif
  //---------------------------
  // MAJ SD. for faces //
  //---------------------------
  Message_ProgressScope aPSHist(aPSOuter.Next(aSteps(BuildOffsetByInter_FillHistoryForOffsets)),
                                "Fill history for offset faces",
                                aLFaces.Extent());
  // The edges of the pieces PiecesOnTheFace drops and of the ones it keeps:
  // a section's piece only a dropped piece is bounded by bounds no removed
  // face's rim either (the caps' history below).
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aEdgesDropped, aEdgesKept;
  for (NCollection_List<TopoDS_Shape>::Iterator it(aLFaces); it.More(); it.Next(), aPSHist.Next())
  {
    if (!aPSHist.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    const TopoDS_Shape&      FI      = it.Value();
    const BRepOffset_Offset* pOffset = MapSF.Seek(FI);
    TopoDS_Face              OF      = pOffset ? pOffset->Face() : TopoDS::Face(FI);
    if (pOffset)
    {
      myInitOffsetFace.SetRoot(FI);
    }
    if (MES.IsBound(OF))
    {
      OF = TopoDS::Face(MES(OF));
      // A removed face is in aLFaces for the intersections only, and keeps
      // the image SetFaces gave it: its enlarged face's splits are no offset
      // face. They are there when the face that stays is alone beside it --
      // a box down to its bottom, the Intersection join -- and binding them
      // threw (BRepAlgo_Image::Bind). It goes the way a removed face goes
      // otherwise, its edges recorded and nothing bound.
      if (IMOE.HasImage(OF) && !myFaces.Contains(FI))
      {
        // The pieces the loops made, that is. Of a shape of planes alone the
        // pieces are the ones BuildSplitsOfExtendedFaces has made and chosen,
        // and a face there may stand off its own offset altogether and
        // rightly: beside a notch that closes, or a neighbour moved further
        // than it (a prism of an L, the wall of its notch moved 5 and the
        // rest 1: 343 for 441; OCCT's tests offset shape_type_i_c V4).
        const bool isByLoops = !(myJoin == GeomAbs_Intersection && myInter && myIsPlanar);
        const NCollection_List<TopoDS_Shape> LOFE =
          pOffset && isByLoops ? PiecesOnTheFace(pOffset->Face(), IMOE.Image(OF)) : IMOE.Image(OF);
        myInitOffsetFace.Bind(FI, LOFE);
        SHOW_TOPO_SHAPE(FI, "FI1_", LOFE);
        if (LOFE.Extent() < IMOE.Image(OF).Extent())
        {
          NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aMKept;
          for (itLF.Initialize(LOFE); itLF.More(); itLF.Next())
          {
            aMKept.Add(itLF.Value());
          }
          for (itLF.Initialize(IMOE.Image(OF)); itLF.More(); itLF.Next())
          {
            if (!aMKept.Contains(itLF.Value()))
            {
              for (Exp2.Init(itLF.Value(), TopAbs_EDGE); Exp2.More(); Exp2.Next())
              {
                aEdgesDropped.Add(Exp2.Current());
              }
            }
          }
        }
        for (itLF.Initialize(LOFE); itLF.More(); itLF.Next())
        {
          for (Exp2.Init(itLF.Value(), TopAbs_EDGE); Exp2.More(); Exp2.Next())
          {
            aEdgesKept.Add(Exp2.Current());
          }
        }
        for (itLF.Initialize(LOFE); itLF.More(); itLF.Next())
        {
          const TopoDS_Shape& OFE = itLF.Value();
          myImageOffset.SetRoot(OFE);
          NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> View;
          for (Exp2.Init(OFE.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp2.More(); Exp2.Next())
          {
            const TopoDS_Edge& COE = TopoDS::Edge(Exp2.Current());

            myAsDes->Add(OFE, COE);
            if (View.Add(COE))
            {
              if (!myAsDes->HasDescendant(COE))
              {
                TopoDS_Vertex CV1, CV2;
                TopExp::Vertices(COE, CV1, CV2);
                if (!CV1.IsNull())
                {
                  myAsDes->Add(COE, CV1.Oriented(TopAbs_FORWARD));
                }
                if (!CV2.IsNull())
                {
                  myAsDes->Add(COE, CV2.Oriented(TopAbs_REVERSED));
                }
              }
            }
          }
        }
      }
      else
      {
        if (aMFDone.Contains(OF))
        {
          continue;
        }
        //
        SHOW_TOPO_SHAPE(FI, "FI2_");
        if (!myInitOffsetFace.HasImage(FI))
        {
          myInitOffsetFace.Bind(FI, OF);
          myImageOffset.SetRoot(OF);
          SHOW_TOPO_SHAPE(OF, "OF2_");
        }
        const NCollection_List<TopoDS_Shape>& LE = AsDes->Descendant(OF);
        for (itLF.Initialize(LE); itLF.More(); itLF.Next())
        {
          const TopoDS_Edge& OE = TopoDS::Edge(itLF.Value());
          if (IMOE.HasImage(OE))
          {
            const NCollection_List<TopoDS_Shape>&    LOE = IMOE.Image(OE);
            NCollection_List<TopoDS_Shape>::Iterator itLOE(LOE);
            for (; itLOE.More(); itLOE.Next())
            {
              TopoDS_Shape       aLocalShape = itLOE.Value().Oriented(OE.Orientation());
              const TopoDS_Edge& COE         = TopoDS::Edge(aLocalShape);
              //              const TopoDS_Edge& COE =
              //              TopoDS::Edge(itLOE.Value().Oriented(OE.Orientation()));
              myAsDes->Add(OF, COE);

              if (!myAsDes->HasDescendant(COE))
              {
                TopoDS_Vertex CV1, CV2;
                TopExp::Vertices(COE, CV1, CV2);
                if (!CV1.IsNull())
                {
                  myAsDes->Add(COE, CV1.Oriented(TopAbs_FORWARD));
                }
                if (!CV2.IsNull())
                {
                  myAsDes->Add(COE, CV2.Oriented(TopAbs_REVERSED));
                }
              }
            }
          }
          else
          {
            myAsDes->Add(OF, OE);

            const NCollection_List<TopoDS_Shape>& LV = AsDes->Descendant(OE);
            myAsDes->Add(OE, LV);
          }
        }
      }
    }
    else
    {
      SHOW_TOPO_SHAPE(FI, "FI3_");
      if (!myInitOffsetFace.HasImage(FI))
      {
        myInitOffsetFace.Bind(FI, OF);
        SHOW_TOPO_SHAPE(OF, "OF3_");
        myImageOffset.SetRoot(OF);
      }
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> View;
      for (Exp2.Init(OF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp2.More(); Exp2.Next())
      {

        const TopoDS_Edge& COE = TopoDS::Edge(Exp2.Current());
        myAsDes->Add(OF, COE);

        if (View.Add(Exp2.Current()))
        {
          if (!myAsDes->HasDescendant(COE))
          {
            TopoDS_Vertex CV1, CV2;
            TopExp::Vertices(COE, CV1, CV2);
            if (!CV1.IsNull())
            {
              myAsDes->Add(COE, CV1.Oriented(TopAbs_FORWARD));
            }
            if (!CV2.IsNull())
            {
              myAsDes->Add(COE, CV2.Oriented(TopAbs_REVERSED));
            }
          }
        }
      }
    }
  }
  //  Modified by skv - Tue Mar 15 16:20:43 2005
  // Add methods for supporting history.
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aMapEdges;

  for (NCollection_List<TopoDS_Shape>::Iterator it(aLFaces); it.More(); it.Next())
  {
    const TopoDS_Shape& aFaceRef = it.Value();
    Exp2.Init(aFaceRef.Oriented(TopAbs_FORWARD), TopAbs_EDGE);

    for (; Exp2.More(); Exp2.Next())
    {
      const TopoDS_Shape& anEdgeRef = Exp2.Current();

      if (aMapEdges.Add(anEdgeRef))
      {
        myInitOffsetEdge.SetRoot(anEdgeRef);
        if (Build.IsBound(anEdgeRef))
        {
          TopoDS_Shape aNewShape = Build(anEdgeRef);

          if (aNewShape.ShapeType() == TopAbs_EDGE)
          {
            if (IMOE.HasImage(aNewShape))
            {
              const NCollection_List<TopoDS_Shape>& aListNewE = IMOE.Image(aNewShape);

              myInitOffsetEdge.Bind(anEdgeRef, aListNewE);
            }
            else
            {
              myInitOffsetEdge.Bind(anEdgeRef, aNewShape);
            }
          }
          else
          { // aNewShape != TopAbs_EDGE
            NCollection_List<TopoDS_Shape> aListNewEdge;

            for (ExpC.Init(aNewShape, TopAbs_EDGE); ExpC.More(); ExpC.Next())
            {
              const TopoDS_Shape& aResEdge = ExpC.Current();

              if (IMOE.HasImage(aResEdge))
              {
                const NCollection_List<TopoDS_Shape>&    aListNewE = IMOE.Image(aResEdge);
                NCollection_List<TopoDS_Shape>::Iterator aNewEIter(aListNewE);

                for (; aNewEIter.More(); aNewEIter.Next())
                {
                  aListNewEdge.Append(aNewEIter.Value());
                }
              }
              else
              {
                aListNewEdge.Append(aResEdge);
              }
            }

            myInitOffsetEdge.Bind(anEdgeRef, aListNewEdge);
          }
        }
        else
        { // Free boundary.
          const BRepOffset_Offset* pOffset  = MapSF.Seek(aFaceRef);
          TopoDS_Shape             aNewEdge = pOffset ? pOffset->Generated(anEdgeRef) : anEdgeRef;

          if (MES.IsBound(aNewEdge))
          {
            aNewEdge = MES(aNewEdge);
          }

          if (IMOE.HasImage(aNewEdge))
          {
            const NCollection_List<TopoDS_Shape>& aListNewE = IMOE.Image(aNewEdge);

            myInitOffsetEdge.Bind(anEdgeRef, aListNewE);
          }
          else
          {
            myInitOffsetEdge.Bind(anEdgeRef, aNewEdge);
          }
        }
      }
    }
  }
  //  Modified by skv - Tue Mar 15 16:20:43 2005

  //---------------------------
  // MAJ SD. for caps
  //---------------------------
  // NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> View;
  Message_ProgressScope aPSHist2(aPSOuter.Next(aSteps(BuildOffsetByInter_FillHistoryForDeepenings)),
                                 "Fill history for deepening faces",
                                 myFaces.Extent());
  for (i = 1; i <= myFaces.Extent(); i++, aPSHist2.Next())
  {
    if (!aPSHist2.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    const TopoDS_Shape&                   Cork = myFaces(i);
    const NCollection_List<TopoDS_Shape>& LE   = AsDes->Descendant(Cork);
    for (itLF.Initialize(LE); itLF.More(); itLF.Next())
    {
      const TopoDS_Edge& OE = TopoDS::Edge(itLF.Value());
      if (IMOE.HasImage(OE))
      {
        const NCollection_List<TopoDS_Shape>&    LOE = IMOE.Image(OE);
        NCollection_List<TopoDS_Shape>::Iterator itLOE(LOE);
        for (; itLOE.More(); itLOE.Next())
        {
          const TopoDS_Edge& COE = TopoDS::Edge(itLOE.Value());
          if (aEdgesDropped.Contains(COE) && !aEdgesKept.Contains(COE))
          {
            SHOW_TOPO_SHAPE(COE, "RimEdgeOfDropped");
            continue;
          }
          myAsDes->Add(Cork, COE.Oriented(OE.Orientation()));

          if (!myAsDes->HasDescendant(COE))
          {
            TopoDS_Vertex CV1, CV2;
            TopExp::Vertices(COE, CV1, CV2);
            if (!CV1.IsNull())
            {
              myAsDes->Add(COE, CV1.Oriented(TopAbs_FORWARD));
            }
            if (!CV2.IsNull())
            {
              myAsDes->Add(COE, CV2.Oriented(TopAbs_REVERSED));
            }
          }
        }
      }
      else
      {
        myAsDes->Add(Cork, OE);
        if (AsDes->HasDescendant(OE))
        {
          myAsDes->Add(OE, AsDes->Descendant(OE));
        }
      }
    }
  }

#ifdef OCCT_DEBUG
  DEBVerticesControl(COES, myAsDes);
  if (ChronBuild)
    Clock.Show();
#endif
}

//=================================================================================================

void BRepOffset_MakeOffset::ReplaceRoots()
{
  // Replace the artificial faces and edges in InitOffset maps with the original ones.
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> View;
  // The faces closing a removed face's tangent edge come from that edge
  // (BRepOffset_Analyse::TreatTangentCaps): the wall, the one ancestor of the
  // edge replacing it in the removed face, and the strip, the edge's second.
  for (int i = 1; i <= myFaces.Extent(); ++i)
  {
    const TopoDS_Face& aCF = TopoDS::Face(myFaces(i));
    for (TopExp_Explorer anExpE(aCF, TopAbs_EDGE); anExpE.More(); anExpE.Next())
    {
      const TopoDS_Edge& aE  = TopoDS::Edge(anExpE.Current());
      const TopoDS_Edge& aEW = myAnalyse.EdgeReplacement(aCF, aE);
      if (aEW.IsSame(aE) || !myAnalyse.HasAncestor(aEW) || !myAnalyse.HasAncestor(aE))
      {
        continue;
      }
      // The strip, when the kept face is not its own tangent plane.
      const NCollection_List<TopoDS_Shape>& aLA = myAnalyse.Ancestors(aE);
      const TopoDS_Shape aWall  = myAnalyse.Ancestors(aEW).First();
      const TopoDS_Shape aStrip = aLA.Extent() == 2 ? aLA.Last() : TopoDS_Shape();
      for (const TopoDS_Shape& aF : {aWall, aStrip})
      {
        if (aF.IsNull())
        {
          continue;
        }
        if (!myInitOffsetFace.HasImage(aF))
        {
          continue;
        }
        if (!myInitOffsetFace.HasImage(aE))
        {
          myInitOffsetFace.ReplaceRoot(aF, aE);
          continue;
        }
        // The edge is a root already: one root, both faces' images.
        const NCollection_List<TopoDS_Shape> aLI = myInitOffsetFace.Image(aF);
        myInitOffsetFace.Add(aE, aLI);
        myInitOffsetFace.RemoveRoot(aF);
      }
    }
  }
  for (TopExp_Explorer anExpF(myFaceComp, TopAbs_EDGE); anExpF.More(); anExpF.Next())
  {
    const TopoDS_Shape& aF = anExpF.Current();
    for (TopExp_Explorer anExpE(aF, TopAbs_EDGE); anExpE.More(); anExpE.Next())
    {
      const TopoDS_Shape& aE = anExpE.Current();
      if (!View.Add(aE))
      {
        continue;
      }

      TopoDS_Shape aFGen = myAnalyse.Generated(aE);
      if (aFGen.IsNull())
      {
        continue;
      }

      myInitOffsetFace.ReplaceRoot(aFGen, aE);

      for (TopoDS_Iterator itV(aE); itV.More(); itV.Next())
      {
        const TopoDS_Shape& aV = itV.Value();
        if (!View.Add(aV))
        {
          continue;
        }

        TopoDS_Shape aEGen = myAnalyse.Generated(aV);
        if (aEGen.IsNull())
        {
          continue;
        }

        myInitOffsetEdge.ReplaceRoot(aEGen, aV);
      }
    }
  }
}

//=======================================================================
// function : BuildFaceComp
// purpose  : Make a compound containing actual faces (including planar faces instead of their
// originals)
//=======================================================================
void BRepOffset_MakeOffset::BuildFaceComp()
{
  BRep_Builder aBB;
  aBB.MakeCompound(myFaceComp);
  TopExp_Explorer anExplo(myShape, TopAbs_FACE);
  for (; anExplo.More(); anExplo.Next())
  {
    TopoDS_Shape        aFace     = anExplo.Current();
    TopAbs_Orientation  anOr      = aFace.Orientation();
    const TopoDS_Shape* aPlanface = myFacePlanfaceMap.Seek(aFace);
    if (aPlanface)
    {
      aFace = *aPlanface;
    }
    aBB.Add(myFaceComp, aFace.Oriented(anOr));
  }
}

//! The keys of <theMap> in the order of <theOrder> (the sub-shapes of the
//! shape being offset, from TopExp::MapShapes), keys it does not hold last.
//! A DataMap iterates in hash order, and a shape's hash is its TShape's
//! address: the offsets would be put in another order on every run, and the
//! result depends on that order (FreeCAD docs/TransactionLog.md sec 27.88).
static std::vector<TopoDS_Shape> orderedKeys(
  const NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theMap,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>&                theOrder)
{
  std::vector<std::pair<int, TopoDS_Shape>> aKeys;
  aKeys.reserve(theMap.Extent());
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>::Iterator anIt(
    theMap);
  for (; anIt.More(); anIt.Next())
  {
    const int anIndex = theOrder.FindIndex(anIt.Key());
    aKeys.emplace_back(anIndex == 0 ? INT_MAX : anIndex, anIt.Key());
  }
  std::stable_sort(aKeys.begin(),
                   aKeys.end(),
                   [](const std::pair<int, TopoDS_Shape>& theA,
                      const std::pair<int, TopoDS_Shape>& theB) { return theA.first < theB.first; });
  std::vector<TopoDS_Shape> aResult;
  aResult.reserve(aKeys.size());
  for (const std::pair<int, TopoDS_Shape>& aKey : aKeys)
  {
    aResult.push_back(aKey.second);
  }
  return aResult;
}

//=================================================================================================

//! True when every piece of <theE> runs on its curve under its parameters,
//! within the tolerances (ToContext's new edge for a face's offset edge, the
//! same section approximated again); each piece without a pcurve on <theF>
//! -- the tube of <theE> -- is then given theE's, its tolerance grown to
//! cover the two curves' gap.
static bool piecesOnTheEdgeCurve(const TopoDS_Edge&                    theE,
                                 const NCollection_List<TopoDS_Shape>& thePieces,
                                 const TopoDS_Face&                    theF)
{
  double                  aF, aL;
  occ::handle<Geom_Curve> aC = BRep_Tool::Curve(theE, aF, aL);
  if (aC.IsNull() || thePieces.IsEmpty())
  {
    return false;
  }
  const double         aTolE = BRep_Tool::Tolerance(theE);
  NCollection_List<double> aTols;
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(thePieces); anIt.More(); anIt.Next())
  {
    if (anIt.Value().ShapeType() != TopAbs_EDGE)
    {
      return false;
    }
    const TopoDS_Edge&      aP = TopoDS::Edge(anIt.Value());
    double                  aFP, aLP;
    occ::handle<Geom_Curve> aCP = BRep_Tool::Curve(aP, aFP, aLP);
    if (aCP.IsNull() || aFP < aF - Precision::PConfusion() || aLP > aL + Precision::PConfusion())
    {
      return false;
    }
    const double aTolP = BRep_Tool::Tolerance(aP);
    double       aGap  = 0.;
    for (int k = 0; k <= 8; k++)
    {
      const double aT = aFP + 0.125 * k * (aLP - aFP);
      aGap            = std::max(aGap, aCP->Value(aT).Distance(aC->Value(aT)));
    }
    if (aGap > std::max(aTolP, aTolE))
    {
      return false;
    }
    aTols.Append(std::max(aTolP, aGap + aTolE));
  }
  double                    aFC, aLC;
  occ::handle<Geom2d_Curve> aPC = BRep_Tool::CurveOnSurface(theE, theF, aFC, aLC);
  if (aPC.IsNull())
  {
    return false;
  }
  occ::handle<Geom2d_Curve> aPC2;
  if (BRep_Tool::IsClosed(theE, theF))
  {
    aPC2 = BRep_Tool::CurveOnSurface(TopoDS::Edge(theE.Reversed()), theF, aFC, aLC);
  }
  BRep_Builder                       aBB;
  NCollection_List<double>::Iterator aTolIt(aTols);
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(thePieces); anIt.More();
       anIt.Next(), aTolIt.Next())
  {
    TopoDS_Edge aP       = TopoDS::Edge(anIt.Value());
    bool        isStored = false;
    double      aF2, aL2;
    if (!BRep_Tool::CurveOnSurface(aP, theF, aF2, aL2, &isStored).IsNull() && isStored)
    {
      continue;
    }
    // the piece's curve runs the edge's way: its pcurves go the same way round
    aP.Orientation(theE.Orientation());
    if (aPC2.IsNull())
    {
      aBB.UpdateEdge(aP, aPC, theF, aTolIt.Value());
    }
    else
    {
      aBB.UpdateEdge(aP, aPC, aPC2, theF, aTolIt.Value());
    }
    TopoDS_Vertex aV1, aV2;
    TopExp::Vertices(aP, aV1, aV2);
    if (!aV1.IsNull())
    {
      aBB.UpdateVertex(aV1, aTolIt.Value());
    }
    if (!aV2.IsNull())
    {
      aBB.UpdateVertex(aV2, aTolIt.Value());
    }
  }
  return true;
}

//=================================================================================================

void BRepOffset_MakeOffset::BuildOffsetByArc(const Message_ProgressRange& theRange)
{
#ifdef OCCT_DEBUG
  if (ChronBuild)
  {
    std::cout << " CONSTRUCTION OF OFFSETS :" << std::endl;
    Clock.Reset();
    Clock.Start();
  }
#endif

  TopExp_Explorer                                        Exp;
  NCollection_List<TopoDS_Shape>::Iterator               itLF;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> Done;
  Message_ProgressScope                                  aPSOuter(theRange, nullptr, 10);
  // (none of this computation's is there: each takes its own away as it
  // leaves MakeOffsetShape(); the second net)
  forgetEdgesAcrossTurnedFaces(this);
  //--------------------------------------------------------
  // Construction of faces parallel to initial faces
  //--------------------------------------------------------
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher> MapSF;
  MakeOffsetFaces(MapSF, aPSOuter.Next());
  if (myError != BRepOffset_NoError)
  {
    return;
  }
  //--------------------------------------------------------
  // Construction of tubes on edge.
  //--------------------------------------------------------
  ChFiDS_TypeOfConcavity OT = ChFiDS_Convex;
  if (myOffset < 0.)
  {
    OT = ChFiDS_Concave;
  }

  Message_ProgressScope aPS1(aPSOuter.Next(4), "Constructing tubes on edges", 1, true);
  for (Exp.Init(myFaceComp, TopAbs_EDGE); Exp.More(); Exp.Next(), aPS1.Next())
  {
    if (!aPS1.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    const TopoDS_Edge& E = TopoDS::Edge(Exp.Current());
    if (Done.Add(E))
    {
      const NCollection_List<TopoDS_Shape>& Anc = myAnalyse.Ancestors(E);
      if (Anc.Extent() == 2)
      {
        const NCollection_List<BRepOffset_Interval>& L = myAnalyse.Type(E);
        if (!L.IsEmpty() && L.First().Type() == OT)
        {
          double CurOffset = myOffset;
          if (myFaceOffset.IsBound(Anc.First()))
          {
            CurOffset = myFaceOffset(Anc.First());
          }
          TopoDS_Shape aLocalShapeGen = MapSF(Anc.First()).Generated(E);
          TopoDS_Edge  EOn1           = TopoDS::Edge(aLocalShapeGen);
          aLocalShapeGen              = MapSF(Anc.Last()).Generated(E);
          TopoDS_Edge EOn2            = TopoDS::Edge(aLocalShapeGen);
          //          TopoDS_Edge EOn1 = TopoDS::Edge(MapSF(Anc.First()).Generated(E));
          //          TopoDS_Edge EOn2 = TopoDS::Edge(MapSF(Anc.Last()) .Generated(E));
          // find if exits tangent edges in the original shape
          TopoDS_Edge   E1f, E1l;
          TopoDS_Vertex V1f, V1l;
          TopExp::Vertices(E, V1f, V1l);
          NCollection_List<TopoDS_Shape> TangE;
          myAnalyse.TangentEdges(E, V1f, TangE);
          // find if the pipe on the tangent edges are soon created.
          NCollection_List<TopoDS_Shape>::Iterator itl(TangE);
          bool                                     Find = false;
          for (; itl.More() && !Find; itl.Next())
          {
            if (MapSF.IsBound(itl.Value()))
            {
              TopoDS_Shape aLocalShape = MapSF(itl.Value()).Generated(V1f);
              E1f                      = TopoDS::Edge(aLocalShape);
              //              E1f  = TopoDS::Edge(MapSF(itl.Value()).Generated(V1f));
              Find = true;
            }
          }
          TangE.Clear();
          myAnalyse.TangentEdges(E, V1l, TangE);
          // find if the pipe on the tangent edges are soon created.
          itl.Initialize(TangE);
          Find = false;
          for (; itl.More() && !Find; itl.Next())
          {
            if (MapSF.IsBound(itl.Value()))
            {
              TopoDS_Shape aLocalShape = MapSF(itl.Value()).Generated(V1l);
              E1l                      = TopoDS::Edge(aLocalShape);
              //              E1l  = TopoDS::Edge(MapSF(itl.Value()).Generated(V1l));
              Find = true;
            }
          }
          BRepOffset_Offset OF(E, EOn1, EOn2, CurOffset, E1f, E1l);
          MapSF.Bind(E, OF);
        }
      }
      else
      {
        // ----------------------
        // free border.
        // ----------------------
        TopoDS_Shape aLocalShape = MapSF(Anc.First()).Generated(E);
        TopoDS_Edge  EOn1        = TopoDS::Edge(aLocalShape);
        ///        TopoDS_Edge EOn1 = TopoDS::Edge(MapSF(Anc.First()).Generated(E));
        myInitOffsetEdge.SetRoot(E); // skv: supporting history.
        myInitOffsetEdge.Bind(E, EOn1);
      }
    }
  }

  //--------------------------------------------------------
  // Construction of spheres on vertex.
  //--------------------------------------------------------
  Done.Clear();
  NCollection_List<TopoDS_Shape>::Iterator it;
  Message_ProgressScope aPS2(aPSOuter.Next(4), "Constructing spheres on vertices", 1, true);
  for (Exp.Init(myFaceComp, TopAbs_VERTEX); Exp.More(); Exp.Next(), aPS2.Next())
  {
    if (!aPS2.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    const TopoDS_Vertex& V = TopoDS::Vertex(Exp.Current());
    if (Done.Add(V))
    {
      const NCollection_List<TopoDS_Shape>& LA = myAnalyse.Ancestors(V);
      NCollection_List<TopoDS_Shape>        LE;
      myAnalyse.Edges(V, OT, LE);

      // A pole's degenerated edge is an ancestor of its vertex and no edge
      // of the corner: an eighth of a ball has three tubes meeting at its
      // pole, and the piece of sphere between them was never built.
      int aNbLA = 0;
      for (it.Initialize(LA); it.More(); it.Next())
      {
        aNbLA += BRep_Tool::Degenerated(TopoDS::Edge(it.Value())) ? 0 : 1;
      }
      if (LE.Extent() >= 3 && LE.Extent() == aNbLA)
      {
        NCollection_List<TopoDS_Shape> LOE;
        //--------------------------------------------------------
        // Return connected edges on tubes.
        //--------------------------------------------------------
        for (it.Initialize(LE); it.More(); it.Next())
        {
          LOE.Append(MapSF(it.Value()).Generated(V).Reversed());
        }
        //----------------------
        // construction sphere.
        //-----------------------
        const NCollection_List<TopoDS_Shape>& LLA       = myAnalyse.Ancestors(LA.First());
        const TopoDS_Shape&                   FF        = LLA.First();
        double                                CurOffset = myOffset;
        if (myFaceOffset.IsBound(FF))
        {
          CurOffset = myFaceOffset(FF);
        }

        BRepOffset_Offset OF(V, LOE, CurOffset);
        MapSF.Bind(V, OF);
      }
      //--------------------------------------------------------------
      // Particular processing if V is at least a free border.
      //-------------------------------------------------------------
      NCollection_List<TopoDS_Shape> LBF;
      myAnalyse.Edges(V, ChFiDS_FreeBound, LBF);
      if (!LBF.IsEmpty())
      {
        bool First = true;
        for (it.Initialize(LE); it.More(); it.Next())
        {
          if (First)
          {
            myInitOffsetEdge.SetRoot(V); // skv: supporting history.
            myInitOffsetEdge.Bind(V, MapSF(it.Value()).Generated(V));
            First = false;
          }
          else
          {
            myInitOffsetEdge.Add(V, MapSF(it.Value()).Generated(V));
          }
        }
      }
    }
  }

  //------------------------------------------------------------
  // Extension of parallel faces to the context.
  // Extended faces are ordered in DS and removed from MapSF.
  //------------------------------------------------------------
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aCutEdges;
  if (!myFaces.IsEmpty())
  {
    ToContext(MapSF, aCutEdges);
    if (myError != BRepOffset_NoError)
    {
      return;
    }
  }

  //------------------------------------------------------
  // MAJ SD.
  //------------------------------------------------------
  ChFiDS_TypeOfConcavity RT = ChFiDS_Concave;
  if (myOffset < 0.)
  {
    RT = ChFiDS_Convex;
  }
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anOrder;
  TopExp::MapShapes(myFaceComp, anOrder);
  for (NCollection_List<TopoDS_Shape>::Iterator aNewIt(myAnalyse.NewFaces()); aNewIt.More();
       aNewIt.Next())
  {
    TopExp::MapShapes(aNewIt.Value(), anOrder);
  }
  const std::vector<TopoDS_Shape> aKeys = orderedKeys(MapSF, anOrder);
  Message_ProgressScope aPS3(aPSOuter.Next(), nullptr, MapSF.Length());
  for (std::vector<TopoDS_Shape>::const_iterator aKeyIt = aKeys.begin(); aKeyIt != aKeys.end();
       ++aKeyIt, aPS3.Next())
  {
    if (!aPS3.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    const TopoDS_Shape&      SI = *aKeyIt;
    const BRepOffset_Offset& SF = MapSF.Find(SI);
    if (SF.Status() == BRepOffset_Reversed || SF.Status() == BRepOffset_Degenerated)
    {
      //------------------------------------------------
      // Degenerated or returned faces are not stored.
      //------------------------------------------------
      continue;
    }

    const TopoDS_Face& OF = SF.Face();
    myInitOffsetFace.Bind(SI, OF);
    SHOW_TOPO_SHAPE(SI, "SI");
    SHOW_TOPO_SHAPE(OF, "OF");
    myInitOffsetFace.SetRoot(SI); // Initial<-> Offset
    myImageOffset.SetRoot(OF);    // FaceOffset root of images

    if (SI.ShapeType() == TopAbs_FACE)
    {
      for (Exp.Init(SI.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
      {
        //--------------------------------------------------------------------
        // To each face are associatedthe edges that restrict that
        // The edges that do not generate tubes or are not tangent
        // to two faces are removed.
        //--------------------------------------------------------------------
        const TopoDS_Edge&                           E = TopoDS::Edge(Exp.Current());
        const NCollection_List<BRepOffset_Interval>& L = myAnalyse.Type(E);
        if (!L.IsEmpty() && L.First().Type() != RT)
        {
          TopAbs_Orientation OO          = E.Orientation();
          TopoDS_Shape       aLocalShape = SF.Generated(E);
          TopoDS_Edge        OE          = TopoDS::Edge(aLocalShape);
          //          TopoDS_Edge        OE  = TopoDS::Edge(It.Value().Generated(E));
          if (aCutEdges.IsBound(OE))
          {
            // In the pieces ToContext cut it in, which the faces beside
            // this one have.
            for (NCollection_List<TopoDS_Shape>::Iterator aCutIt(aCutEdges(OE)); aCutIt.More();
                 aCutIt.Next())
            {
              myAsDes->Add(OF,
                           aCutIt.Value().Oriented(aCutIt.Value().Orientation() == TopAbs_REVERSED
                                                     ? TopAbs::Reverse(OO)
                                                     : OO));
            }
            continue;
          }
          myAsDes->Add(OF, OE.Oriented(OO));
          if (L.First().Type() == ChFiDS_Tangential && myAnalyse.HasAncestor(E))
          {
            for (NCollection_List<TopoDS_Shape>::Iterator anAncIt(myAnalyse.Ancestors(E));
                 anAncIt.More();
                 anAncIt.Next())
            {
              const BRepOffset_Offset* anAcross =
                anAncIt.Value().IsSame(SI) ? nullptr : MapSF.Seek(anAncIt.Value());
              if (anAcross != nullptr
                  && (anAcross->Status() == BRepOffset_Reversed
                      || anAcross->Status() == BRepOffset_Degenerated))
              {
                theEdgesAcrossTurnedFaces.push_back({this, OF, OE});
                break;
              }
            }
          }
        }
      }
    }
    else
    {
      for (Exp.Init(OF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
      {
        // A tube's edge is a face's offset edge too: where ToContext rebuilt
        // that face, the tube has the edge as the face has it. A tube ending
        // at a removed face's tangent edge is not rebuilt, and kept the
        // edge whole beside the face's new one -- the side of #363's grooved
        // cylinder against the kept quarter's tube, its quarter removed
        // outward with the Arc join: each copy free, every face hanging.
        // Only pieces on the edge's own curve, under its parameters, are
        // taken, and given the tube's pcurve of the edge: the face made them
        // with a pcurve on its own surface only.
        const TopAbs_Orientation OO = Exp.Current().Orientation();
        if (aCutEdges.IsBound(Exp.Current())
            && piecesOnTheEdgeCurve(TopoDS::Edge(Exp.Current()), aCutEdges(Exp.Current()), OF))
        {
          for (NCollection_List<TopoDS_Shape>::Iterator aCutIt(aCutEdges(Exp.Current()));
               aCutIt.More();
               aCutIt.Next())
          {
            myAsDes->Add(OF,
                         aCutIt.Value().Oriented(aCutIt.Value().Orientation() == TopAbs_REVERSED
                                                   ? TopAbs::Reverse(OO)
                                                   : OO));
          }
          continue;
        }
        myAsDes->Add(OF, Exp.Current());
      }
    }
  }

#ifdef OCCT_DEBUG
  if (ChronBuild)
    Clock.Show();
#endif
}

//=================================================================================================

void BRepOffset_MakeOffset::SelfInter(
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& /*Modif*/)
{
#ifdef OCCT_DEBUG
  if (ChronBuild)
  {
    std::cout << " AUTODEBOUCLAGE:" << std::endl;
    Clock.Reset();
    Clock.Start();
  }
#endif

  throw Standard_NotImplemented();
}

//=================================================================================================

// The edge on a removed face (the cap) where a tube of radius theR round the
// tangent edge theE meets it: at each point of theE, the circle round it in
// its normal plane meets the cap's surface on the side into the face (the
// face's interior is on the left of its edge, seen along its normal). A
// translated line when the edge is straight and every step is the same; a
// B-spline through the points otherwise. It carries its pcurve on the cap.
// The B-spline runs on past each end of theE, where theE's curve goes on,
// until it has left the cap: at a corner of the cap it is to reach the cap's
// next edge, as the lines and circles do. Ended where theE did, it fell
// short, and the corner of the cap was never cut off. Run on much further
// (twice the radius) it ran past the tube's own surface, and the tube lost
// its edge. Its pcurve is fitted through the points' parameters on the cap:
// the projection of the curve onto a B-spline dome came back with none.
// A pcurve projected onto a periodic surface comes in the surface's own
// period, from 0 on, and the cap may lie in another: half a cylinder from
// -pi/2 to pi/2, the two halves a seam had cut put together again. The
// tube's edge beyond the cap's end at -pi/2 then lay a period off, at
// 3pi/2, the wires of the rim were taken wrong (the removed face's own
// area for a face of the rim), every offset face hung from there and the
// thickness was refused: a plate with a slot, the slot's rounded end
// removed -- the one across the seam, where the other end was made.
// From fix level 5 the pcurve is moved by whole periods to where its
// middle is nearest the middle of the cap.
static void IntoCapPeriod(occ::handle<Geom2d_Curve>&       thePC,
                          const double                     theF,
                          const double                     theL,
                          const occ::handle<Geom_Surface>& theSurf,
                          const TopoDS_Face&               theCap)
{
  if (thePC.IsNull() || BRepOffset_FixLevel() < 5
      || (!theSurf->IsUPeriodic() && !theSurf->IsVPeriodic()))
  {
    return;
  }
  double aU1, aU2, aV1, aV2;
  BRepTools::UVBounds(theCap, aU1, aU2, aV1, aV2);
  const gp_Pnt2d aMid = thePC->Value(0.5 * (theF + theL));
  gp_Vec2d       aShift(0., 0.);
  if (theSurf->IsUPeriodic())
  {
    aShift.SetX(theSurf->UPeriod() * std::round((0.5 * (aU1 + aU2) - aMid.X()) / theSurf->UPeriod()));
  }
  if (theSurf->IsVPeriodic())
  {
    aShift.SetY(theSurf->VPeriod() * std::round((0.5 * (aV1 + aV2) - aMid.Y()) / theSurf->VPeriod()));
  }
  if (aShift.SquareMagnitude() > 0.)
  {
    thePC = occ::down_cast<Geom2d_Curve>(thePC->Translated(aShift));
  }
}

static TopoDS_Edge TangentTubeEdgeOnCap(const TopoDS_Edge&               theE,
                                        const TopoDS_Face&               theCap,
                                        const occ::handle<Geom_Surface>& theSurf,
                                        const double                     theR)
{
  TopoDS_Edge             aResult;
  double                  f, l, f2, l2;
  TopLoc_Location         aLoc;
  occ::handle<Geom_Curve> aC = BRep_Tool::Curve(theE, aLoc, f, l);
  occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(theE, theCap, f2, l2);
  if (aC.IsNull() || aC2d.IsNull())
  {
    return aResult;
  }
  aC = occ::down_cast<Geom_Curve>(aC->Transformed(aLoc.Transformation()));
  const double sF = theCap.Orientation() == TopAbs_REVERSED ? -1. : 1.;
  const double sE = theE.Orientation() == TopAbs_REVERSED ? -1. : 1.;
  const bool   isLine = aC->IsKind(STANDARD_TYPE(Geom_Line));
  const bool isBounded = (theSurf->IsKind(STANDARD_TYPE(Geom_BSplineSurface))
                          || theSurf->IsKind(STANDARD_TYPE(Geom_BezierSurface)))
                         && !theSurf->IsUPeriodic() && !theSurf->IsVPeriodic();
  gp_Pnt2d   aLastUV;
  bool       hasLast = false;
  // The point at u, and its parameters on the cap.
  auto aPoint = [&](const double u, gp_Pnt& thePnt, gp_Pnt2d& theUV) {
    gp_Pnt aP;
    gp_Vec aT;
    aC->D1(u, aP, aT);
    gp_Pnt2d aUV;
    if (u >= f2 - Precision::PConfusion() && u <= l2 + Precision::PConfusion())
    {
      aUV = aC2d->Value(u);
    }
    else
    {
      // Past the pcurve: where the point lies on the cap.
      GeomAPI_ProjectPointOnSurf aProj(aP, theSurf);
      if (aProj.NbPoints() == 0)
      {
        return false;
      }
      double aU, aV;
      aProj.LowerDistanceParameters(aU, aV);
      aUV.SetCoord(aU, aV);
    }
    gp_Pnt aPS;
    gp_Vec aDU, aDV;
    theSurf->D1(aUV.X(), aUV.Y(), aPS, aDU, aDV);
    gp_Vec aN = aDU ^ aDV;
    if (aN.Magnitude() < gp::Resolution() || aT.Magnitude() < gp::Resolution())
    {
      return false;
    }
    const gp_Vec aIn = (aN.Normalized() * sF) ^ (aT.Normalized() * sE);
    if (aIn.Magnitude() < gp::Resolution())
    {
      return false;
    }
    occ::handle<Geom_Circle> aCirc = new Geom_Circle(gp_Ax2(aP, gp_Dir(aT), gp_Dir(aIn)), theR);
    GeomAPI_IntCS            anInt(aCirc, theSurf);
    if (!anInt.IsDone())
    {
      return false;
    }
    int    iBest = 0;
    double aBest = 0.;
    for (int k = 1; k <= anInt.NbPoints(); ++k)
    {
      const double aDot = gp_Vec(aP, anInt.Point(k)).Dot(aIn);
      if (aDot > aBest)
      {
        aBest = aDot;
        iBest = k;
      }
    }
    if (iBest == 0)
    {
      // No point on the surface as it is bounded: on the surface carried on
      // past its bounds, then, by what a B-spline or a Bezier is there, its
      // last span's own. At a corner of a blend that is not square the
      // circle round the end of the blend's end edge passes 0.02 to 0.05
      // outside the long edge beside it (#613's blends, a thickness of
      // 0.5), and the edge on the cap was given up for those two points --
      // which lie past where the next tube's edge crosses it, and are cut
      // off. By Newton's steps from the last point found, or from the
      // point of the edge.
      if (!isBounded)
      {
        return false;
      }
      double aTh     = 0.;
      double aU      = hasLast ? aLastUV.X() : aUV.X();
      double aV      = hasLast ? aLastUV.Y() : aUV.Y();
      bool   isFound = false;
      for (int anIter = 0; anIter < 30 && !isFound; ++anIter)
      {
        gp_Pnt aPC2, aPS2;
        gp_Vec aDC, aSU, aSV;
        aCirc->D1(aTh, aPC2, aDC);
        theSurf->D1(aU, aV, aPS2, aSU, aSV);
        const gp_Vec aF(aPS2, aPC2);
        if (aF.Magnitude() < 1.e-10)
        {
          isFound = true;
          break;
        }
        // C(th) - S(u, v) = 0: three equations, three unknowns
        math_Matrix aJ(1, 3, 1, 3);
        math_Vector aRhs(1, 3), aSol(1, 3);
        for (int k = 1; k <= 3; ++k)
        {
          aJ(k, 1) = aDC.Coord(k);
          aJ(k, 2) = -aSU.Coord(k);
          aJ(k, 3) = -aSV.Coord(k);
          aRhs(k)  = -aF.Coord(k);
        }
        math_Gauss aGauss(aJ);
        if (!aGauss.IsDone())
        {
          break;
        }
        aGauss.Solve(aRhs, aSol);
        aTh += aSol(1);
        aU += aSol(2);
        aV += aSol(3);
      }
      if (!isFound)
      {
        return false;
      }
      const gp_Pnt aPF = aCirc->Value(aTh);
      // into the face, and no further off the surface than half the radius
      double aB1, aB2, aB3, aB4;
      theSurf->Bounds(aB1, aB2, aB3, aB4);
      const gp_Pnt aPIn = theSurf->Value(std::min(std::max(aU, aB1), aB2),
                                         std::min(std::max(aV, aB3), aB4));
      if (gp_Vec(aP, aPF).Dot(aIn) <= 0. || aPIn.Distance(aPF) > theR / 2.)
      {
        return false;
      }
      thePnt = aPF;
      theUV.SetCoord(aU, aV);
      return true;
    }
    double aU, aV, aW;
    anInt.Parameters(iBest, aU, aV, aW);
    thePnt = anInt.Point(iBest);
    theUV.SetCoord(aU, aV);
    aLastUV = theUV;
    hasLast = true;
    return true;
  };
  // The points from theF to theL.
  auto aSample = [&](const double                  theF,
                     const double                  theL,
                     NCollection_Array1<gp_Pnt>&   thePnts,
                     NCollection_Array1<gp_Pnt2d>& theUVs,
                     NCollection_Array1<double>&   thePars) {
    const int                aNb = thePnts.Length();
    NCollection_Array1<bool> isMissed(1, aNb);
    int                      aNbMissed = 0;
    for (int i = 1; i <= aNb; ++i)
    {
      thePars(i)  = theF + (theL - theF) * (i - 1) / (aNb - 1);
      isMissed(i) = !aPoint(thePars(i), thePnts(i), theUVs(i));
      aNbMissed += isMissed(i) ? 1 : 0;
    }
    if (aNbMissed == 0)
    {
      return true;
    }
    if (!isBounded || aNbMissed == aNb)
    {
      return false;
    }
    // The points missed, each from the one found next to it: outward from
    // the points found.
    for (int aPass = 0; aPass < 2; ++aPass)
    {
      for (int k = 1; k <= aNb; ++k)
      {
        const int i  = aPass == 0 ? k : aNb + 1 - k;
        const int iN = aPass == 0 ? i - 1 : i + 1;
        if (!isMissed(i) || iN < 1 || iN > aNb || isMissed(iN))
        {
          continue;
        }
        aLastUV = theUVs(iN);
        hasLast = true;
        if (!aPoint(thePars(i), thePnts(i), theUVs(i)))
        {
          return false;
        }
        isMissed(i) = false;
      }
    }
    for (int i = 1; i <= aNb; ++i)
    {
      if (isMissed(i))
      {
        return false;
      }
    }
    return true;
  };
  const int                    aNb = isLine ? 3 : 21;
  NCollection_Array1<gp_Pnt>   aPnts(1, aNb);
  NCollection_Array1<gp_Pnt2d> aUVs(1, aNb);
  NCollection_Array1<double>   aPars(1, aNb);
  if (!aSample(f, l, aPnts, aUVs, aPars))
  {
    return aResult;
  }
  NCollection_Array1<gp_Vec> aSteps(1, aNb);
  for (int i = 1; i <= aNb; ++i)
  {
    aSteps(i) = gp_Vec(aC->Value(aPars(i)), aPnts(i));
  }
  occ::handle<Geom_Curve> aNC;
  bool                    isTranslation = isLine;
  for (int i = 2; i <= aNb && isTranslation; ++i)
  {
    isTranslation = aSteps(i).IsEqual(aSteps(1), Precision::Confusion(), Precision::Angular());
  }
  // A circle whose points all land at one height on its axis and one
  // distance from it -- the equator of a sphere in two domes -- is met in a
  // circle on the same axis. A B-spline through those points, extended with
  // the cap, ran off to 1e16.
  occ::handle<Geom_Circle> aCircle   = occ::down_cast<Geom_Circle>(aC);
  bool                     isCoaxial = !aCircle.IsNull();
  double                   aH = 0., aRho = 0.;
  for (int i = 1; i <= aNb && isCoaxial; ++i)
  {
    const gp_Ax2& anAx = aCircle->Position();
    const gp_Vec  aW(anAx.Location(), aPnts(i));
    const double  h   = aW.Dot(gp_Vec(anAx.Direction()));
    const double  rho = (aW - gp_Vec(anAx.Direction()) * h).Magnitude();
    if (i == 1)
    {
      aH   = h;
      aRho = rho;
    }
    isCoaxial = std::abs(h - aH) < Precision::Confusion()
                && std::abs(rho - aRho) < Precision::Confusion();
  }
  isCoaxial = isCoaxial && aRho > Precision::Confusion();
  occ::handle<Geom2d_Curve> aPC;
  if (isTranslation)
  {
    aNC = occ::down_cast<Geom_Curve>(aC->Translated(aSteps(1)));
  }
  else if (isCoaxial)
  {
    gp_Ax2 anAx = aCircle->Position();
    anAx.Translate(gp_Vec(anAx.Direction()) * aH);
    aNC = new Geom_Circle(anAx, aRho);
  }
  else
  {
    // Past each end in steps of an eighth of the radius, until a point is
    // off the cap; a step further. None off within the radius: not at all.
    double aF = f, aL = l;
    if (!aC->IsPeriodic())
    {
      IntTools_FClass2d aClass(theCap, Precision::PConfusion());
      for (int iEnd = 0; iEnd < 2; ++iEnd)
      {
        const double u0 = iEnd == 0 ? f : l;
        gp_Pnt       aP;
        gp_Vec       aT;
        aC->D1(u0, aP, aT);
        const double aStep = (iEnd == 0 ? -1. : 1.) * theR / 8. / aT.Magnitude();
        for (int k = 1; k <= 8; ++k)
        {
          const double u = u0 + k * aStep;
          gp_Pnt       aPk;
          gp_Pnt2d     aUVk;
          if (u < aC->FirstParameter() || u > aC->LastParameter() || !aPoint(u, aPk, aUVk))
          {
            break;
          }
          if (aClass.Perform(aUVk) == TopAbs_OUT)
          {
            const double aEnd = std::min(std::max(u + aStep, aC->FirstParameter()),
                                         aC->LastParameter());
            (iEnd == 0 ? aF : aL) = aEnd;
            break;
          }
        }
      }
    }
    const int aNbX = 21 + (aF < f ? 4 : 0) + (aL > l ? 4 : 0);
    NCollection_Array1<gp_Pnt>          aPntsX(1, aNbX);
    NCollection_Array1<gp_Pnt2d>        aUVsX(1, aNbX);
    NCollection_Array1<double>          aParsX(1, aNbX);
    const bool isLonger = aNbX > 21 && aSample(aF, aL, aPntsX, aUVsX, aParsX);
    const NCollection_Array1<gp_Pnt>&   aPntsB   = isLonger ? aPntsX : aPnts;
    const NCollection_Array1<gp_Pnt2d>& aUVsB    = isLonger ? aUVsX : aUVs;
    const NCollection_Array1<double>&   aParsB   = isLonger ? aParsX : aPars;
    GeomAPI_PointsToBSpline anApprox(aPntsB, aParsB, 3, 8, GeomAbs_C2, Precision::Confusion());
    if (!anApprox.IsDone())
    {
      return aResult;
    }
    aNC = anApprox.Curve();
    // Not on a periodic surface: there the points' parameters may jump at
    // the seam. Fitted in 3D, in the plane z = 0: the 2D fit takes its own
    // parameters, from 0 to 1, whatever it is given.
    if (!theSurf->IsUPeriodic() && !theSurf->IsVPeriodic())
    {
      NCollection_Array1<gp_Pnt> aUVPnts(1, aUVsB.Length());
      for (int i = 1; i <= aUVsB.Length(); ++i)
      {
        aUVPnts(i) = gp_Pnt(aUVsB(i).X(), aUVsB(i).Y(), 0.);
      }
      GeomAPI_PointsToBSpline anApprox2d(aUVPnts,
                                         aParsB,
                                         3,
                                         8,
                                         GeomAbs_C2,
                                         Precision::PConfusion());
      if (anApprox2d.IsDone())
      {
        aPC = GeomAPI::To2d(anApprox2d.Curve(), gp_Pln(gp::XOY()));
      }
    }
  }
  BRepLib_MakeEdge aME(aNC, f, l);
  if (!aME.IsDone())
  {
    return aResult;
  }
  aResult     = aME.Edge();
  double aTol = Precision::Confusion();
  if (aPC.IsNull())
  {
    aPC = GeomProjLib::Curve2d(aNC, f, l, theSurf);
    IntoCapPeriod(aPC, f, l, theSurf, theCap);
  }
  else
  {
    // The curve and its pcurve go through the same points at the same
    // parameters; between them they part by what the two fits differ.
    for (int i = 0; i <= 50; ++i)
    {
      const double   u   = f + (l - f) * i / 50.;
      const gp_Pnt2d aUV = aPC->Value(u);
      aTol = std::max(aTol, 1.1 * aNC->Value(u).Distance(theSurf->Value(aUV.X(), aUV.Y())));
    }
  }
  if (!aPC.IsNull())
  {
    BRep_Builder().UpdateEdge(aResult, aPC, theCap, aTol);
  }
  return aResult;
}

// The arc on a removed face (the cap) of the sphere of radius theR round the
// vertex theV, from theA to theB: where the sphere meets the cap's surface.
// It carries its pcurve on the cap.
// Built point by point, as the tube's edge above: in each plane through the
// cap's normal at theV, turned from theA's to theB's the short way, the
// circle round theV meets the cap. The section of the sphere and the surface
// comes in as many lines as the intersection cares to cut it in, and where
// they join depends on how the shape lies: theA and theB on two of them, no
// arc was found -- a filleted box turned in space, its fillet removed, came
// back a valid solid of 459.398 for 405.903.
static TopoDS_Edge TangentCornerArcOnCap(const TopoDS_Vertex&             theV,
                                         const TopoDS_Vertex&             theA,
                                         const TopoDS_Vertex&             theB,
                                         const TopoDS_Face&               theCap,
                                         const occ::handle<Geom_Surface>& theSurf,
                                         const double                     theR)
{
  TopoDS_Edge  aResult;
  const gp_Pnt aPV = BRep_Tool::Pnt(theV);
  const gp_Pnt aPA = BRep_Tool::Pnt(theA);
  const gp_Pnt aPB = BRep_Tool::Pnt(theB);
  GeomAPI_ProjectPointOnSurf aPrV(aPV, theSurf);
  if (aPrV.NbPoints() == 0)
  {
    return aResult;
  }
  double aU, aV;
  aPrV.LowerDistanceParameters(aU, aV);
  gp_Pnt aPS;
  gp_Vec aDU, aDV;
  theSurf->D1(aU, aV, aPS, aDU, aDV);
  gp_Vec aN = aDU ^ aDV;
  if (aN.Magnitude() < gp::Resolution())
  {
    return aResult;
  }
  aN.Normalize();
  const gp_Vec aVA(aPV, aPA), aVB(aPV, aPB);
  gp_Vec       aDA = aVA - aN * aVA.Dot(aN), aDB = aVB - aN * aVB.Dot(aN);
  if (aDA.Magnitude() < gp::Resolution() || aDB.Magnitude() < gp::Resolution())
  {
    return aResult;
  }
  aDA.Normalize();
  aDB.Normalize();
  const double aTheta = std::atan2(aDA.Crossed(aDB).Dot(aN), aDA.Dot(aDB));
  if (std::abs(aTheta) < Precision::Angular())
  {
    return aResult;
  }
  const int                  aNb = 21;
  NCollection_Array1<gp_Pnt> aPnts(1, aNb);
  NCollection_Array1<gp_Pnt> aUVs(1, aNb);
  NCollection_Array1<double> aPars(1, aNb);
  bool                       hasUVs = !theSurf->IsUPeriodic() && !theSurf->IsVPeriodic();
  for (int i = 1; i <= aNb; ++i)
  {
    const double aT = double(i - 1) / (aNb - 1);
    aPars(i)        = aT;
    if (i == 1 || i == aNb)
    {
      aPnts(i) = i == 1 ? aPA : aPB;
      GeomAPI_ProjectPointOnSurf aPrE(aPnts(i), theSurf);
      if (aPrE.NbPoints() == 0)
      {
        hasUVs = false;
        continue;
      }
      double aUE, aVE;
      aPrE.LowerDistanceParameters(aUE, aVE);
      aUVs(i) = gp_Pnt(aUE, aVE, 0.);
      continue;
    }
    const gp_Vec aW = aDA * std::cos(aTheta * aT) + (aN ^ aDA) * std::sin(aTheta * aT);
    occ::handle<Geom_Circle> aCirc =
      new Geom_Circle(gp_Ax2(aPV, gp_Dir(aW ^ aN), gp_Dir(aW)), theR);
    GeomAPI_IntCS anInt(aCirc, theSurf);
    if (!anInt.IsDone())
    {
      return aResult;
    }
    int    iBest = 0;
    double aBest = 0.;
    for (int k = 1; k <= anInt.NbPoints(); ++k)
    {
      const double aDot = gp_Vec(aPV, anInt.Point(k)).Dot(aW);
      if (aDot > aBest)
      {
        aBest = aDot;
        iBest = k;
      }
    }
    if (iBest == 0)
    {
      return aResult;
    }
    aPnts(i) = anInt.Point(iBest);
    double aUI, aVI, aWI;
    anInt.Parameters(iBest, aUI, aVI, aWI);
    aUVs(i) = gp_Pnt(aUI, aVI, 0.);
  }
  GeomAPI_PointsToBSpline anApprox(aPnts, aPars, 3, 8, GeomAbs_C2, Precision::Confusion());
  if (!anApprox.IsDone())
  {
    return aResult;
  }
  const occ::handle<Geom_Curve> aL = anApprox.Curve();
  BRepLib_MakeEdge              aME(aL, theA, theB, 0., 1.);
  if (!aME.IsDone())
  {
    return aResult;
  }
  aResult = aME.Edge();
  // Its pcurve fitted through the points' parameters on the cap, as the
  // tube's edge's: the projection onto a B-spline dome gave none, and the
  // section was oriented on a null curve.
  occ::handle<Geom2d_Curve> aPC;
  double                    aTol = Precision::Confusion();
  if (hasUVs)
  {
    GeomAPI_PointsToBSpline anApprox2d(aUVs, aPars, 3, 8, GeomAbs_C2, Precision::PConfusion());
    if (anApprox2d.IsDone())
    {
      aPC = GeomAPI::To2d(anApprox2d.Curve(), gp_Pln(gp::XOY()));
      for (int i = 0; i <= 50; ++i)
      {
        const gp_Pnt2d aUV = aPC->Value(i / 50.);
        aTol = std::max(aTol, 1.1 * aL->Value(i / 50.).Distance(theSurf->Value(aUV.X(), aUV.Y())));
      }
    }
  }
  if (aPC.IsNull())
  {
    aPC = GeomProjLib::Curve2d(aL, 0., 1., theSurf);
    IntoCapPeriod(aPC, 0., 1., theSurf, theCap);
  }
  if (!aPC.IsNull())
  {
    BRep_Builder().UpdateEdge(aResult, aPC, theCap, aTol);
  }
  return aResult;
}

// The curve a plane cuts a removed face's surface in, between two vertices,
// as an edge with its pcurve on the removed face.
static TopoDS_Edge CapEdgeInPlane(const gp_Pln&                    thePln,
                                  const TopoDS_Vertex&             theV1,
                                  const TopoDS_Vertex&             theV2,
                                  const TopoDS_Face&               theCap,
                                  const occ::handle<Geom_Surface>& theSurf,
                                  const double                     theTol)
{
  TopoDS_Edge  aResult;
  const gp_Pnt aP1 = BRep_Tool::Pnt(theV1), aP2 = BRep_Tool::Pnt(theV2);
  if (aP1.Distance(aP2) < theTol)
  {
    return aResult;
  }
  // The straight line between the two, where it lies on the surface (a
  // cylinder's generatrix): the plane holds it by three points, a hair off
  // the axis, and the section of the two is then no line.
  NCollection_List<occ::handle<Geom_Curve>> aCurves;
  {
    bool                       isStraight = true;
    GeomAPI_ProjectPointOnSurf aProj;
    for (int k = 1; k <= 7 && isStraight; ++k)
    {
      const gp_Pnt aP = aP1.Translated(gp_Vec(aP1, aP2) * (k / 8.));
      aProj.Init(aP, theSurf);
      isStraight = aProj.NbPoints() > 0 && aProj.LowerDistance() < theTol;
    }
    if (isStraight)
    {
      aCurves.Append(new Geom_Line(aP1, gp_Dir(gp_Vec(aP1, aP2))));
    }
  }
  if (aCurves.IsEmpty())
  {
    GeomAPI_IntSS anInt(new Geom_Plane(thePln), theSurf, Precision::Confusion());
    if (!anInt.IsDone())
    {
      return aResult;
    }
    for (int i = 1; i <= anInt.NbLines(); ++i)
    {
      aCurves.Append(anInt.Line(i));
    }
  }
  for (NCollection_List<occ::handle<Geom_Curve>>::Iterator itC(aCurves); itC.More(); itC.Next())
  {
    occ::handle<Geom_Curve> aC = itC.Value();
    while (aC->IsKind(STANDARD_TYPE(Geom_TrimmedCurve)))
    {
      aC = occ::down_cast<Geom_TrimmedCurve>(aC)->BasisCurve();
    }
    GeomAPI_ProjectPointOnCurve aPr1(aP1, aC), aPr2(aP2, aC);
    if (aPr1.NbPoints() == 0 || aPr2.NbPoints() == 0 || aPr1.LowerDistance() > theTol
        || aPr2.LowerDistance() > theTol)
    {
      continue;
    }
    double aF = aPr1.LowerDistanceParameter(), aL = aPr2.LowerDistanceParameter();
    if (aC->IsPeriodic())
    {
      // the shorter way round
      const double aPer = aC->Period();
      aL                = aF + (aL - aF) - aPer * std::round((aL - aF) / aPer);
    }
    if (std::abs(aL - aF) < Precision::PConfusion())
    {
      continue;
    }
    BRepLib_MakeEdge aME = aF < aL ? BRepLib_MakeEdge(aC, theV1, theV2, aF, aL)
                                   : BRepLib_MakeEdge(aC, theV2, theV1, aL, aF);
    if (!aME.IsDone())
    {
      continue;
    }
    const double              aLo = std::min(aF, aL), aHi = std::max(aF, aL);
    occ::handle<Geom2d_Curve> aPC = GeomProjLib::Curve2d(aC, aLo, aHi, theSurf);
    IntoCapPeriod(aPC, aLo, aHi, theSurf, theCap);
    if (aPC.IsNull())
    {
      continue;
    }
    aResult = aME.Edge();
    BRep_Builder().UpdateEdge(aResult, aPC, theCap, Precision::Confusion());
    return aResult;
  }
  return aResult;
}

// A flat face in a plane, bounded by three edges that share their vertices,
// its normal theN.
static TopoDS_Face FlatPatch(const gp_Pnt&      theP,
                             const gp_Dir&      theN,
                             const TopoDS_Edge& theE1,
                             const TopoDS_Edge& theE2,
                             const TopoDS_Edge& theE3)
{
  TopoDS_Face      aResult;
  BRepLib_MakeWire aMW;
  aMW.Add(theE1);
  aMW.Add(theE2);
  aMW.Add(theE3);
  if (!aMW.IsDone() || !BRep_Tool::IsClosed(aMW.Wire()))
  {
    return aResult;
  }
  // every edge as given: one copied to fit would not be the edge its other
  // face has
  for (TopoDS_Iterator anIt(aMW.Wire()); anIt.More(); anIt.Next())
  {
    if (!anIt.Value().IsSame(theE1) && !anIt.Value().IsSame(theE2) && !anIt.Value().IsSame(theE3))
    {
      return aResult;
    }
  }
  BRepLib_MakeFace aMF(gp_Pln(theP, theN), aMW.Wire(), true);
  if (aMF.IsDone())
  {
    aResult = aMF.Face();
  }
  return aResult;
}

// Whether an edge lies in a plane.
static bool IsEdgeInPlane(const TopoDS_Edge& theE, const gp_Pln& thePln, const double theTol)
{
  BRepAdaptor_Curve aC(theE);
  for (int i = 0; i <= 8; ++i)
  {
    const double u = aC.FirstParameter() + (aC.LastParameter() - aC.FirstParameter()) * i / 8.;
    if (thePln.Distance(aC.Value(u)) > theTol)
    {
      return false;
    }
  }
  return true;
}

// A step (BRepOffset_Tool::ExtentFace: straight in its face's parameters,
// from the offset vertex theVOff to the section's end theQ) put into a plane
// through its two ends: the curve the plane cuts the face's surface in,
// with its pcurve. In place, the edge the face and the maps have.
static bool StepIntoPlane(const TopoDS_Edge&   theStep,
                          const TopoDS_Vertex& theVOff,
                          const TopoDS_Vertex& theQ,
                          const gp_Pln&        thePln,
                          const TopoDS_Face&   theFace,
                          const double         theTol)
{
  TopLoc_Location           aLoc;
  occ::handle<Geom_Surface> aS = BRep_Tool::Surface(theFace, aLoc);
  double                    aOldF, aOldL;
  const occ::handle<Geom2d_Curve> anOldPC = BRep_Tool::CurveOnSurface(theStep, theFace, aOldF, aOldL);
  if (aS.IsNull() || anOldPC.IsNull())
  {
    return false;
  }
  aS = occ::down_cast<Geom_Surface>(aS->Transformed(aLoc.Transformation()));
  // from the step's first vertex to its last
  const TopoDS_Vertex aV1    = TopExp::FirstVertex(TopoDS::Edge(theStep.Oriented(TopAbs_FORWARD)));
  const bool          isFrom = aV1.IsSame(theVOff);
  const gp_Pnt        aP1 = BRep_Tool::Pnt(isFrom ? theVOff : theQ);
  const gp_Pnt        aP2 = BRep_Tool::Pnt(isFrom ? theQ : theVOff);
  GeomAPI_IntSS       anInt(new Geom_Plane(thePln), aS, Precision::Confusion());
  if (!anInt.IsDone())
  {
    return false;
  }
  for (int i = 1; i <= anInt.NbLines(); ++i)
  {
    occ::handle<Geom_Curve> aC = anInt.Line(i);
    while (aC->IsKind(STANDARD_TYPE(Geom_TrimmedCurve)))
    {
      aC = occ::down_cast<Geom_TrimmedCurve>(aC)->BasisCurve();
    }
    double aF = 0., aL = 0.;
    bool   isFound = false;
    for (int aPass = 0; aPass < 2 && !isFound; ++aPass)
    {
      GeomAPI_ProjectPointOnCurve aPr1(aP1, aC), aPr2(aP2, aC);
      if (aPr1.NbPoints() == 0 || aPr2.NbPoints() == 0 || aPr1.LowerDistance() > theTol
          || aPr2.LowerDistance() > theTol)
      {
        break;
      }
      aF = aPr1.LowerDistanceParameter();
      aL = aPr2.LowerDistanceParameter();
      if (aC->IsPeriodic())
      {
        const double aPer = aC->Period();
        aL                = aF + (aL - aF) - aPer * std::round((aL - aF) / aPer);
      }
      if (aL - aF > Precision::PConfusion())
      {
        isFound = true;
      }
      else if (aF - aL > Precision::PConfusion() && aPass == 0)
      {
        aC = aC->Reversed();
      }
      else
      {
        break;
      }
    }
    if (!isFound)
    {
      continue;
    }
    occ::handle<Geom2d_Curve> aPC = GeomProjLib::Curve2d(aC, aF, aL, aS);
    if (aPC.IsNull())
    {
      continue;
    }
    // in the periods of the step it stands for
    const gp_Pnt2d anOld = anOldPC->Value(isFrom == (theStep.Orientation() != TopAbs_REVERSED)
                                            ? aOldF
                                            : aOldL);
    const gp_Pnt2d aNew = aPC->Value(aF);
    gp_Vec2d       aShift(0., 0.);
    if (aS->IsUPeriodic())
    {
      aShift.SetX(aS->UPeriod() * std::round((anOld.X() - aNew.X()) / aS->UPeriod()));
    }
    if (aS->IsVPeriodic())
    {
      aShift.SetY(aS->VPeriod() * std::round((anOld.Y() - aNew.Y()) / aS->VPeriod()));
    }
    if (aShift.SquareMagnitude() > 0.)
    {
      aPC = occ::down_cast<Geom2d_Curve>(aPC->Translated(aShift));
    }
    double aTol = Precision::Confusion();
    for (int k = 0; k <= 50; ++k)
    {
      const double   u   = aF + (aL - aF) * k / 50.;
      const gp_Pnt2d aUV = aPC->Value(u);
      aTol = std::max(aTol, 1.1 * aC->Value(u).Distance(aS->Value(aUV.X(), aUV.Y())));
    }
    if (aTol > theTol)
    {
      continue;
    }
    BRep_Builder aBB;
    aBB.UpdateEdge(theStep, aC, aTol);
    aBB.UpdateEdge(theStep, aPC, theFace, aTol);
    aBB.Range(theStep, aF, aL);
    aBB.SameRange(theStep, true);
    aBB.SameParameter(theStep, true);
    return true;
  }
  return false;
}

// The end of a section on its face (theFace, a step joining it there to the
// offset vertex: BRepOffset_Tool::ExtentFace, which ends the section at its
// point nearest that vertex) moved along the section into a plane: the
// vertex theQ, the section's range and the vertex's parameter on it. False
// where the section does not reach the plane.
static bool SectionEndIntoPlane(const TopoDS_Vertex& theQ,
                                const TopoDS_Edge&   theStep,
                                const TopoDS_Face&   theFace,
                                const gp_Pln&        thePln,
                                const double         theReach)
{
  TopoDS_Edge aSec;
  for (TopExp_Explorer anExp(theFace, TopAbs_EDGE); anExp.More() && aSec.IsNull(); anExp.Next())
  {
    const TopoDS_Edge& anE = TopoDS::Edge(anExp.Current());
    if (anE.IsSame(theStep) || BRep_Tool::Degenerated(anE))
    {
      continue;
    }
    TopoDS_Vertex aV1, aV2;
    TopExp::Vertices(anE, aV1, aV2);
    if ((!aV1.IsNull() && aV1.IsSame(theQ)) || (!aV2.IsNull() && aV2.IsSame(theQ)))
    {
      aSec = TopoDS::Edge(anE.Oriented(TopAbs_FORWARD));
    }
  }
  if (aSec.IsNull())
  {
    return false;
  }
  double                  aF, aL;
  TopLoc_Location         aLoc;
  occ::handle<Geom_Curve> aC = BRep_Tool::Curve(aSec, aLoc, aF, aL);
  if (aC.IsNull() || !aLoc.IsIdentity())
  {
    return false;
  }
  const bool isAtFirst = TopExp::FirstVertex(aSec).IsSame(theQ);
  GeomAPI_IntCS anInt(aC, new Geom_Plane(thePln));
  if (!anInt.IsDone())
  {
    return false;
  }
  const gp_Pnt aPQ   = BRep_Tool::Pnt(theQ);
  int          iBest = 0;
  double       aBest = theReach, aUBest = 0.;
  for (int k = 1; k <= anInt.NbPoints(); ++k)
  {
    double aU, aV, aW;
    anInt.Parameters(k, aU, aV, aW);
    // an end it still has a range to
    if ((isAtFirst ? aW >= aL - Precision::PConfusion() : aW <= aF + Precision::PConfusion())
        || anInt.Point(k).Distance(aPQ) >= aBest)
    {
      continue;
    }
    aBest  = anInt.Point(k).Distance(aPQ);
    aUBest = aW;
    iBest  = k;
  }
  if (iBest == 0)
  {
    return false;
  }
  // every pcurve of it goes that far
  for (TopExp_Explorer anExp(theFace, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    double                          aPF, aPL;
    const occ::handle<Geom2d_Curve> aPC =
      BRep_Tool::CurveOnSurface(aSec, TopoDS::Face(anExp.Current()), aPF, aPL);
    if (aPC.IsNull() || aUBest < aPC->FirstParameter() - Precision::PConfusion()
        || aUBest > aPC->LastParameter() + Precision::PConfusion())
    {
      return false;
    }
  }
  BRep_Builder aBB;
  aBB.UpdateVertex(theQ, anInt.Point(iBest), BRep_Tool::Tolerance(theQ));
  if (isAtFirst)
  {
    aBB.Range(aSec, aUBest, aL);
  }
  else
  {
    aBB.Range(aSec, aF, aUBest);
  }
  aBB.UpdateVertex(theQ, aUBest, aSec, BRep_Tool::Tolerance(theQ));
  return true;
}

// A removed face's tangent edge ends at theV, where the face's next edge is a
// sharp one that fades into tangency there: a fillet removed beside a fillet
// it mitres with, the mitre running out on the face both round. Along the
// tangent edge the rim is the tube round it; along the sharp edge it is the
// next fillet's offset carried on to the removed face's surface; and the two
// only touch, in the offset vertex theVOff -- the rim was open there, the
// removed face stayed unjoined and the thick solid was refused.
// What is between them is flat, where the next fillet's offset passes over
// the removed face (a convex fillet outward, a concave one inward):
// - the tube ends in the plane square to the tangent edge at theV, a face
//   between its end arc theTubeArc, the removed face and the line from theV
//   to theVOff;
// - the next fillet's wall, cut by the removed face's surface as far as that
//   surface goes -- to its tangent line through theV --, ends from there in
//   the plane through that line and theVOff: a face between the line from
//   theV to theVOff, the removed face and the next fillet's offset.
// ExtentFace has joined the offset vertex to the section of the next
// fillet's offset (on theStepFace) with the removed face by a step,
// theStep, which is that last face's edge on the offset where the two
// fillets are square to each other. Where they are not (a hexagon's top
// edges filleted), the step ends short of the tangent line and is a slanted
// curve: the section is taken on to the line and the step put into the
// plane.
// The faces are appended to theFaces, their edges on the removed face to
// theCapEdges; false and nothing where this is not what is found.
static bool MitreFadePatches(const TopoDS_Vertex&             theV,
                             const TopoDS_Edge&               theE,
                             const TopoDS_Vertex&             theVOff,
                             const TopoDS_Edge&               theTubeArc,
                             const TopoDS_Edge&               theStep,
                             const TopoDS_Face&               theStepFace,
                             const TopoDS_Face&               theCap,
                             const occ::handle<Geom_Surface>& theSurf,
                             const double                     theOffset,
                             const double                     theTol,
                             NCollection_List<TopoDS_Shape>&  theFaces,
                             NCollection_List<TopoDS_Shape>&  theCapEdges)
{
  TopoDS_Vertex aT1, aT2, aS1, aS2;
  TopExp::Vertices(theTubeArc, aT1, aT2);
  TopExp::Vertices(theStep, aS1, aS2);
  if (theStepFace.IsNull() || aT1.IsNull() || aT2.IsNull() || aS1.IsNull() || aS2.IsNull()
      || (!aT1.IsSame(theVOff) && !aT2.IsSame(theVOff))
      || (!aS1.IsSame(theVOff) && !aS2.IsSame(theVOff)))
  {
    return false;
  }
  // the tube arc's end on the removed face, and the step's on the section
  const TopoDS_Vertex aW  = aT1.IsSame(theVOff) ? aT2 : aT1;
  const TopoDS_Vertex aQ  = aS1.IsSame(theVOff) ? aS2 : aS1;
  const gp_Pnt        aPV = BRep_Tool::Pnt(theV), aPO = BRep_Tool::Pnt(theVOff);
  const gp_Pnt        aPW = BRep_Tool::Pnt(aW);
  const double        aT  = std::abs(theOffset);
  if (aPW.Distance(aPV) < theTol || aPO.Distance(aPV) < theTol)
  {
    return false;
  }
  // along the tangent edge, away from theV
  BRepAdaptor_Curve aEC(theE);
  const double      aUV = BRep_Tool::Parameter(theV, theE);
  gp_Pnt            aPE;
  gp_Vec            aTau;
  aEC.D1(aUV, aPE, aTau);
  if (aTau.Magnitude() < gp::Resolution())
  {
    return false;
  }
  aTau.Normalize();
  if (std::abs(aUV - aEC.LastParameter()) < std::abs(aUV - aEC.FirstParameter()))
  {
    aTau.Reverse();
  }
  const double aSign = theOffset > 0. ? 1. : -1.;
  const gp_Pln aSquare(aPV, gp_Dir(aTau));
  const double aPlaneTol = std::max(theTol, 1.e-5 * aT);
  if (!IsEdgeInPlane(theTubeArc, aSquare, aPlaneTol))
  {
    return false;
  }
  // the plane along the edge: its normal to the side of the removed face
  // outward, away from the wall
  gp_Vec aNA = aTau ^ gp_Vec(aPV, aPO);
  if (aNA.Magnitude() < 1.e-6 * aT)
  {
    return false;
  }
  aNA.Normalize();
  if (aNA.Dot(gp_Vec(aPV, aPW)) * aSign < 0.)
  {
    aNA.Reverse();
  }
  const gp_Pln aAlong(aPV, gp_Dir(aNA));
  const bool   isSquare = aAlong.Distance(BRep_Tool::Pnt(aQ)) < aPlaneTol
                        && IsEdgeInPlane(theStep, aAlong, aPlaneTol);
  if (!isSquare && aSquare.Distance(BRep_Tool::Pnt(aQ)) < aPlaneTol)
  {
    // the offset passes under the removed face: not this
    return false;
  }
  BRepLib_MakeEdge aMakeUp(theV, theVOff);
  if (!aMakeUp.IsDone())
  {
    return false;
  }
  const TopoDS_Edge aUp     = aMakeUp.Edge();
  const TopoDS_Edge aOnCapW = CapEdgeInPlane(aSquare, aW, theV, theCap, theSurf, aPlaneTol);
  if (aOnCapW.IsNull())
  {
    return false;
  }
  if (!isSquare
      && (!SectionEndIntoPlane(aQ, theStep, theStepFace, aAlong, 10. * aT + aPV.Distance(aPO))
          || !StepIntoPlane(theStep, theVOff, aQ, aAlong, theStepFace, aPlaneTol)))
  {
    return false;
  }
  if (BRep_Tool::Pnt(aQ).Distance(aPV) < theTol || BRep_Tool::Pnt(aQ).Distance(aPO) < theTol)
  {
    return false;
  }
  const TopoDS_Edge aOnCapQ = CapEdgeInPlane(aAlong, aQ, theV, theCap, theSurf, aPlaneTol);
  if (aOnCapQ.IsNull())
  {
    return false;
  }
  // the face's plane is the one through its three corners: the section's end
  // is a computed point, a few 1e-7 off the plane along the edge, and a line
  // from theV to it that is off its face's plane has its tolerance raised to
  // that, and theV's with it -- a vertex of the input
  gp_Vec aNFace = gp_Vec(aPV, BRep_Tool::Pnt(aQ)) ^ gp_Vec(aPV, aPO);
  if (aNFace.Magnitude() < gp::Resolution())
  {
    return false;
  }
  aNFace.Normalize();
  if (aNFace.Dot(aNA) < 0.)
  {
    aNFace.Reverse();
  }
  const TopoDS_Face aFA = FlatPatch(aPV, gp_Dir(aNFace), aUp, theStep, aOnCapQ);
  const TopoDS_Face aFB = FlatPatch(aPV, gp_Dir(aTau * -aSign), aUp, theTubeArc, aOnCapW);
  if (aFA.IsNull() || aFB.IsNull())
  {
    return false;
  }
  theFaces.Append(aFA);
  theFaces.Append(aFB);
  theCapEdges.Append(aOnCapQ);
  theCapEdges.Append(aOnCapW);
  return true;
}

// The corner of a tangent edge's tube at a sharp vertex theV of the removed
// face (ToContext: a piece of sphere between the tube's end arc, the end arc
// of the tube round the convex edge that ends there too, and the removed
// face), where the section of the next face's offset with the removed face
// ends at a distance from the convex arc's end theB, a step theStep from
// there to the section's end theS (ExtentFace).
// Where the removed face's surface is straight from theV to theS -- its
// tangent line there, a cylinder's generatrix -- and theS lies beyond the
// sphere, the step is no edge of the sphere: the fillets of a hexagon's top
// edges, one removed outward, the section 1.155 from the vertex of a sphere
// of 1, and the sphere built on the step had edges of tolerance 0.16. The
// next face's wall is cut by the removed face's surface as far as that
// surface goes, to the tangent line, and from there by the plane through the
// line and the step: the sphere ends on the line in theG, with theRing from
// there to theB, and theFlat is the face in that plane between the ring, the
// step and the line (theFlatOnCap).
static bool CornerPastTangentLine(const TopoDS_Vertex&             theV,
                                  const TopoDS_Vertex&             theA,
                                  const TopoDS_Vertex&             theB,
                                  const TopoDS_Vertex&             theS,
                                  const TopoDS_Edge&               theStep,
                                  const TopoDS_Face&               theCap,
                                  const occ::handle<Geom_Surface>& theSurf,
                                  const double                     theOffset,
                                  const double                     theTol,
                                  TopoDS_Vertex&                   theG,
                                  TopoDS_Edge&                     theRing,
                                  TopoDS_Face&                     theFlat,
                                  TopoDS_Edge&                     theFlatOnCap)
{
  const gp_Pnt aPV = BRep_Tool::Pnt(theV), aPA = BRep_Tool::Pnt(theA);
  const gp_Pnt aPB = BRep_Tool::Pnt(theB), aPS = BRep_Tool::Pnt(theS);
  const double aT  = std::abs(theOffset);
  const double aPlaneTol = std::max(theTol, 1.e-5 * aT);
  if (aPV.Distance(aPS) < aT + 1.e-3 * aT || std::abs(aPV.Distance(aPB) - aT) > aPlaneTol)
  {
    return false;
  }
  gp_Vec aD(aPV, aPS);
  aD.Normalize();
  // straight on the removed face's surface from theV to theS
  {
    GeomAPI_ProjectPointOnSurf aProj;
    for (int k = 1; k <= 7; ++k)
    {
      aProj.Init(aPV.Translated(gp_Vec(aPV, aPS) * (k / 8.)), theSurf);
      if (aProj.NbPoints() == 0 || aProj.LowerDistance() > aPlaneTol)
      {
        return false;
      }
    }
  }
  gp_Vec aN = gp_Vec(aPV, aPB) ^ aD;
  gp_Vec anAxis = aD ^ gp_Vec(aPV, aPB);
  if (aN.Magnitude() < 1.e-6 * aT || anAxis.Magnitude() < 1.e-6 * aT)
  {
    return false;
  }
  aN.Normalize();
  if (aN.Dot(gp_Vec(aPV, aPA)) * (theOffset > 0. ? 1. : -1.) < 0.)
  {
    aN.Reverse();
  }
  const gp_Pln aPln(aPV, gp_Dir(aN));
  if (!IsEdgeInPlane(theStep, aPln, aPlaneTol))
  {
    return false;
  }
  const TopoDS_Vertex aG = BRepLib_MakeVertex(aPV.Translated(aD * aT));
  occ::handle<Geom_Circle> aCirc = new Geom_Circle(gp_Ax2(aPV, gp_Dir(anAxis), gp_Dir(aD)), aT);
  BRepLib_MakeEdge         aMakeRing(aCirc, aG, theB, 0., aD.Angle(gp_Vec(aPV, aPB)));
  if (!aMakeRing.IsDone())
  {
    return false;
  }
  const TopoDS_Edge aRing  = aMakeRing.Edge();
  const TopoDS_Edge aOnCap = CapEdgeInPlane(aPln, theS, aG, theCap, theSurf, aPlaneTol);
  if (aOnCap.IsNull())
  {
    return false;
  }
  const TopoDS_Face aFlat = FlatPatch(aPV, gp_Dir(aN), aRing, theStep, aOnCap);
  if (aFlat.IsNull())
  {
    return false;
  }
  theG         = aG;
  theRing      = aRing;
  theFlat      = aFlat;
  theFlatOnCap = aOnCap;
  return true;
}

// The tube round a tangent edge of a removed face (the cap) ends, at each
// end of the edge, in a quarter circle from the neighbour's offset edge
// theOE down to its edge on the cap, theOn. Where the cap's next edge goes
// on in the same direction and is tangent too -- a blend along the cap made
// in two, the cap's edge with a vertex in its middle -- that edge's tube
// ends in the same quarter circle, and it is to be the same edge: each tube
// with an arc of its own, the two never met (they are tangent there, and
// nothing cuts one by the other), the shell stayed open along the arcs,
// every face of the offset hung from there and was dropped, and the
// thickness was refused: #613's part, the flat of its roof removed, whose
// blend to the cone is in two halves -- where the other flat, its blend in
// one, was made.
// Among the tubes made so far for the same cap, the one whose end arc
// starts at the vertex theOE ends in and ends where theOn does, within
// theTol: theOn then takes that arc's vertex for its own, and the arc is
// handed back, theFirst at theOn's first end and theLast at its last, for
// BRepOffset_Offset::Init to bound the tube with.
static void ShareTubeEnds(
  const TopoDS_Face&                                                                   theCap,
  const TopoDS_Edge&                                                                   theOE,
  TopoDS_Edge&                                                                         theOn,
  const NCollection_IndexedDataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>& theTangentE,
  const NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theTubes,
  const double                                                                         theTol,
  TopoDS_Edge&                                                                         theFirst,
  TopoDS_Edge&                                                                         theLast)
{
  TopoDS_Vertex aVO[2], aVN[2];
  TopExp::Vertices(TopoDS::Edge(theOE.Oriented(TopAbs_FORWARD)), aVO[0], aVO[1]);
  TopExp::Vertices(TopoDS::Edge(theOn.Oriented(TopAbs_FORWARD)), aVN[0], aVN[1]);
  if (aVO[0].IsNull() || aVO[1].IsNull() || aVN[0].IsNull() || aVN[1].IsNull()
      || aVO[0].IsSame(aVO[1]) || aVN[0].IsSame(aVN[1]))
  {
    return;
  }
  bool isShared = false;
  for (int iEnd = 0; iEnd < 2; ++iEnd)
  {
    const gp_Pnt aPN = BRep_Tool::Pnt(aVN[iEnd]);
    TopoDS_Edge  anArc;
    TopoDS_Vertex aFoot;
    double        aBest = theTol;
    for (int iT = 1; iT <= theTangentE.Extent(); ++iT)
    {
      if (!theTangentE(iT).IsSame(theCap) || !theTubes.IsBound(theTangentE.FindKey(iT)))
      {
        continue;
      }
      const TopoDS_Face& aTF = theTubes(theTangentE.FindKey(iT)).Face();
      for (TopExp_Explorer anExp(aTF, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        const TopoDS_Edge& anA = TopoDS::Edge(anExp.Current());
        if (BRep_Tool::Degenerated(anA))
        {
          continue;
        }
        TopoDS_Vertex aA1, aA2;
        TopExp::Vertices(anA, aA1, aA2);
        if (aA1.IsNull() || aA2.IsNull() || aA1.IsSame(aA2))
        {
          continue;
        }
        if (!aA1.IsSame(aVO[iEnd]) && !aA2.IsSame(aVO[iEnd]))
        {
          continue;
        }
        const TopoDS_Vertex& aW = aA1.IsSame(aVO[iEnd]) ? aA2 : aA1;
        const double         aD = BRep_Tool::Pnt(aW).Distance(aPN);
        if (aD <= aBest)
        {
          aBest = aD;
          anArc = anA;
          aFoot = aW;
        }
      }
    }
    if (anArc.IsNull() || aFoot.IsSame(aVN[1 - iEnd]))
    {
      continue;
    }
    BRep_Builder().UpdateVertex(aFoot, 1.1 * aBest + BRep_Tool::Tolerance(theOn));
    aVN[iEnd] = aFoot;
    (iEnd == 0 ? theFirst : theLast) = anArc;
    isShared = true;
  }
  if (!isShared)
  {
    return;
  }
  const TopAbs_Orientation anOri = theOn.Orientation();
  TopoDS_Edge              aNew  = TopoDS::Edge(theOn.EmptyCopied().Oriented(TopAbs_FORWARD));
  BRep_Builder             aBB;
  aBB.Add(aNew, aVN[0].Oriented(TopAbs_FORWARD));
  aBB.Add(aNew, aVN[1].Oriented(TopAbs_REVERSED));
  theOn = TopoDS::Edge(aNew.Oriented(anOri));
}

//=================================================================================================

void BRepOffset_MakeOffset::ToContext(
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& MapSF)
{
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> aCut;
  ToContext(MapSF, aCut);
}

//=================================================================================================

void BRepOffset_MakeOffset::ToContext(
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& MapSF,
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>&
    theCut)
{
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> Created;
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> MEF;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>            FacesToBuild;
  NCollection_List<TopoDS_Shape>::Iterator                                 itl;
  TopExp_Explorer                                                          exp;

  //  TopAbs_State       Side = TopAbs_IN;
  //  if (myOffset < 0.) Side = TopAbs_OUT;

  TopAbs_State Side = TopAbs_OUT;

  /*
  int i;
  for (i = 1; i <= myFaces.Extent(); i++) {
    const TopoDS_Face& CF = TopoDS::Face(myFaces(i));
    for (exp.Init(CF.Oriented(TopAbs_FORWARD),TopAbs_EDGE);
         exp.More(); exp.Next()) {
      const TopoDS_Edge& E = TopoDS::Edge(exp.Current());
      if (!myAnalyse.HasAncestor(E)) {
        //----------------------------------------------------------------
        // The edges of context faces that are not in the initial shape
        // can appear in the result.
        //----------------------------------------------------------------
        //myAsDes->Add(CF,E);
      }
    }
  }
  */

  //--------------------------------------------------------
  // Determine the edges and faces reconstructed by
  // intersection.
  //---------------------------------------------------------
  int j;
  // A removed face tangent to a neighbour along an edge: the neighbour's
  // offset runs parallel to the removed face, and stretched it meets it far
  // round the neighbour or not at all (a plane beside a fillet). Its edges
  // are closed by a tube round the edge instead (below), so neither the
  // neighbour nor the tubes at the edge's ends are stretched to the cap.
  NCollection_IndexedDataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aTangentE;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>                           aTangentV;
  // (whether this piece has an offset led on: its faces carried on are
  // watched for a cut back along themselves, BRepOffset_SectionTie.pxx)
  bool isLedOnHere = false;
  if (myJoin == GeomAbs_Arc && !theIsCapTangentFlush)
  {
    // Tangent as the analysis takes it, as TreatTangentCaps does for the
    // Intersection join: a B-spline fillet meets the face it rounds a few
    // microradians off, and an angular-precision test left its edge without
    // a tube -- the dome of a filleted B-spline top removed came back
    // unhollowed.
    // Wider in a thick solid's last attempt (MakeThickSolid): a neighbour
    // a degree off tangent has an offset that reaches the removed face's
    // surface 57 thicknesses on, if at all.
    const double aSinTol  = std::abs(std::sin(analyseTolAngle(myTol, myOffset)));
    const double aSinWide = std::max(aSinTol, std::sin(THE_CAP_TANGENT_ANGLE));
    // Whether the offsets of the faces beside the removed ones, led on,
    // reach them at every tangent edge (IsReachedLedOn): then none has a
    // tube. All of them or none -- the rim of the opening made one way --
    // and inward only: a wall inside the part runs up to the opening;
    // outward a tube is a sound answer and stays. A box 20 x 14 x 10, one
    // upright edge rounded 5 and the round removed: the two walls reach the
    // round while they are thinner than 0.293 of its radius (1021.9701 at
    // wall 1, as upstream; the tubes gave 1001.3024) and meet each other
    // first from there on, where the round keeps its tubes -- the form of
    // the rim changes between a wall of 1.46 and one of 1.47.
    bool isAllLedOn = false;
    if (theIsInLedOnPasses && !theIsCapLedOnOff && myOffset < 0.)
    {
      int aNbTangent = 0;
      isAllLedOn     = true;
      for (j = 1; j <= myFaces.Extent() && isAllLedOn; j++)
      {
        const TopoDS_Face& CF = TopoDS::Face(myFaces(j));
        for (exp.Init(CF, TopAbs_EDGE); exp.More() && isAllLedOn; exp.Next())
        {
          const TopoDS_Edge& E = TopoDS::Edge(exp.Current());
          if (!myAnalyse.HasAncestor(E) || myAnalyse.Ancestors(E).Extent() != 1
              || !MapSF.IsBound(myAnalyse.Ancestors(E).First()))
          {
            continue;
          }
          const TopoDS_Face& aNF = TopoDS::Face(myAnalyse.Ancestors(E).First());
          if (ChFi3d::DefineConnectType(E, CF, aNF, theIsCapTangentWide ? aSinWide : aSinTol, false)
              != ChFiDS_Tangential)
          {
            continue;
          }
          ++aNbTangent;
          const bool* anIsLedOn = theIsLedOnOfEdge.Seek(E);
          if (!anIsLedOn)
          {
            bool isLedOn = false;
            try
            {
              isLedOn = IsReachedLedOn(E, CF, aNF, myFaceComp, myFaces, myOffset, myTol);
            }
            catch (Standard_Failure const&)
            {
              isLedOn = false;
            }
            theIsLedOnOfEdge.Bind(E, isLedOn);
            anIsLedOn = theIsLedOnOfEdge.Seek(E);
          }
          isAllLedOn = *anIsLedOn;
        }
      }
      isAllLedOn = isAllLedOn && aNbTangent > 0;
      isLedOnHere = isAllLedOn;
    }
    for (j = 1; j <= myFaces.Extent(); j++)
    {
      const TopoDS_Face& CF = TopoDS::Face(myFaces(j));
      for (exp.Init(CF, TopAbs_EDGE); exp.More(); exp.Next())
      {
        const TopoDS_Edge& E = TopoDS::Edge(exp.Current());
        if (!myAnalyse.HasAncestor(E) || myAnalyse.Ancestors(E).Extent() != 1
            || !MapSF.IsBound(myAnalyse.Ancestors(E).First()))
        {
          continue;
        }
        const TopoDS_Face& aNF = TopoDS::Face(myAnalyse.Ancestors(E).First());
        if (ChFi3d::DefineConnectType(E, CF, aNF, theIsCapTangentWide ? aSinWide : aSinTol, false)
            == ChFiDS_Tangential)
        {
          // No tube where the neighbours' offsets, led on, reach the
          // removed faces: they are carried on to them as at any other edge.
          if (isAllLedOn)
          {
            theHasLedOnCapEdge = true;
            continue;
          }
          aTangentE.Add(E, CF);
          theHasTangentCapEdge = true;
          for (TopoDS_Iterator anItV(E); anItV.More(); anItV.Next())
          {
            aTangentV.Add(anItV.Value());
          }
        }
        else if (!theIsCapTangentWide
                 && ChFi3d::DefineConnectType(E, CF, aNF, aSinWide, false) == ChFiDS_Tangential)
        {
          theHasNearTangentCapEdge = true;
        }
      }
    }
  }
  for (j = 1; j <= myFaces.Extent(); j++)
  {
    const TopoDS_Face& CF = TopoDS::Face(myFaces(j));
    for (exp.Init(CF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); exp.More(); exp.Next())
    {
      const TopoDS_Edge& E = TopoDS::Edge(exp.Current());
      if (myAnalyse.HasAncestor(E))
      {
        const NCollection_List<TopoDS_Shape>& LEA = myAnalyse.Ancestors(E);
        for (itl.Initialize(LEA); itl.More() && !aTangentE.Contains(E); itl.Next())
        {
          const BRepOffset_Offset& OF = MapSF(itl.Value());
          // A face whose offset is no surface but the one image of its two
          // long edges (MakeOffsetFaces) has nothing to carry on to the
          // removed face: the faces either side of it meet there.
          TopoDS_Edge aLong[2];
          if (BRepOffset_FixLevel() >= 5 && OF.Status() == BRepOffset_Degenerated
              && itl.Value().ShapeType() == TopAbs_FACE
              && longEdgesOfVanishedFace(
                TopoDS::Face(itl.Value()),
                myFaceOffset.IsBound(itl.Value()) ? myFaceOffset(itl.Value()) : myOffset,
                myAnalyse,
                myJoin == GeomAbs_Arc,
                aLong))
          {
            continue;
          }
          FacesToBuild.Add(itl.Value());
          MEF.Bind(OF.Generated(E), CF);
        }
        TopoDS_Vertex V[2];
        TopExp::Vertices(E, V[0], V[1]);
        for (int i = 0; i < 2; i++)
        {
          if (aTangentV.Contains(V[i]))
          {
            continue;
          }
          const NCollection_List<TopoDS_Shape>& LVA = myAnalyse.Ancestors(V[i]);
          for (itl.Initialize(LVA); itl.More(); itl.Next())
          {
            const TopoDS_Edge& EV = TopoDS::Edge(itl.Value());
            if (MapSF.IsBound(EV))
            {
              const BRepOffset_Offset& OF = MapSF(EV);
              FacesToBuild.Add(EV);
              MEF.Bind(OF.Generated(V[i]), CF);
            }
          }
        }
      }
    }
  }
  //---------------------------
  // Reconstruction of faces.
  //---------------------------
  TopoDS_Face            F, NF;
  ChFiDS_TypeOfConcavity RT = ChFiDS_Concave;
  if (myOffset < 0.)
  {
    RT = ChFiDS_Convex;
  }
  TopoDS_Shape       OE, NE;
  TopAbs_Orientation Or;
  // The steps ExtentFace joined a section to its neighbour with, where the
  // neighbour is an edge that stays: under the vertex of the offset face.
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aStepOfV;

  for (j = 1; j <= FacesToBuild.Extent(); j++)
  {
    const TopoDS_Shape& S = FacesToBuild(j);
    BRepOffset_Offset   BOF;
    BOF = MapSF(S);
    F   = TopoDS::Face(BOF.Face());
    NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aSteps, aStepSides;
    {
      // (inward a tie of two sections goes to the removed face itself:
      // BRepOffset_SectionTie.pxx)
      BRepOffset_RemovedCutInwardScope anInwardScope(myOffset < 0.);
      BRepOffset_CutBackWatchScope     aWatchScope(isLedOnHere);
      BRepOffset_Tool::ExtentFace(F, Created, MEF, Side, myTol, NF, &aSteps, &aStepSides);
    }
    // A section's end at a step is marked as such -- the step is the
    // vertex's image -- which is how ContextIntByArc knows not to stretch the
    // section past it. Whether the step itself bounds the face is settled
    // below: with the edge it starts from.
    for (NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator
           aStepIt(aSteps);
         aStepIt.More();
         aStepIt.Next())
    {
      TopoDS_Vertex aS1, aS2;
      TopExp::Vertices(TopoDS::Edge(aStepIt.Value().Oriented(TopAbs_FORWARD)), aS1, aS2);
      if (!myInitOffsetEdge.HasImage(aS2))
      {
        myInitOffsetEdge.Bind(aS2, aStepIt.Value());
      }
    }
    MapSF.UnBind(S);
    //--------------
    // MAJ SD.
    //--------------

#if 1
    if (!BRepCheck_Analyzer(NF, false).IsValid())
    {
      ShapeFix_Shape aFix(NF);
      aFix.Perform();
      // The fix may hand back the face in several: an extended face whose
      // bounds cross (two corner blends' offsets meeting on it) comes back
      // as a compound of faces. That is not this face mended; it is kept
      // as it was, for the loops made later to sort out or to refuse,
      // rather than thrown out of the whole offset by the cast.
      const TopoDS_Shape aFixed = aFix.Shape();
      if (!aFixed.IsNull() && aFixed.ShapeType() == TopAbs_FACE)
      {
        NF = TopoDS::Face(aFixed);
      }
    }
#endif
    myInitOffsetFace.Bind(S, NF);
    myInitOffsetFace.SetRoot(S); // Initial<-> Offset
    SHOW_TOPO_SHAPE(S, "S1_");
    SHOW_TOPO_SHAPE(NF, "NF1_");
    myImageOffset.SetRoot(NF);

    if (S.ShapeType() == TopAbs_FACE)
    {
      for (exp.Init(S.Oriented(TopAbs_FORWARD), TopAbs_EDGE); exp.More(); exp.Next())
      {

        const TopoDS_Edge&                           E = TopoDS::Edge(exp.Current());
        const NCollection_List<BRepOffset_Interval>& L = myAnalyse.Type(E);
        OE                                             = BOF.Generated(E);
        Or                                             = E.Orientation();
        OE.Orientation(Or);
        if (!L.IsEmpty() && L.First().Type() != RT)
        {
          if (Created.IsBound(OE))
          {
            NE = Created(OE);
            if (NE.Orientation() == TopAbs_REVERSED)
            {
              NE.Orientation(TopAbs::Reverse(Or));
            }
            else
            {
              NE.Orientation(Or);
            }
            myAsDes->Add(NF, NE);
          }
          else
          {
            myAsDes->Add(NF, OE);
          }
          // A step from an end of this edge to the section beside it stays
          // with it.
          for (TopoDS_Iterator anItV(OE); anItV.More(); anItV.Next())
          {
            const TopoDS_Shape& aVk = anItV.Value();
            if (aSteps.IsBound(aVk) && aStepSides(aVk).IsSame(OE) && !aStepOfV.IsBound(aVk))
            {
              myAsDes->Add(NF, aSteps(aVk));
              aStepOfV.Bind(aVk, aSteps(aVk));
              SHOW_TOPO_SHAPE(aSteps(aVk), "ContextStep");
            }
          }
        }
      }
    }
    else
    {
      //------------------
      // Tube
      //---------------------
      for (exp.Init(NF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); exp.More(); exp.Next())
      {
        myAsDes->Add(NF, exp.Current());
      }
    }
    MapSF.UnBind(S);
  }

  //------------------
  // MAJ free borders
  //------------------
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator itc;
  for (itc.Initialize(Created); itc.More(); itc.Next())
  {
    OE = itc.Key();
    NE = itc.Value();
    if (myInitOffsetEdge.IsImage(OE))
    {
      TopoDS_Shape E = myInitOffsetEdge.ImageFrom(OE);
      Or             = myInitOffsetEdge.Image(E).First().Orientation();
      if (NE.Orientation() == TopAbs_REVERSED)
      {
        NE.Orientation(TopAbs::Reverse(Or));
      }
      else
      {
        NE.Orientation(Or);
      }
      myInitOffsetEdge.Remove(OE);
      // A vertex on a free border has an image for each tube ending at it,
      // and a pole is one: its degenerated edge has one face. With the
      // tubes of both meridians of half a dome stretched, the second image
      // was still there and Bind threw.
      if (myInitOffsetEdge.HasImage(E))
      {
        myInitOffsetEdge.Add(E, NE);
      }
      else
      {
        myInitOffsetEdge.Bind(E, NE);
      }
    }
  }

  // An edge a stretched face has had cut is the same edge, cut, in the face
  // on the other side of it -- which, where it touches the removed face in a
  // vertex only, is not stretched and still has the edge whole: the line
  // between the two halves of a flat, one beside the removed lune and one
  // not. Each face then cut its own copy and the shell was open along it.
  for (itc.Initialize(Created); itc.More(); itc.Next())
  {
    if (itc.Key().ShapeType() == TopAbs_EDGE && itc.Value().ShapeType() == TopAbs_EDGE
        && !itc.Key().IsSame(itc.Value()) && !theCut.IsBound(itc.Key()))
    {
      NCollection_List<TopoDS_Shape> aPieces;
      aPieces.Append(itc.Value());
      theCut.Bind(itc.Key(), aPieces);
    }
  }

  //------------------------------------------------------------------
  // A removed face tangent to its neighbour along an edge: the gap between
  // the neighbour's offset edge and the removed face is closed by a tube
  // round the edge -- the rounded end the Arc join gives a convex edge --
  // turning into the removed face, the side the neighbour's own offset does
  // not cover; its edge on the removed face at the offset's distance is where
  // the rim is cut. Where another tube ends at the same vertex -- round a
  // convex edge outward, round a concave one inward -- the corner between
  // the two tubes and the removed face is a piece of sphere.
  //------------------------------------------------------------------
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher> aTubes;
  for (int iT = 1; iT <= aTangentE.Extent(); ++iT)
  {
    const TopoDS_Edge& E  = TopoDS::Edge(aTangentE.FindKey(iT));
    const TopoDS_Face& CF = TopoDS::Face(aTangentE(iT));
    if (!myInitOffsetEdge.HasImage(E))
    {
      continue;
    }
    const TopoDS_Edge OE0 = TopoDS::Edge(myInitOffsetEdge.Image(E).First());
    TopLoc_Location   aSLoc;
    occ::handle<Geom_Surface> aCS = BRep_Tool::Surface(CF, aSLoc);
    aCS = occ::down_cast<Geom_Surface>(aCS->Transformed(aSLoc.Transformation()));
    {
      BRepAdaptor_Curve anOEC(OE0);
      GeomAPI_ProjectPointOnSurf aProj(
        anOEC.Value((anOEC.FirstParameter() + anOEC.LastParameter()) / 2.), aCS);
      if (aProj.NbPoints() > 0 && aProj.LowerDistance() < std::abs(myOffset) / 2.)
      {
        continue;
      }
    }
    TopoDS_Edge EOn2;
    try
    {
      EOn2 = TangentTubeEdgeOnCap(E, CF, aCS, std::abs(myOffset));
    }
    catch (Standard_Failure const&)
    {
    }
    if (EOn2.IsNull())
    {
      SHOW_TOPO_SHAPE(E, "TangentTubeNoEdge");
      continue;
    }
    // The end it has in common with a tube made before (ShareTubeEnds).
    TopoDS_Edge aFirstArc, aLastArc;
    ShareTubeEnds(CF,
                  OE0,
                  EOn2,
                  aTangentE,
                  aTubes,
                  std::max(myTol, 10. * Precision::Confusion()),
                  aFirstArc,
                  aLastArc);
    try
    {
      BRepOffset_Offset aTube;
      if (aFirstArc.IsNull() && aLastArc.IsNull())
      {
        aTube.Init(E, OE0, EOn2, myOffset);
      }
      else
      {
        aTube.Init(E, OE0, EOn2, myOffset, aFirstArc, aLastArc);
        SHOW_TOPO_SHAPE(aFirstArc.IsNull() ? aLastArc : aFirstArc, "TangentTubeSharedEnd");
      }
      const TopoDS_Face& aTF = aTube.Face();
      myInitOffsetFace.Bind(E, aTF);
      myInitOffsetFace.SetRoot(E);
      myImageOffset.SetRoot(aTF);
      for (TopExp_Explorer anExpT(aTF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); anExpT.More();
           anExpT.Next())
      {
        myAsDes->Add(aTF, anExpT.Current());
      }
      aTubes.Bind(E, aTube);
      SHOW_TOPO_SHAPE(aTF, "TangentTube", EOn2);
    }
    catch (Standard_Failure const&)
    {
      SHOW_TOPO_SHAPE(E, "TangentTubeFailed");
      continue;
    }
    EOn2.Orientation(OE0.Orientation());
    myInitOffsetEdge.Remove(OE0);
    myInitOffsetEdge.Bind(E, EOn2);

    // The corners. Outward at every level. Inward from fix level 5: there the
    // tube that ends at the vertex runs round a concave edge -- a pocket's
    // wall removed, tangent to the pocket's rounded corner; the corner meets
    // the floor in a concave arc, and between that arc's tube and the tangent
    // edge's the rim was open, the removed face left unjoined and the thick
    // solid refused.
    if (myOffset <= 0. && BRepOffset_FixLevel() < 5)
    {
      continue;
    }
    const BRepOffset_Offset& aTube = aTubes(E);
    for (TopoDS_Iterator anItV(E); anItV.More(); anItV.Next())
    {
      const TopoDS_Vertex& V = TopoDS::Vertex(anItV.Value());
      if (myInitOffsetFace.HasImage(V) || !myAnalyse.HasAncestor(V))
      {
        continue;
      }
      // Not where another tangent edge of the cap ends too: the two tubes
      // meet each other there, as inward. The convex edge between them is
      // then the crease between the cap's two neighbours, fading out at V
      // where both meet the cap tangentially (a filleted dome's corner, its
      // fillets mitred): its tube closes to a point, and a sphere on its arc
      // came out a sliver with an arc on the cap 1.1 off it.
      bool isTubesMeet = false;
      for (int iT2 = 1; iT2 <= aTangentE.Extent() && !isTubesMeet; ++iT2)
      {
        const TopoDS_Edge& E2 = TopoDS::Edge(aTangentE.FindKey(iT2));
        if (E2.IsSame(E) || !aTangentE(iT2).IsSame(CF))
        {
          continue;
        }
        TopoDS_Vertex aW1, aW2;
        TopExp::Vertices(E2, aW1, aW2);
        isTubesMeet = V.IsSame(aW1) || V.IsSame(aW2);
      }
      if (isTubesMeet)
      {
        continue;
      }
      // The other tube ending here: round a convex edge outward, a concave one inward.
      TopoDS_Edge aConvexArc;
      for (itl.Initialize(myAnalyse.Ancestors(V)); itl.More(); itl.Next())
      {
        if (!itl.Value().IsSame(E) && MapSF.IsBound(itl.Value())
            && MapSF(itl.Value()).InitialShape().ShapeType() == TopAbs_EDGE)
        {
          aConvexArc = TopoDS::Edge(MapSF(itl.Value()).Generated(V));
          break;
        }
      }
      const TopoDS_Edge aTubeArc = TopoDS::Edge(aTube.Generated(V));
      if (aConvexArc.IsNull() && !aTubeArc.IsNull() && BRepOffset_FixLevel() >= 5)
      {
        // No other tube ends here: the flat faces between this one's end
        // and the offset carried on along the cap's next edge
        // (MitreFadePatches).
        TopoDS_Vertex aO1, aO2, aT1, aT2;
        TopExp::Vertices(OE0, aO1, aO2);
        TopExp::Vertices(aTubeArc, aT1, aT2);
        TopoDS_Vertex aVOff;
        if (aT1.IsSame(aO1) || aT1.IsSame(aO2))
        {
          aVOff = aT1;
        }
        else if (aT2.IsSame(aO1) || aT2.IsSame(aO2))
        {
          aVOff = aT2;
        }
        NCollection_List<TopoDS_Shape> aPatches, aPatchCapEdges;
        // the face the step is on: the offset of the cap's next neighbour
        TopoDS_Face aStepFace;
        if (!aVOff.IsNull() && aStepOfV.IsBound(aVOff) && myAsDes->HasAscendant(aStepOfV(aVOff)))
        {
          for (itl.Initialize(myAsDes->Ascendant(aStepOfV(aVOff))); itl.More(); itl.Next())
          {
            if (itl.Value().ShapeType() == TopAbs_FACE)
            {
              aStepFace = TopoDS::Face(itl.Value());
              break;
            }
          }
        }
        try
        {
          if (!aVOff.IsNull() && aStepOfV.IsBound(aVOff)
              && MitreFadePatches(V,
                                  E,
                                  aVOff,
                                  aTubeArc,
                                  TopoDS::Edge(aStepOfV(aVOff)),
                                  aStepFace,
                                  CF,
                                  aCS,
                                  myOffset,
                                  std::max(myTol, 10. * Precision::Confusion()),
                                  aPatches,
                                  aPatchCapEdges))
          {
            for (NCollection_List<TopoDS_Shape>::Iterator itP(aPatches); itP.More(); itP.Next())
            {
              const TopoDS_Shape& aPF = itP.Value();
              if (myInitOffsetFace.HasImage(V))
              {
                myInitOffsetFace.Add(V, aPF);
              }
              else
              {
                myInitOffsetFace.Bind(V, aPF);
                myInitOffsetFace.SetRoot(V);
              }
              myImageOffset.SetRoot(aPF);
              for (TopExp_Explorer anExpP(aPF.Oriented(TopAbs_FORWARD), TopAbs_EDGE);
                   anExpP.More();
                   anExpP.Next())
              {
                myAsDes->Add(aPF, anExpP.Current());
              }
              SHOW_TOPO_SHAPE(aPF, "MitreFadePatch");
            }
            if (myInitOffsetEdge.HasImage(V))
            {
              const TopoDS_Shape anOldImage = myInitOffsetEdge.Image(V).First();
              myInitOffsetEdge.Remove(anOldImage);
            }
            for (NCollection_List<TopoDS_Shape>::Iterator itP(aPatchCapEdges); itP.More();
                 itP.Next())
            {
              if (myInitOffsetEdge.HasImage(V))
              {
                myInitOffsetEdge.Add(V, itP.Value());
              }
              else
              {
                myInitOffsetEdge.Bind(V, itP.Value());
              }
            }
          }
        }
        catch (Standard_Failure const&)
        {
          SHOW_TOPO_SHAPE(V, "MitreFadePatchFailed");
        }
        continue;
      }
      if (aConvexArc.IsNull() || aTubeArc.IsNull())
      {
        continue;
      }
      // The two arcs share their end on the neighbour's offset; the arc on
      // the cap joins their other ends round V.
      TopoDS_Vertex aA1, aA2, aB1, aB2, aA, aB;
      TopExp::Vertices(aTubeArc, aA1, aA2);
      TopExp::Vertices(aConvexArc, aB1, aB2);
      if (aA1.IsSame(aB1) || aA1.IsSame(aB2))
      {
        aA = aA2;
        aB = aA1.IsSame(aB1) ? aB2 : aB1;
      }
      else if (aA2.IsSame(aB1) || aA2.IsSame(aB2))
      {
        aA = aA1;
        aB = aA2.IsSame(aB1) ? aB2 : aB1;
      }
      else
      {
        SHOW_TOPO_SHAPE(V, "TangentCornerNoCommonVertex");
        continue;
      }
      // The convex arc ends on the offset of the face beside the removed
      // one, and where that offset is flat and the cap is not, the cap has
      // bent away from it there: the section of the two passes the arc's end
      // at a distance (t^2 / 2R on a sphere). ExtentFace joined them with a
      // step, the corner's fourth edge, and the arc on the cap runs to the
      // section.
      TopoDS_Edge   aStep;
      TopoDS_Vertex aBOnCap = aB;
      if (aStepOfV.IsBound(aB))
      {
        aStep = TopoDS::Edge(aStepOfV(aB));
        TopoDS_Vertex aS1, aS2;
        TopExp::Vertices(TopoDS::Edge(aStep.Oriented(TopAbs_FORWARD)), aS1, aS2);
        aBOnCap = aS2;
      }
      else if (Created.IsBound(aB)
               && BRep_Tool::Pnt(TopoDS::Vertex(Created(aB))).Distance(BRep_Tool::Pnt(aB))
                    > Precision::Confusion())
      {
        // Or the section met an edge through the arc's end and cut it
        // short: the line between the two halves of a flat, where the
        // tangent edge ends on the flat's rim (half a ball in two lunes).
        // The face beside the removed one has the edge as cut; the face on
        // the other side of it is not stretched and has it whole. The piece
        // between the section's end and the arc's is the step, and the whole
        // edge is replaced by its pieces.
        const TopoDS_Vertex aP  = TopoDS::Vertex(Created(aB));
        const gp_Pnt        aPP = BRep_Tool::Pnt(aP);
        for (itc.Initialize(Created); itc.More() && aStep.IsNull(); itc.Next())
        {
          if (itc.Key().ShapeType() != TopAbs_EDGE || itc.Value().ShapeType() != TopAbs_EDGE)
          {
            continue;
          }
          const TopoDS_Edge aWhole = TopoDS::Edge(itc.Key().Oriented(TopAbs_FORWARD));
          const TopoDS_Edge aShort = TopoDS::Edge(itc.Value());
          TopoDS_Vertex     aW1, aW2, aC1, aC2;
          TopExp::Vertices(aWhole, aW1, aW2);
          TopExp::Vertices(aShort, aC1, aC2);
          if ((!aW1.IsSame(aB) && !aW2.IsSame(aB)) || (!aC1.IsSame(aP) && !aC2.IsSame(aP))
              || BRep_Tool::Degenerated(aWhole))
          {
            continue;
          }
          double                  aWF, aWL;
          TopLoc_Location         aWLoc;
          occ::handle<Geom_Curve> aWC = BRep_Tool::Curve(aWhole, aWLoc, aWF, aWL);
          if (aWC.IsNull())
          {
            continue;
          }
          GeomAPI_ProjectPointOnCurve aPrP(aPP.Transformed(aWLoc.Transformation().Inverted()),
                                           aWC,
                                           aWF,
                                           aWL);
          if (aPrP.NbPoints() == 0 || aPrP.LowerDistance() > Precision::Confusion())
          {
            continue;
          }
          const double aUP      = aPrP.LowerDistanceParameter();
          const bool   isAtLast = aW2.IsSame(aB);
          BRep_Builder aBB;
          TopoDS_Shape aPiece = aWhole.EmptyCopied();
          aStep               = TopoDS::Edge(aPiece.Oriented(TopAbs_FORWARD));
          aBB.Add(aStep, (isAtLast ? aP : aB).Oriented(TopAbs_FORWARD));
          aBB.Add(aStep, (isAtLast ? aB : aP).Oriented(TopAbs_REVERSED));
          aBB.Range(aStep, isAtLast ? aUP : aWF, isAtLast ? aWL : aUP);
          if (!theCut.IsBound(aWhole))
          {
            NCollection_List<TopoDS_Shape> aPieces;
            aPieces.Append(aShort);
            theCut.Bind(aWhole, aPieces);
          }
          theCut.ChangeFind(aWhole).Append(aStep);
          aBOnCap = aP;
          SHOW_TOPO_SHAPE(aStep, "ContextStepOfCut");
        }
      }
      try
      {
        // The step no edge of the sphere, from fix level 5: the sphere to
        // the removed face's tangent line, and a flat face from there
        // (CornerPastTangentLine).
        TopoDS_Vertex aG;
        TopoDS_Edge   aRing, aFlatOnCap;
        TopoDS_Face   aFlat;
        const bool    isPastLine =
          BRepOffset_FixLevel() >= 5 && !aStep.IsNull()
          && CornerPastTangentLine(V,
                                   aA,
                                   aB,
                                   aBOnCap,
                                   aStep,
                                   CF,
                                   aCS,
                                   myOffset,
                                   std::max(myTol, 10. * Precision::Confusion()),
                                   aG,
                                   aRing,
                                   aFlat,
                                   aFlatOnCap);
        const TopoDS_Edge aCapArc =
          TangentCornerArcOnCap(V, aA, isPastLine ? aG : aBOnCap, CF, aCS, std::abs(myOffset));
        if (aCapArc.IsNull())
        {
          SHOW_TOPO_SHAPE(V, "TangentCornerNoArc");
          continue;
        }
        NCollection_List<TopoDS_Shape> aLOE;
        aLOE.Append(aTubeArc);
        aLOE.Append(aConvexArc);
        if (isPastLine)
        {
          aLOE.Append(aRing.Reversed());
        }
        else if (!aStep.IsNull())
        {
          aLOE.Append(aStep.Reversed());
        }
        aLOE.Append(aCapArc);
        BRepOffset_Offset aSphere(V, aLOE, myOffset);
        const TopoDS_Face& aSF = aSphere.Face();
        myInitOffsetFace.Bind(V, aSF);
        myInitOffsetFace.SetRoot(V);
        myImageOffset.SetRoot(aSF);
        for (TopExp_Explorer anExpS(aSF.Oriented(TopAbs_FORWARD), TopAbs_EDGE); anExpS.More();
             anExpS.Next())
        {
          myAsDes->Add(aSF, anExpS.Current());
        }
        if (myInitOffsetEdge.HasImage(V))
        {
          // a copy: Remove frees the list node Image(V).First() refers to,
          // then unbinds the shape by it
          const TopoDS_Shape anOldImage = myInitOffsetEdge.Image(V).First();
          myInitOffsetEdge.Remove(anOldImage);
        }
        myInitOffsetEdge.Bind(V, aCapArc);
        SHOW_TOPO_SHAPE(aSF, "TangentCorner", aCapArc);
        if (isPastLine)
        {
          myInitOffsetFace.Add(V, aFlat);
          myImageOffset.SetRoot(aFlat);
          for (TopExp_Explorer anExpS(aFlat.Oriented(TopAbs_FORWARD), TopAbs_EDGE); anExpS.More();
               anExpS.Next())
          {
            myAsDes->Add(aFlat, anExpS.Current());
          }
          myInitOffsetEdge.Add(V, aFlatOnCap);
          SHOW_TOPO_SHAPE(aFlat, "TangentCornerFlat", aFlatOnCap);
        }
      }
      catch (Standard_Failure const&)
      {
        SHOW_TOPO_SHAPE(V, "TangentCornerFailed");
      }
    }
  }

  // Two tubes round tangent edges of one removed face that do not meet at a
  // vertex are cut by nothing but that face, each on its own: where the face
  // between the two edges is narrower than twice the thickness, each tube's
  // edge on the face lies under the other tube, the two pass through each
  // other, and the solid of them is valid and no skin -- a tube with its rim
  // filleted at 1, the fillet removed 1 outward, came back 6476.7086 where
  // the whole tube is 2391.1690. From fix level 5 that is refused: a point
  // of a tube's edge on the removed face, on that face, nearer than the
  // thickness (and a thousandth of it) to another tangent edge of it that
  // has a tube and shares no vertex with this one. Not a point under the
  // tube of an edge that does
  // share a vertex with this one: that tube cuts this one off there (#613's
  // corner blends at 1, 1.81 wide at one end, where the two long tubes
  // would meet under the end's). Nor are two tubes that just touch an
  // answer, the face twice the thickness wide: the tube's top removed 1
  // outward, its two edges 2 apart, was an invalid solid.
  // Refused, the thick solid is made once more with such tubes cut by each
  // other (MakeThickSolid's last attempt): they are found at every level
  // for that, and handed on to Intersection3D() there.
  theTubePairs.Clear();
  {
    const bool   isRefused = BRepOffset_FixLevel() >= 5 && !theIsCapTangentWide;
    const double aT        = std::abs(myOffset);
    // (From fix level 5 two tubes are taken for touching within ten times the
    // tolerance, not a thousandth of the thickness: the tube's top, 2 wide,
    // removed 0.9999 outward has its two tubes 0.0002 apart and its answer
    // without this, 1701.4929, which the refusal took from it for the one
    // without tubes, 1499.0837. Where they do touch, the wall is of no
    // thickness along that line and there is no sound solid with the tubes.)
    const double aSlack = BRepOffset_FixLevel() >= 5 ? 10. * myTol
                                                     : std::max(1.e-3 * aT, 10. * myTol);
    const int    aNbS      = 33;
    // the distance of a point from an edge
    auto aDistance = [](const gp_Pnt& theP, const TopoDS_Edge& theE) {
      double                  aF, aL;
      TopLoc_Location         aLoc;
      occ::handle<Geom_Curve> aC = BRep_Tool::Curve(theE, aLoc, aF, aL);
      if (aC.IsNull())
      {
        return Precision::Infinite();
      }
      const gp_Pnt aP = theP.Transformed(aLoc.Transformation().Inverted());
      double       aD = std::min(aP.Distance(aC->Value(aF)), aP.Distance(aC->Value(aL)));
      GeomAPI_ProjectPointOnCurve aProj(aP, aC, aF, aL);
      if (aProj.NbPoints() > 0)
      {
        aD = std::min(aD, aProj.LowerDistance());
      }
      return aD;
    };
    for (int i1 = 1; i1 <= aTangentE.Extent() && myError == BRepOffset_NoError; ++i1)
    {
      const TopoDS_Edge& aE1 = TopoDS::Edge(aTangentE.FindKey(i1));
      const TopoDS_Face& aCF = TopoDS::Face(aTangentE(i1));
      if (!aTubes.IsBound(aE1) || !myInitOffsetEdge.HasImage(aE1))
      {
        continue;
      }
      const TopoDS_Edge aRim = TopoDS::Edge(myInitOffsetEdge.Image(aE1).First());
      double            aRF, aRL;
      const occ::handle<Geom2d_Curve> aRC2d = BRep_Tool::CurveOnSurface(aRim, aCF, aRF, aRL);
      if (aRC2d.IsNull() || BRep_Tool::Degenerated(aRim))
      {
        continue;
      }
      // the face's other tangent edges with a tube: those that meet this one
      // at a vertex, and those that do not
      TopoDS_Vertex aV11, aV12;
      TopExp::Vertices(aE1, aV11, aV12);
      NCollection_List<TopoDS_Shape> aBeside, anApart;
      for (int i2 = 1; i2 <= aTangentE.Extent(); ++i2)
      {
        const TopoDS_Edge& aE2 = TopoDS::Edge(aTangentE.FindKey(i2));
        if (i2 == i1 || !aTangentE(i2).IsSame(aCF) || !aTubes.IsBound(aE2)
            || BRep_Tool::Degenerated(aE2))
        {
          continue;
        }
        TopoDS_Vertex aV21, aV22;
        TopExp::Vertices(aE2, aV21, aV22);
        if (aV11.IsSame(aV21) || aV11.IsSame(aV22) || aV12.IsSame(aV21) || aV12.IsSame(aV22))
        {
          aBeside.Append(aE2);
        }
        else
        {
          anApart.Append(aE2);
        }
      }
      if (anApart.IsEmpty())
      {
        continue;
      }
      BRepAdaptor_Curve aRC(aRim);
      IntTools_FClass2d aClass(TopoDS::Face(aCF.Oriented(TopAbs_FORWARD)), Precision::PConfusion());
      for (int k = 0; k < aNbS && myError == BRepOffset_NoError; ++k)
      {
        const double u = aRF + (aRL - aRF) * (k + 0.5) / aNbS;
        if (aClass.Perform(aRC2d->Value(u)) == TopAbs_OUT)
        {
          continue;
        }
        const gp_Pnt aP       = aRC.Value(u);
        bool         isCutOff = false;
        for (NCollection_List<TopoDS_Shape>::Iterator itB(aBeside); itB.More() && !isCutOff;
             itB.Next())
        {
          isCutOff = aDistance(aP, TopoDS::Edge(itB.Value())) <= aT;
        }
        if (isCutOff)
        {
          continue;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator itA(anApart); itA.More();)
        {
          if (aDistance(aP, TopoDS::Edge(itA.Value())) >= aT + aSlack)
          {
            itA.Next();
            continue;
          }
          SHOW_TOPO_SHAPE(aRim, "TangentTubesThroughEachOther");
          theHasTubesThroughEachOther = true;
          if (isRefused)
          {
            myError = BRepOffset_UnknownError;
            break;
          }
          if (theIsCapTangentWide)
          {
            // once for the two of them
            bool isKnown = false;
            for (NCollection_List<TopoDS_Shape>::Iterator itP(theTubePairs); itP.More() && !isKnown;
                 itP.Next())
            {
              const TopoDS_Shape& aP1 = itP.Value();
              itP.Next();
              isKnown = aP1.IsSame(itA.Value()) && itP.Value().IsSame(aE1);
            }
            if (!isKnown)
            {
              theTubePairs.Append(aE1);
              theTubePairs.Append(itA.Value());
            }
          }
          anApart.Remove(itA);
        }
      }
    }
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::UpdateFaceOffset()
{
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>             M;
  NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> CopiedMap;
  CopiedMap.Assign(myFaceOffset);
  NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>::Iterator it(CopiedMap);

  ChFiDS_TypeOfConcavity RT = ChFiDS_Convex;
  if (myOffset < 0.)
  {
    RT = ChFiDS_Concave;
  }

  for (; it.More(); it.Next())
  {
    const TopoDS_Face& F         = TopoDS::Face(it.Key());
    double             CurOffset = CopiedMap(F);
    if (!M.Add(F))
    {
      continue;
    }
    TopoDS_Compound Co;
    BRep_Builder    Build;
    Build.MakeCompound(Co);
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> Dummy;
    Build.Add(Co, F);
    if (myJoin == GeomAbs_Arc)
    {
      myAnalyse.AddFaces(F, Co, Dummy, ChFiDS_Tangential, RT);
    }
    else
    {
      myAnalyse.AddFaces(F, Co, Dummy, ChFiDS_Tangential);
    }

    TopExp_Explorer exp(Co, TopAbs_FACE);
    for (; exp.More(); exp.Next())
    {
      const TopoDS_Face& FF = TopoDS::Face(exp.Current());
      if (!M.Add(FF))
      {
        continue;
      }
      if (myFaceOffset.IsBound(FF))
      {
        myFaceOffset.UnBind(FF);
      }
      myFaceOffset.Bind(FF, CurOffset);
    }
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::CorrectConicalFaces()
{
  if (myOffsetShape.IsNull())
  {
    return;
  }
  //
  NCollection_Sequence<TopoDS_Shape> Cones;
  NCollection_Sequence<TopoDS_Shape> Circs;
  NCollection_Sequence<TopoDS_Shape> Seams;
  double                             TolApex = 1.e-5;

  int i;

  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    FacesOfCone;
  // NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> DegEdges;
  TopExp_Explorer Explo(myOffsetShape, TopAbs_FACE);
  // Either join: the Intersection join too leaves a dimple's apex open
  // (BRepOffset_Offset::Init), for the sphere.
  {
    for (; Explo.More(); Explo.Next())
    {
      TopoDS_Face               aFace = TopoDS::Face(Explo.Current());
      occ::handle<Geom_Surface> aSurf = BRep_Tool::Surface(aFace);
      // if (aSurf->DynamicType() == STANDARD_TYPE(Geom_OffsetSurface))
      // aSurf = (occ::down_cast<Geom_OffsetSurface>(aSurf))->BasisSurface(); //???

      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> Emap;
      TopExp::MapShapes(aFace, TopAbs_EDGE, Emap);
      for (i = 1; i <= Emap.Extent(); i++)
      {
        TopoDS_Edge anEdge = TopoDS::Edge(Emap(i));
        // double f, l;
        // occ::handle<Geom_Curve> theCurve = BRep_Tool::Curve( anEdge, f, l );
        // occ::handle<BRep_TEdge>& TE = *((occ::handle<BRep_TEdge>*) &anEdge.TShape());
        if (BRep_Tool::Degenerated(anEdge))
        {
          // Check if anEdge is a really degenerated edge or not
          BRepAdaptor_Curve BACurve(anEdge, aFace);
          gp_Pnt            Pfirst, Plast, Pmid;
          Pfirst = BACurve.Value(BACurve.FirstParameter());
          Plast  = BACurve.Value(BACurve.LastParameter());
          Pmid   = BACurve.Value((BACurve.FirstParameter() + BACurve.LastParameter()) / 2.);
          if (Pfirst.Distance(Plast) <= TolApex && Pfirst.Distance(Pmid) <= TolApex)
          {
            continue;
          }
          // Cones.Append( aFace );
          // Circs.Append( anEdge );
          // TopoDS_Vertex Vdeg = TopExp::FirstVertex( anEdge );
          TopoDS_Edge   OrEdge = TopoDS::Edge(myInitOffsetEdge.Root(anEdge));
          TopoDS_Vertex VF     = TopExp::FirstVertex(OrEdge);
          if (FacesOfCone.IsBound(VF))
          {
            // add a face to the existing list
            NCollection_List<TopoDS_Shape>& aFaces = FacesOfCone.ChangeFind(VF);
            aFaces.Append(aFace);
            // DegEdges.Bind(aFace, anEdge);
          }
          else
          {
            // the vertex is not in the map => create a new key and items
            NCollection_List<TopoDS_Shape> aFaces;
            aFaces.Append(aFace);
            FacesOfCone.Bind(VF, aFaces);
            // DegEdges.Bind(aFace, anEdge);
          }
        }
      } // for (i = 1; i <= Emap.Extent(); i++)
    } // for (; fexp.More(); fexp.Next())
  }

  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>::
    Iterator      Cone(FacesOfCone);
  BRep_Builder    BB;
  TopLoc_Location L;
  bool            IsModified = false;
  for (; Cone.More(); Cone.Next())
  {
    gp_Sphere                          theSphere;
    occ::handle<Geom_SphericalSurface> aSphSurf;
    TopoDS_Wire                        SphereWire;
    BB.MakeWire(SphereWire);
    TopoDS_Vertex                            anApex = TopoDS::Vertex(Cone.Key());
    const NCollection_List<TopoDS_Shape>&    Faces  = Cone.Value(); // FacesOfCone(anApex);
    NCollection_List<TopoDS_Shape>::Iterator itFaces(Faces);
    bool                                     isFirstFace = true;
    gp_Pnt                                   FirstPoint;
    TopoDS_Vertex                            theFirstVertex, CurFirstVertex;
    for (; itFaces.More(); itFaces.Next())
    {
      TopoDS_Face aFace = TopoDS::Face(itFaces.Value()); // TopoDS::Face(Faces.First());
      TopoDS_Edge DegEdge;                               // = TopoDS::Edge(DegEdges(aFace));
      for (Explo.Init(aFace, TopAbs_EDGE); Explo.More(); Explo.Next())
      {
        DegEdge = TopoDS::Edge(Explo.Current());
        if (BRep_Tool::Degenerated(DegEdge))
        {
          TopoDS_Edge   OrEdge = TopoDS::Edge(myInitOffsetEdge.Root(DegEdge));
          TopoDS_Vertex VF     = TopExp::FirstVertex(OrEdge);
          if (VF.IsSame(anApex))
          {
            break;
          }
        }
      }
      TopoDS_Shape aLocalDegShape = DegEdge.Oriented(TopAbs_FORWARD);
      TopoDS_Edge  CurEdge        = TopoDS::Edge(aLocalDegShape);
      BB.Degenerated(CurEdge, false);
      BB.SameRange(CurEdge, false);
      BB.SameParameter(CurEdge, false);
      gp_Pnt fPnt, lPnt, mPnt;
      GetEdgePoints(CurEdge, aFace, fPnt, mPnt, lPnt);
      {
        // A circle on one vertex ends where it starts. Taken off the face's
        // surface at both ends of the pole's iso, the two can stand apart --
        // a B-spline offset is unstable at its pole (issue #346's dome with
        // the Intersection join, 3e-5): the sphere then stopped short of a
        // whole turn, its seam two edges each on one face.
        TopoDS_Vertex aV1, aV2;
        TopExp::Vertices(CurEdge, aV1, aV2);
        if (!aV1.IsNull() && aV1.IsSame(aV2))
        {
          lPnt = fPnt;
        }
      }
      double f, l;
      BRep_Tool::Range(CurEdge, f, l);
      if (isFirstFace)
      {
        // The circle's normal, from its start and the points a third and two
        // thirds along: the end of a whole circle is its start, and the
        // normal taken from start, middle and end was whatever the rounding
        // left of their difference -- right for a cone as it is made, and no
        // vector at all for one that had been moved.
        double                          aFC, aLC;
        const occ::handle<Geom2d_Curve> aDegPC =
          BRep_Tool::CurveOnSurface(CurEdge, aFace, aFC, aLC);
        const occ::handle<Geom_Surface> aDegS  = BRep_Tool::Surface(aFace);
        const gp_Pnt2d                  aP2d1  = aDegPC->Value(aFC + (aLC - aFC) / 3.);
        const gp_Pnt2d                  aP2d2  = aDegPC->Value(aFC + 2. * (aLC - aFC) / 3.);
        gp_Vec                          aVec1(fPnt, aDegS->Value(aP2d1.X(), aP2d1.Y()));
        gp_Vec                          aVec2(fPnt, aDegS->Value(aP2d2.X(), aP2d2.Y()));
        gp_Vec                          aNorm = aVec1.Crossed(aVec2);
        gp_Pnt theApex = BRep_Tool::Pnt(anApex);
        gp_Vec ApexToFpnt(theApex, fPnt);
        gp_Vec Ydir = aNorm ^ ApexToFpnt;
        gp_Vec Xdir = Ydir ^ aNorm;
        // Xdir.Rotate(gp_Ax1(theApex, aNorm), -f);
        gp_Ax2 anAx2(theApex, gp_Dir(aNorm), gp_Dir(Xdir));
        // Inwards, at a dimple, the gap is on the inner side: the sphere
        // round the apex is as large, its face reversed below.
        theSphere.SetRadius(std::abs(myOffset));
        theSphere.SetPosition(gp_Ax3(anAx2) /*gp_Ax3(theApex, gp_Dir(aNorm))*/);
        aSphSurf       = new Geom_SphericalSurface(theSphere);
        FirstPoint     = fPnt;
        theFirstVertex = BRepLib_MakeVertex(fPnt);
        CurFirstVertex = theFirstVertex;
      }

      TopoDS_Vertex v1, v2, FirstVert, EndVert;
      TopExp::Vertices(CurEdge, v1, v2);
      FirstVert = CurFirstVertex;
      if (lPnt.Distance(FirstPoint) <= Precision::Confusion())
      {
        EndVert = theFirstVertex;
      }
      else
      {
        EndVert = BRepLib_MakeVertex(lPnt);
      }
      CurEdge.Free(true);
      BB.Remove(CurEdge, v1);
      BB.Remove(CurEdge, v2);
      BB.Add(CurEdge, FirstVert.Oriented(TopAbs_FORWARD));
      BB.Add(CurEdge, EndVert.Oriented(TopAbs_REVERSED));
      // take the curve from sphere an put it to the edge
      double Uf, Vf, Ul, Vl;
      ElSLib::Parameters(theSphere, fPnt, Uf, Vf);
      ElSLib::Parameters(theSphere, lPnt, Ul, Vl);
      if (std::abs(Ul) <= Precision::Confusion())
      {
        Ul = 2. * M_PI;
      }
      occ::handle<Geom_Curve> aCurv = aSphSurf->VIso(Vf);
      /*
        if (!isFirstFace)
        {
        gp_Circ aCircle = (occ::down_cast<Geom_Circle>(aCurv))->Circ();
        if (std::abs(Uf - f) > Precision::Confusion())
        {
        aCircle.Rotate(aCircle.Axis(), f - Uf);
        aCurv = new Geom_Circle(aCircle);
        }
        }
      */
      occ::handle<Geom_TrimmedCurve> aTrimCurv = new Geom_TrimmedCurve(aCurv, Uf, Ul);
      BB.UpdateEdge(CurEdge, aTrimCurv, Precision::Confusion());
      BB.Range(CurEdge, Uf, Ul, true);
      occ::handle<Geom2d_Line>         theLin2d     = new Geom2d_Line(gp_Pnt2d(0., Vf), gp::DX2d());
      occ::handle<Geom2d_TrimmedCurve> theTrimLin2d = new Geom2d_TrimmedCurve(theLin2d, Uf, Ul);
      BB.UpdateEdge(CurEdge, theTrimLin2d, aSphSurf, L, Precision::Confusion());
      BB.Range(CurEdge, aSphSurf, L, Uf, Ul);
      BRepLib::SameParameter(CurEdge);
      BB.Add(SphereWire, CurEdge);
      // Modifying correspondent edges in aFace: substitute vertices common with CurEdge
      BRepAdaptor_Curve2d BAc2d(CurEdge, aFace);
      gp_Pnt2d            fPnt2d, lPnt2d;
      fPnt2d = BAc2d.Value(BAc2d.FirstParameter());
      lPnt2d = BAc2d.Value(BAc2d.LastParameter());
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> Emap;
      TopExp::MapShapes(aFace, TopAbs_EDGE, Emap);
      TopoDS_Edge EE[2];
      int         j = 0, k;
      for (k = 1; k <= Emap.Extent(); k++)
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(Emap(k));
        if (!BRep_Tool::Degenerated(anEdge))
        {
          TopoDS_Vertex V1, V2;
          TopExp::Vertices(anEdge, V1, V2);
          if (V1.IsSame(v1) || V2.IsSame(v1))
          {
            EE[j++] = anEdge;
          }
        }
      }
      for (k = 0; k < j; k++)
      {
        TopoDS_Shape aLocalShape = EE[k].Oriented(TopAbs_FORWARD);
        TopoDS_Edge  Eforward    = TopoDS::Edge(aLocalShape);
        Eforward.Free(true);
        TopoDS_Vertex V1, V2;
        TopExp::Vertices(Eforward, V1, V2);
        BRepAdaptor_Curve2d EEc(Eforward, aFace);
        gp_Pnt2d            p2d1, p2d2;
        p2d1 = EEc.Value(EEc.FirstParameter());
        p2d2 = EEc.Value(EEc.LastParameter());
        if (V1.IsSame(v1))
        {
          TopoDS_Vertex NewV =
            (p2d1.Distance(fPnt2d) <= Precision::Confusion()) ? FirstVert : EndVert;
          BB.Remove(Eforward, V1);
          BB.Add(Eforward, NewV.Oriented(TopAbs_FORWARD));
        }
        else
        {
          TopoDS_Vertex NewV =
            (p2d2.Distance(fPnt2d) <= Precision::Confusion()) ? FirstVert : EndVert;
          BB.Remove(Eforward, V2);
          BB.Add(Eforward, NewV.Oriented(TopAbs_REVERSED));
        }
      }

      isFirstFace    = false;
      CurFirstVertex = EndVert;
    }
    // Building new spherical face
    double                         Ufirst = RealLast(), Ulast = RealFirst();
    gp_Pnt2d                       p2d1, p2d2;
    NCollection_List<TopoDS_Shape> EdgesOfWire;
    TopoDS_Iterator                itw(SphereWire);
    for (; itw.More(); itw.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(itw.Value());
      EdgesOfWire.Append(anEdge);
      double                    f, l;
      occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(anEdge, aSphSurf, L, f, l);
      p2d1                           = aC2d->Value(f);
      p2d2                           = aC2d->Value(l);
      if (p2d1.X() < Ufirst)
      {
        Ufirst = p2d1.X();
      }
      if (p2d1.X() > Ulast)
      {
        Ulast = p2d1.X();
      }
      if (p2d2.X() < Ufirst)
      {
        Ufirst = p2d2.X();
      }
      if (p2d2.X() > Ulast)
      {
        Ulast = p2d2.X();
      }
    }
    NCollection_List<TopoDS_Shape>           NewEdges;
    TopoDS_Edge                              FirstEdge;
    NCollection_List<TopoDS_Shape>::Iterator itl(EdgesOfWire);
    for (; itl.More(); itl.Next())
    {
      FirstEdge = TopoDS::Edge(itl.Value());
      double                    f, l;
      occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(FirstEdge, aSphSurf, L, f, l);
      p2d1                           = aC2d->Value(f);
      p2d2                           = aC2d->Value(l);
      if (std::abs(p2d1.X() - Ufirst) <= Precision::Confusion())
      {
        EdgesOfWire.Remove(itl);
        break;
      }
    }
    NewEdges.Append(FirstEdge.Oriented(TopAbs_FORWARD));
    TopoDS_Vertex Vf1, CurVertex;
    TopExp::Vertices(FirstEdge, Vf1, CurVertex);
    itl.Initialize(EdgesOfWire);
    while (itl.More())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(itl.Value());
      TopoDS_Vertex      V1, V2;
      TopExp::Vertices(anEdge, V1, V2);
      if (V1.IsSame(CurVertex) || V2.IsSame(CurVertex))
      {
        NewEdges.Append(anEdge.Oriented(TopAbs_FORWARD));
        CurVertex = (V1.IsSame(CurVertex)) ? V2 : V1;
        EdgesOfWire.Remove(itl);
      }
      else
      {
        itl.Next();
      }
    }

    double Vfirst, Vlast;
    if (p2d1.Y() > 0.)
    {
      Vfirst = p2d1.Y();
      Vlast  = M_PI / 2.;
    }
    else
    {
      Vfirst = -M_PI / 2.;
      Vlast  = p2d1.Y();
    }
    TopoDS_Face NewSphericalFace =
      BRepLib_MakeFace(aSphSurf, Ufirst, Ulast, Vfirst, Vlast, Precision::Confusion());
    TopoDS_Edge OldEdge, DegEdge;
    for (Explo.Init(NewSphericalFace, TopAbs_EDGE); Explo.More(); Explo.Next())
    {
      DegEdge = TopoDS::Edge(Explo.Current());
      if (BRep_Tool::Degenerated(DegEdge))
      {
        break;
      }
    }
    TopoDS_Vertex DegVertex = TopExp::FirstVertex(DegEdge);
    for (Explo.Init(NewSphericalFace, TopAbs_EDGE); Explo.More(); Explo.Next())
    {
      OldEdge = TopoDS::Edge(Explo.Current());
      TopoDS_Vertex V1, V2;
      TopExp::Vertices(OldEdge, V1, V2);
      if (!V1.IsSame(DegVertex) && !V2.IsSame(DegVertex))
      {
        break;
      }
    }
    TopoDS_Vertex V1, V2;
    TopExp::Vertices(OldEdge, V1, V2);
    NCollection_List<TopoDS_Shape> LV1, LV2;
    LV1.Append(Vf1.Oriented(TopAbs_FORWARD));
    LV2.Append(CurVertex.Oriented(TopAbs_FORWARD));
    BRepTools_Substitution theSubstitutor;
    theSubstitutor.Substitute(V1.Oriented(TopAbs_FORWARD), LV1);
    if (!V1.IsSame(V2))
    {
      theSubstitutor.Substitute(V2.Oriented(TopAbs_FORWARD), LV2);
    }
    theSubstitutor.Substitute(OldEdge.Oriented(TopAbs_FORWARD), NewEdges);
    theSubstitutor.Build(NewSphericalFace);
    if (theSubstitutor.IsCopied(NewSphericalFace))
    {
      const NCollection_List<TopoDS_Shape>& listSh = theSubstitutor.Copy(NewSphericalFace);
      NewSphericalFace                             = TopoDS::Face(listSh.First());
    }

    if (myOffset < 0.)
    {
      NewSphericalFace.Reverse();
    }

    // Adding NewSphericalFace to the shell
    Explo.Init(myOffsetShape, TopAbs_SHELL);
    TopoDS_Shape theShell = Explo.Current();
    theShell.Free(true);
    BB.Add(theShell, NewSphericalFace);
    IsModified = true;
    if (!theShell.Closed())
    {
      if (BRep_Tool::IsClosed(theShell))
      {
        theShell.Closed(true);
      }
    }
  }
  //
  if (!IsModified)
  {
    return;
  }
  //
  if (myShape.ShapeType() == TopAbs_SOLID || myThickening)
  {
    // Explo.Init( myOffsetShape, TopAbs_SHELL );

    // if (Explo.More()) {
    //   TopoDS_Shape theShell = Explo.Current();
    //   theShell.Closed( true );
    // }

    int             NbShell = 0;
    TopoDS_Compound NC;
    TopoDS_Shape    S1;
    BB.MakeCompound(NC);

    TopoDS_Solid Sol;
    BB.MakeSolid(Sol);
    Sol.Closed(true);
    for (Explo.Init(myOffsetShape, TopAbs_SHELL); Explo.More(); Explo.Next())
    {
      TopoDS_Shell Sh = TopoDS::Shell(Explo.Current());
      // if (myThickening && myOffset > 0.)
      //   Sh.Reverse();
      NbShell++;
      if (Sh.Closed())
      {
        BB.Add(Sol, Sh);
      }
      else
      {
        BB.Add(NC, Sh);
        if (NbShell == 1)
        {
          S1 = Sh;
        }
      }
    }
    int  nbs       = Sol.NbChildren();
    bool SolIsNull = (nbs == 0);
    // Checking solid
    if (nbs > 1)
    {
      BRepCheck_Analyzer aCheck(Sol, false);
      if (!aCheck.IsValid())
      {
        NCollection_List<TopoDS_Shape> aSolList;
        CorrectSolid(Sol, aSolList);
        if (!aSolList.IsEmpty())
        {
          BB.Add(NC, Sol);
          NCollection_List<TopoDS_Shape>::Iterator aSLIt(aSolList);
          for (; aSLIt.More(); aSLIt.Next())
          {
            BB.Add(NC, aSLIt.Value());
          }
          SolIsNull = true;
        }
      }
    }
    //
    bool NCIsNull = (NC.NbChildren() == 0);
    if ((!SolIsNull) && (!NCIsNull))
    {
      BB.Add(NC, Sol);
      myOffsetShape = NC;
    }
    else if (SolIsNull && (!NCIsNull))
    {
      if (NbShell == 1)
      {
        myOffsetShape = S1;
      }
      else
      {
        myOffsetShape = NC;
      }
    }
    else if ((!SolIsNull) && NCIsNull)
    {
      myOffsetShape = Sol;
    }
    else
    {
      myOffsetShape = NC;
    }
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::Intersection3D(BRepOffset_Inter3d&          Inter,
                                           const Message_ProgressRange& theRange)
{
#ifdef OCCT_DEBUG
  if (ChronBuild)
  {
    std::cout << " INTERSECTION 3D:" << std::endl;
    Clock.Reset();
    Clock.Start();
  }
#endif
  Message_ProgressScope aPS(theRange, nullptr, (myFaces.Extent() && myJoin == GeomAbs_Arc) ? 2 : 1);

  // In the Complete Intersection mode, implemented currently for planar
  // solids only, there is no need to intersect the faces here.
  // This intersection will be performed in the method BuildShellsCompleteInter
  // where the special treatment is applied to produced faces.
  //
  // Make sure to match the parameters in which the method
  // BuildShellsCompleteInter is called.
  if (myInter && (myJoin == GeomAbs_Intersection) && myIsPlanar && !myThickening
      && myFaces.IsEmpty() && IsSolid(myShape))
  {
    return;
  }

  NCollection_List<TopoDS_Shape> OffsetFaces; // list of faces // created.
  MakeList(OffsetFaces, myInitOffsetFace, myFaces);

  if (!myFaces.IsEmpty())
  {
    bool InSide = (myOffset < 0.); // Temporary
    // it is necessary to calculate Inside taking account of the concavity or convexity of edges
    // between the cap and the part.

    if (myJoin == GeomAbs_Arc)
    {
      Inter.ContextIntByArc(myFaces,
                            InSide,
                            myAnalyse,
                            myInitOffsetFace,
                            myInitOffsetEdge,
                            aPS.Next());
    }
  }

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& NewEdges = Inter.NewEdges();
  if (myInter)
  {
    //-------------
    // Complete.
    //-------------
    Inter.CompletInt(OffsetFaces, myInitOffsetFace, aPS.Next());
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    // With every pair of offset faces intersected, a removed face too is
    // cut by the offsets of the faces that are no neighbours of it. Where
    // two walls are nearer than twice the thickness and their offsets pass
    // each other without meeting, the wall beside the removed face, cut off
    // flush by its surface, ends on the offset of the wall beyond: the rim
    // on the removed face reaches from the face's edge to that section, and
    // the section with the neighbour's own offset, further out and within
    // the other wall, bounds nothing. A cup turned of a wall 1.9 thick, its
    // floor removed 1 inward: the rim on the floor's plane is the ring from
    // the floor's edge (10.5) to the outer side's offset (11.406), the
    // inner side's offset (11.521) buried in the outer wall. Refused before
    // (sec 93, not solved: the floor). From fix level 5.
    //  - a section with a face further off is kept where it lies within the
    //    wall of a neighbour of the removed face: there it cuts that wall's
    //    end off. Elsewhere it is in the void and cuts nothing.
    //  - with such a section kept, a section with a neighbour's offset that
    //    lies within the wall of that face further off is left out of the
    //    removed face's loops.
    if (BRepOffset_FixLevel() >= 5 && myJoin == GeomAbs_Arc)
    {
      // <theE> out of the descendants of <theF>
      auto aForget = [&](const TopoDS_Shape& theF, const TopoDS_Shape& theE) {
        NCollection_List<TopoDS_Shape>& aLD = myAsDes->ChangeDescendant(theF);
        for (NCollection_List<TopoDS_Shape>::Iterator itD(aLD); itD.More();)
        {
          if (itD.Value().IsSame(theE))
          {
            aLD.Remove(itD);
          }
          else
          {
            itD.Next();
          }
        }
      };
      const double aT       = std::abs(myOffset);
      const double aInAWall = aT - std::max(1.e-3 * aT, 10. * myTol);
      // whether five points of <theE> are nearer to the face <theF> than the
      // thickness
      auto isWithin = [&](const TopoDS_Edge& theE, const TopoDS_Shape& theF) {
        BRepAdaptor_Curve aBAC(theE);
        if (Precision::IsInfinite(aBAC.FirstParameter())
            || Precision::IsInfinite(aBAC.LastParameter()))
        {
          return false;
        }
        for (int k = 0; k < 5; ++k)
        {
          const gp_Pnt aP = aBAC.Value(
            aBAC.FirstParameter()
            + (aBAC.LastParameter() - aBAC.FirstParameter()) * (k + 0.5) / 5.);
          BRepExtrema_DistShapeShape aDSS(BRepBuilderAPI_MakeVertex(aP).Vertex(), theF);
          if (!(aDSS.IsDone() && aDSS.NbSolution() > 0 && aDSS.Value() < aInAWall))
          {
            return false;
          }
        }
        return true;
      };
      for (int i = 1; i <= myFaces.Extent(); ++i)
      {
        const TopoDS_Face& aCF = TopoDS::Face(myFaces(i));
        // the removed face's edges and vertices, and the faces across them
        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aBeside;
        NCollection_List<TopoDS_Shape>                         aNeighbours;
        for (TopExp_Explorer anExpE(aCF, TopAbs_EDGE); anExpE.More(); anExpE.Next())
        {
          aBeside.Add(anExpE.Current());
          if (!myAnalyse.HasAncestor(anExpE.Current()))
          {
            continue;
          }
          for (NCollection_List<TopoDS_Shape>::Iterator itA(myAnalyse.Ancestors(anExpE.Current()));
               itA.More();
               itA.Next())
          {
            if (aBeside.Add(itA.Value()) && !myFaces.Contains(itA.Value()))
            {
              aNeighbours.Append(itA.Value());
            }
          }
        }
        for (TopExp_Explorer anExpV(aCF, TopAbs_VERTEX); anExpV.More(); anExpV.Next())
        {
          aBeside.Add(anExpV.Current());
        }
        NCollection_List<TopoDS_Shape>                         aFar;
        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aFarSections;
        for (NCollection_List<TopoDS_Shape>::Iterator itOF(OffsetFaces); itOF.More(); itOF.Next())
        {
          const TopoDS_Face&  anOF  = TopoDS::Face(itOF.Value());
          const TopoDS_Shape& aFrom = myInitOffsetFace.ImageFrom(anOF);
          if (aFrom.ShapeType() != TopAbs_FACE || aBeside.Contains(aFrom))
          {
            continue;
          }
          const int aNbBefore = NewEdges.Extent();
          Inter.ContextInter(aCF, anOF);
          bool isKept = false;
          for (int k = aNbBefore + 1; k <= NewEdges.Extent(); ++k)
          {
            const TopoDS_Edge aSection      = TopoDS::Edge(NewEdges(k));
            bool              isInNeighbour = false;
            for (NCollection_List<TopoDS_Shape>::Iterator itN(aNeighbours);
                 itN.More() && !isInNeighbour;
                 itN.Next())
            {
              isInNeighbour = isWithin(aSection, itN.Value());
            }
            aFarSections.Add(aSection);
            if (isInNeighbour)
            {
              isKept = true;
            }
            else
            {
              aForget(aCF, aSection);
              aForget(anOF, aSection);
            }
          }
          if (isKept)
          {
            aFar.Append(aFrom);
          }
        }
        if (aFar.IsEmpty())
        {
          continue;
        }
        const NCollection_List<TopoDS_Shape> aSections = myAsDes->Descendant(aCF);
        for (NCollection_List<TopoDS_Shape>::Iterator itS(aSections); itS.More(); itS.Next())
        {
          const TopoDS_Edge& aS = TopoDS::Edge(itS.Value());
          if (aBeside.Contains(aS) || aFarSections.Contains(aS) || BRep_Tool::Degenerated(aS))
          {
            continue;
          }
          bool isBuried = false;
          for (NCollection_List<TopoDS_Shape>::Iterator itF(aFar); itF.More() && !isBuried;
               itF.Next())
          {
            isBuried = isWithin(aS, itF.Value());
          }
          if (isBuried)
          {
            SHOW_TOPO_SHAPE(aS, "ContextSectionBuried");
            aForget(aCF, aS);
          }
        }
      }
    }
    if (myJoin == GeomAbs_Intersection)
    {
      BRepOffset_Tool::CorrectOrientation(myFaceComp,
                                          NewEdges,
                                          myAsDes,
                                          myInitOffsetFace,
                                          myOffset);
    }
  }
  else
  {
    //--------------------------------
    // Only between neighbor faces.
    //--------------------------------
    Inter.ConnexIntByArc(OffsetFaces, myFaceComp, myAnalyse, myInitOffsetFace, aPS.Next());
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }

    // A tube closing a removed face's tangent edge (ToContext) meets the
    // offsets of the faces at the edge's ends: nothing else intersects it.
    NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
      aVF;
    TopExp::MapShapesAndAncestors(myFaceComp, TopAbs_VERTEX, TopAbs_FACE, aVF);
    for (int i = 1; i <= myFaces.Extent(); ++i)
    {
      for (TopExp_Explorer anExpE(myFaces(i), TopAbs_EDGE); anExpE.More(); anExpE.Next())
      {
        const TopoDS_Shape& E = anExpE.Current();
        if (!myInitOffsetFace.HasImage(E) || !myAnalyse.HasAncestor(E))
        {
          continue;
        }
        const TopoDS_Face& aTF = TopoDS::Face(myInitOffsetFace.Image(E).First());
        const TopoDS_Shape& aN = myAnalyse.Ancestors(E).First();
        for (TopoDS_Iterator anItV(E); anItV.More(); anItV.Next())
        {
          const NCollection_List<TopoDS_Shape>* pLF = aVF.Seek(anItV.Value());
          if (!pLF)
          {
            continue;
          }
          for (NCollection_List<TopoDS_Shape>::Iterator anItF(*pLF); anItF.More(); anItF.Next())
          {
            if (anItF.Value().IsSame(aN) || !myInitOffsetFace.HasImage(anItF.Value()))
            {
              continue;
            }
            Inter.FaceInter(aTF,
                            TopoDS::Face(myInitOffsetFace.Image(anItF.Value()).First()),
                            myInitOffsetFace);
          }
        }
        // And where the face beside the removed one has no offset -- a
        // fillet, the thickness its radius or more inward, its offset turned
        // inside out and not kept (BuildOffsetByArc) -- the tube meets the
        // offsets of the faces beyond it, which nothing else brings to the
        // rim: the tube's top removed inward by more than the fillets'
        // radius, the two tubes cut by each other and the walls' offsets
        // left standing past them. From fix level 5.
        if (BRepOffset_FixLevel() >= 5 && aN.ShapeType() == TopAbs_FACE && !myFaces.Contains(aN)
            && !myInitOffsetFace.HasImage(aN))
        {
          NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aBeyond;
          for (TopExp_Explorer anExpN(aN, TopAbs_EDGE); anExpN.More(); anExpN.Next())
          {
            if (!myAnalyse.HasAncestor(anExpN.Current()))
            {
              continue;
            }
            for (NCollection_List<TopoDS_Shape>::Iterator anItF(
                   myAnalyse.Ancestors(anExpN.Current()));
                 anItF.More();
                 anItF.Next())
            {
              const TopoDS_Shape& aB = anItF.Value();
              if (aB.IsSame(aN) || myFaces.Contains(aB) || !myInitOffsetFace.HasImage(aB)
                  || !aBeyond.Add(aB))
              {
                continue;
              }
              const int aNbNew = NewEdges.Extent();
              Inter.FaceInter(aTF,
                              TopoDS::Face(myInitOffsetFace.Image(aB).First()),
                              myInitOffsetFace);
              if (NewEdges.Extent() > aNbNew)
              {
                // The tube is cut by a closed edge more, and of its bands
                // the one that stays may lie between two of them: every
                // band is made (BRepAlgo_LoopEverySeamBand), and those that
                // hang or lie within another tube are dropped as they are.
                theIsEverySeamBand = true;
                BRepAlgo_LoopEverySeamBand::Set(true);
              }
            }
          }
        }
      }
    }
    // Two tubes of one removed face that pass through each other, in a thick
    // solid's last attempt (ToContext): each is cut by the other. No section
    // found, they still pass through each other, which from fix level 5 is
    // refused.
    for (NCollection_List<TopoDS_Shape>::Iterator itP(theTubePairs); itP.More(); itP.Next())
    {
      const TopoDS_Shape aE1 = itP.Value();
      itP.Next();
      const TopoDS_Shape& aE2 = itP.Value();
      if (!myInitOffsetFace.HasImage(aE1) || !myInitOffsetFace.HasImage(aE2))
      {
        continue;
      }
      theHasCutTubePair = true;
      const int aNbNew  = NewEdges.Extent();
      Inter.FaceInter(TopoDS::Face(myInitOffsetFace.Image(aE1).First()),
                      TopoDS::Face(myInitOffsetFace.Image(aE2).First()),
                      myInitOffsetFace);
      if (NewEdges.Extent() == aNbNew && BRepOffset_FixLevel() >= 5)
      {
        myError = BRepOffset_UnknownError;
        return;
      }
    }
    // A removed face is cut by the offsets of its neighbours and by the
    // tubes that end on it. The tube round an edge of a neighbour that does
    // not reach the removed face, and the sphere round a vertex of a
    // neighbour that is not on it, are no neighbours of it, and were left
    // whole where they pass its surface: a box with its top's edges
    // chamfered 1 down and 3 across, the top removed outward by more than
    // 1.027 -- the spheres round the chamfers' lower corners, at 9, rise
    // above the top's plane at 10, where the tube between two chamfers
    // ends on them. The tube's face kept the whole of its end and the whole
    // of its section with the plane, which cross each other twice: invalid
    // from 1.03 to 1.05. From fix level 5 such a tube or sphere is cut by
    // the removed face's surface, and the section
    // kept where it lies on the offset of the shape -- at the thickness
    // from it, as the rim's outer border does. Only for an answer that was
    // not valid, asked again (theIsCuttingFarRounds): such a section is no
    // border of the rim wherever the surface carried on meets the offset
    // (#613's cylinder under a cone 1.5 deg off it, removed 1 outward: the
    // cylinder carried on runs within the cone's wall to a tube round the
    // cone's far edge, 30 above the removed face; cut there, refused).
    if (BRepOffset_FixLevel() >= 5 && theIsCuttingFarRounds)
    {
      const double aT     = std::abs(myOffset);
      const double aSlack = std::max(1.e-3 * aT, 10. * myTol);
      // <theE> out of the descendants of <theF>
      auto aForget = [&](const TopoDS_Shape& theF, const TopoDS_Shape& theE) {
        NCollection_List<TopoDS_Shape>& aLD = myAsDes->ChangeDescendant(theF);
        for (NCollection_List<TopoDS_Shape>::Iterator itD(aLD); itD.More();)
        {
          if (itD.Value().IsSame(theE))
          {
            aLD.Remove(itD);
          }
          else
          {
            itD.Next();
          }
        }
      };
      // whether five points of <theE> are at the thickness from the shape
      auto isOnTheOffset = [&](const TopoDS_Edge& theE) {
        BRepAdaptor_Curve aBAC(theE);
        if (Precision::IsInfinite(aBAC.FirstParameter())
            || Precision::IsInfinite(aBAC.LastParameter()))
        {
          return false;
        }
        for (int k = 0; k < 5; ++k)
        {
          const gp_Pnt aP = aBAC.Value(
            aBAC.FirstParameter()
            + (aBAC.LastParameter() - aBAC.FirstParameter()) * (k + 0.5) / 5.);
          BRepExtrema_DistShapeShape aDSS(BRepBuilderAPI_MakeVertex(aP).Vertex(), myFaceComp);
          if (!(aDSS.IsDone() && aDSS.NbSolution() > 0 && std::abs(aDSS.Value() - aT) < aSlack))
          {
            return false;
          }
        }
        return true;
      };
      // whether none of nine points of <theE> is at the thickness from the
      // shape, within ten times the tolerance (a section not yet cut to
      // length runs on past the offset at its ends, and is on it between)
      auto isNowhereOnTheOffset = [&](const TopoDS_Edge& theE) {
        BRepAdaptor_Curve aBAC(theE);
        if (Precision::IsInfinite(aBAC.FirstParameter())
            || Precision::IsInfinite(aBAC.LastParameter()))
        {
          return false;
        }
        for (int k = 0; k < 9; ++k)
        {
          const gp_Pnt aP = aBAC.Value(
            aBAC.FirstParameter()
            + (aBAC.LastParameter() - aBAC.FirstParameter()) * (k + 0.5) / 9.);
          BRepExtrema_DistShapeShape aDSS(BRepBuilderAPI_MakeVertex(aP).Vertex(), myFaceComp);
          if (!(aDSS.IsDone() && aDSS.NbSolution() > 0)
              || std::abs(aDSS.Value() - aT) < 10. * myTol)
          {
            return false;
          }
        }
        return true;
      };
      // The section bounds, of the tube or sphere <theOF>, the part on the
      // solid's side of the removed face <theCF>: turned round in the face's
      // descendants where it runs the other way (the intersection orients it
      // as for two offset faces across an edge, which a far tube is not).
      auto aKeepBelow = [&](const TopoDS_Face& theCF, const TopoDS_Face& theOF,
                            const TopoDS_Edge& theE) {
        double                          aF, aL;
        const occ::handle<Geom2d_Curve> aC2d = BRep_Tool::CurveOnSurface(theE, theOF, aF, aL);
        const occ::handle<Geom2d_Curve> aC2dCap = BRep_Tool::CurveOnSurface(theE, theCF, aF, aL);
        if (aC2d.IsNull() || aC2dCap.IsNull())
        {
          return;
        }
        double aF1, aL1;
        BRep_Tool::Range(theE, aF1, aL1);
        const double aMid = 0.5 * (aF1 + aL1);
        gp_Pnt2d     aP2d;
        gp_Vec2d     aD2d;
        aC2d->D1(aMid, aP2d, aD2d);
        const BRepAdaptor_Surface aSurf(theOF, false);
        gp_Pnt                    aP;
        gp_Vec                    aDu, aDv;
        aSurf.D1(aP2d.X(), aP2d.Y(), aP, aDu, aDv);
        // to the left of the curve in the face's parameters
        const gp_Vec aLeft = aDu * (-aD2d.Y()) + aDv * aD2d.X();
        const gp_Pnt2d            aPCap = aC2dCap->Value(aMid);
        const BRepAdaptor_Surface aCap(theCF, false);
        gp_Pnt                    aQ;
        gp_Vec                    aCu, aCv;
        aCap.D1(aPCap.X(), aPCap.Y(), aQ, aCu, aCv);
        gp_Vec aOut = aCu.Crossed(aCv);
        if (theCF.Orientation() == TopAbs_REVERSED)
        {
          aOut.Reverse();
        }
        if (aLeft.Magnitude() < gp::Resolution() || aOut.Magnitude() < gp::Resolution())
        {
          return;
        }
        NCollection_List<TopoDS_Shape>& aLD = myAsDes->ChangeDescendant(theOF);
        for (NCollection_List<TopoDS_Shape>::Iterator itD(aLD); itD.More(); itD.Next())
        {
          if (!itD.Value().IsSame(theE))
          {
            continue;
          }
          const bool isReversed = itD.Value().Orientation() == TopAbs_REVERSED;
          // the side the edge keeps of the face, as it is oriented there
          const double aSide = aLeft.Dot(aOut) * (isReversed ? -1. : 1.);
          if (aSide > 0.)
          {
            itD.ChangeValue().Reverse();
          }
        }
      };
      for (int i = 1; i <= myFaces.Extent(); ++i)
      {
        const TopoDS_Face& aCF = TopoDS::Face(myFaces(i));
        // A section of the removed face with a neighbour's offset that is not
        // on the offset of the shape bounds no rim: the neighbour's offset has
        // passed wholly beyond the removed face there, and the tube round its
        // far edge closes the wall below it.
        if (myAsDes->HasDescendant(aCF))
        {
          NCollection_List<TopoDS_Shape> aStray;
          for (NCollection_List<TopoDS_Shape>::Iterator itD(myAsDes->Descendant(aCF)); itD.More();
               itD.Next())
          {
            if (itD.Value().ShapeType() == TopAbs_EDGE && NewEdges.Contains(itD.Value())
                && isNowhereOnTheOffset(TopoDS::Edge(itD.Value())))
            {
              aStray.Append(itD.Value());
            }
          }
          for (NCollection_List<TopoDS_Shape>::Iterator itS(aStray); itS.More(); itS.Next())
          {
            NCollection_List<TopoDS_Shape> anAsc;
            if (myAsDes->HasAscendant(itS.Value()))
            {
              anAsc = myAsDes->Ascendant(itS.Value());
            }
            for (NCollection_List<TopoDS_Shape>::Iterator itA(anAsc); itA.More(); itA.Next())
            {
              aForget(itA.Value(), itS.Value());
            }
          }
        }
        // the removed face's edges and vertices, and the faces across them
        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aBeside, aSeen;
        NCollection_List<TopoDS_Shape>                         aNeighbours;
        for (TopExp_Explorer anExpE(aCF, TopAbs_EDGE); anExpE.More(); anExpE.Next())
        {
          aBeside.Add(anExpE.Current());
          if (!myAnalyse.HasAncestor(anExpE.Current()))
          {
            continue;
          }
          for (NCollection_List<TopoDS_Shape>::Iterator itA(myAnalyse.Ancestors(anExpE.Current()));
               itA.More();
               itA.Next())
          {
            if (aBeside.Add(itA.Value()) && !myFaces.Contains(itA.Value()))
            {
              aNeighbours.Append(itA.Value());
            }
          }
        }
        for (TopExp_Explorer anExpV(aCF, TopAbs_VERTEX); anExpV.More(); anExpV.Next())
        {
          aBeside.Add(anExpV.Current());
        }
        for (NCollection_List<TopoDS_Shape>::Iterator itN(aNeighbours); itN.More(); itN.Next())
        {
          for (int aType = 0; aType < 2; ++aType)
          {
            for (TopExp_Explorer anExpS(itN.Value(), aType == 0 ? TopAbs_EDGE : TopAbs_VERTEX);
                 anExpS.More();
                 anExpS.Next())
            {
              const TopoDS_Shape& aSub = anExpS.Current();
              if (aBeside.Contains(aSub) || !aSeen.Add(aSub) || !myInitOffsetFace.HasImage(aSub))
              {
                continue;
              }
              if (aType == 0)
              {
                // a tube with an end on the removed face is cut by it already
                bool isTouching = false;
                for (TopoDS_Iterator anItV(aSub); anItV.More(); anItV.Next())
                {
                  isTouching = isTouching || aBeside.Contains(anItV.Value());
                }
                if (isTouching)
                {
                  continue;
                }
              }
              const TopoDS_Shape& anImg = myInitOffsetFace.Image(aSub).First();
              if (anImg.ShapeType() != TopAbs_FACE)
              {
                continue;
              }
              const TopoDS_Face& anOF = TopoDS::Face(anImg);
              const int aNbBefore = NewEdges.Extent();
              Inter.ContextInter(aCF, anOF);
              for (int k = aNbBefore + 1; k <= NewEdges.Extent(); ++k)
              {
                const TopoDS_Edge aSection = TopoDS::Edge(NewEdges(k));
                if (!isOnTheOffset(aSection))
                {
                  aForget(aCF, aSection);
                  aForget(anOF, aSection);
                }
                else
                {
                  aKeepBelow(aCF, anOF, aSection);
                }
              }
            }
          }
        }
      }
    }
  }
#ifdef OCCT_DEBUG
  if (ChronBuild)
    Clock.Show();
#endif

  // Look up new edges and replace AsDes accordingly

  for (int ii = 1; ii <= NewEdges.Extent(); ++ii)
  {
    const TopoDS_Shape& NE = NewEdges(ii);
    if (!myInitOffsetEdge.IsImage(NE))
    {
      SHOW_TOPO_SHAPE(NE, "ReplaceAsDesSkipNE");
      continue;
    }
    const TopoDS_Shape& E = myInitOffsetEdge.ImageFrom(NE);
    // An edge for an edge. A vertex has edges for images too, the ends of
    // the tubes that meet at it, and it has an ascendant where it bounds an
    // edge only the removed face holds -- a pole's degenerated edge, which
    // then had a tube's arc for a vertex.
    if (E.ShapeType() == TopAbs_EDGE && myAsDes->HasAscendant(E))
    {
      SHOW_TOPO_SHAPE(E, "ReplaceAsDes");
      SHOW_TOPO_SHAPE(NE, "ReplaceAsDesWith");
      myAsDes->Replace(E, NE);
      continue;
    }

    // A vertex's images are the ends of the tubes that meet at it, each its
    // own tube's: one does not stand for another. Two tubes at a corner of
    // the removed face (a chamfered box, a side removed outward): the first
    // tube's end was replaced by the second's trace on the removed face, in
    // the first tube too.
    if (E.ShapeType() == TopAbs_VERTEX)
    {
      continue;
    }
    const NCollection_List<TopoDS_Shape>& LE = myInitOffsetEdge.Image(E);
    for (NCollection_List<TopoDS_Shape>::Iterator itL(LE); itL.More(); itL.Next())
    {
      const TopoDS_Shape& OE = itL.Value();
      if (OE.IsSame(NE))
      {
        continue;
      }
      if (!myAsDes->HasAscendant(OE))
      {
        SHOW_TOPO_SHAPE(E, "ReplaceAsDesSkipE2");
        SHOW_TOPO_SHAPE(OE, "ReplaceAsDesSkipOE2");
        SHOW_TOPO_SHAPE(NE, "ReplaceAsDesSkipNE2");
        continue;
      }
      SHOW_TOPO_SHAPE(OE, "ReplaceAsDes");
      SHOW_TOPO_SHAPE(NE, "ReplaceAsDesWith");
      myAsDes->Replace(OE, NE);
    }
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::Intersection2D(
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& Modif,
  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& NewEdges,
  const Message_ProgressRange&                                         theRange)
{
#ifdef OCCT_DEBUG
  if (ChronBuild)
  {
    std::cout << " INTERSECTION 2D:" << std::endl;
    Clock.Reset();
    Clock.Start();
  }
#endif
  //--------------------------------------------------------
  // calculate intersections2d on faces concerned by
  // intersection3d
  //---------------------------------------------------------
  // NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator it(Modif);
  //-----------------------------------------------
  // Intersection of edges 2 by 2.
  //-----------------------------------------------
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
                        aDMVV;
  int                   i;
  Message_ProgressScope aPS(theRange, "Intersection 2D", Modif.Extent());
  for (i = 1; i <= Modif.Extent(); i++)
  {
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    const TopoDS_Face& F = TopoDS::Face(Modif(i));
    BRepOffset_Inter2d::Compute(myAsDes,
                                F,
                                NewEdges,
                                myTol,
                                myEdgeIntEdges,
                                aDMVV,
                                aPS.Next(),
                                &myFaces);
  }
  //
  BRepOffset_Inter2d::FuseVertices(aDMVV, myAsDes, myImageVV);
  //
#ifdef OCCT_DEBUG
  if (AffichInt2d)
  {
    DEBVerticesControl(NewEdges, myAsDes);
  }
  if (ChronBuild)
    Clock.Show();
#endif
}

//=================================================================================================

void BRepOffset_MakeOffset::MakeLoops(
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& Modif,
  const Message_ProgressRange&                                   theRange)
{
#ifdef OCCT_DEBUG
  if (ChronBuild)
  {
    std::cout << " DEBOUCLAGE 2D:" << std::endl;
    Clock.Reset();
    Clock.Start();
  }
#endif
  // NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator    it(Modif);
  NCollection_List<TopoDS_Shape> LF, LC;
  //-----------------------------------------
  // unwinding of faces // modified.
  //-----------------------------------------
  int i;
  for (i = 1; i <= Modif.Extent(); i++)
  {
    if (!myFaces.Contains(Modif(i)))
    {
      LF.Append(Modif(i));
    }
  }
  //
  Message_ProgressScope aPS(theRange, nullptr, LF.Extent() + myFaces.Extent());
  if ((myJoin == GeomAbs_Intersection) && myInter && myIsPlanar)
  {
    BuildSplitsOfTrimmedFaces(LF, myAsDes, myImageOffset, aPS.Next(LF.Extent()));
  }
  else
  {
    myMakeLoops.Build(LF, myAsDes, myImageOffset, myImageVV, aPS.Next(LF.Extent()));
    // Of the pieces a moved face was built in, the ones that hang and lie
    // nearer to another moved face than that one is moved are no part of
    // the offset (fix level 5; the Arc join, which drops a face the offset
    // turns inside out -- with the Intersection join that face stays, and
    // the answer without the pieces is wrong another way).
    if (myJoin == GeomAbs_Arc && BRepOffset_FixLevel() >= 5
        && DropPiecesNearerThanTheOffset(LF,
                                         myFaceComp,
                                         myFaces,
                                         myInitOffsetFace,
                                         myFaceOffset,
                                         myOffset,
                                         myTol,
                                         myImageOffset))
    {
      theTookNearPieces = true;
    }
  }
  if (!aPS.More())
  {
    myError = BRepOffset_UserBreak;
    return;
  }

  //-----------------------------------------
  // unwinding of caps.
  //-----------------------------------------
  for (i = 1; i <= myFaces.Extent(); i++)
  {
    LC.Append(myFaces(i));
  }

  bool InSide = true;
  if (myOffset > 0)
  {
    InSide = false;
  }
  myMakeLoops.BuildOnContext(LC, myAnalyse, myAsDes, myImageOffset, InSide, aPS.Next(LC.Extent()));
  // The Intersection join extends a removed face too, and its rim may be
  // built in two: the bottom of a cylinder with a step cut off it, removed,
  // inward, gave a second piece under the step, out of the solid where the
  // step was cut away. A rim may run past its face -- the step's wall
  // removed, up its plane to the ceiling's offset, in the solid -- but not to
  // the side of the solid away from the thickness: the piece is dropped, if
  // another is kept.
  // (A shape of one solid only.)
  TopoDS_Shape aSolid;
  for (TopExp_Explorer aExpSol(myInitialShape, TopAbs_SOLID); aExpSol.More(); aExpSol.Next())
  {
    aSolid = aSolid.IsNull() ? aExpSol.Current() : TopoDS_Shape();
    if (aSolid.IsNull())
    {
      break;
    }
  }
  if (myJoin == GeomAbs_Intersection && !aSolid.IsNull())
  {
    BRepClass3d_SolidClassifier   aSC(aSolid);
    occ::handle<IntTools_Context> aCtx    = new IntTools_Context();
    const TopAbs_State            aStAway = InSide ? TopAbs_OUT : TopAbs_IN;
    for (NCollection_List<TopoDS_Shape>::Iterator itC(LC); itC.More(); itC.Next())
    {
      if (!myImageOffset.HasImage(itC.Value()) || myImageOffset.Image(itC.Value()).Extent() < 2)
      {
        continue;
      }
      const NCollection_List<TopoDS_Shape> aLIm = myImageOffset.Image(itC.Value());
      NCollection_List<TopoDS_Shape>       aLAway;
      for (NCollection_List<TopoDS_Shape>::Iterator itI(aLIm); itI.More(); itI.Next())
      {
        gp_Pnt   aP;
        gp_Pnt2d aP2d;
        if (BOPTools_AlgoTools3D::PointInFace(TopoDS::Face(itI.Value()), aP, aP2d, aCtx) == 0)
        {
          aSC.Perform(aP, Precision::Confusion());
          if (aSC.State() == aStAway)
          {
            aLAway.Append(itI.Value());
          }
        }
      }
      if (aLAway.Extent() < aLIm.Extent())
      {
        for (NCollection_List<TopoDS_Shape>::Iterator itA(aLAway); itA.More(); itA.Next())
        {
          SHOW_TOPO_SHAPE(itA.Value(), "RimPieceAway");
          myImageOffset.Remove(itA.Value());
        }
      }
    }
  }

  TopExp_Explorer                          Exp;
  NCollection_List<TopoDS_Shape>::Iterator itl;
  for (i = 1; i <= myFaces.Extent(); i++)
  {
    const TopoDS_Shape& aFace = myFaces(i);
    for (Exp.Init(aFace, TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      const TopoDS_Shape& anEdge = Exp.Current();
      if (!myImageOffset.HasImage(anEdge))
      {
        continue;
      }

      const NCollection_List<TopoDS_Shape>& LE = myImageOffset.Image(anEdge);
      if (LE.Extent() == 1 && LE.First().IsSame(anEdge))
      {
        continue;
      }
      for (itl.Initialize(myAnalyse.Ancestors(anEdge)); itl.More(); itl.Next())
      {
        if (!itl.Value().IsSame(aFace))
        {
          Modif.Add(itl.Value());
          SHOW_TOPO_SHAPE(itl.Value(), "Modif");
        }
      }
    }
  }

#ifdef OCCT_DEBUG
  if (ChronBuild)
    Clock.Show();
#endif
}

//=======================================================================
// function : MakeFaces
// purpose  : Reconstruction of topologically unchanged faces that
//           share edges that were reconstructed.
//=======================================================================

void BRepOffset_MakeOffset::MakeFaces(
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& /*Modif*/,
  const Message_ProgressRange& theRange)
{
#ifdef OCCT_DEBUG
  if (ChronBuild)
  {
    std::cout << " RECONSTRUCTION OF FACES:" << std::endl;
    Clock.Reset();
    Clock.Start();
  }
#endif
  NCollection_List<TopoDS_Shape>::Iterator               itr;
  const NCollection_List<TopoDS_Shape>&                  Roots = myInitOffsetFace.Roots();
  NCollection_List<TopoDS_Shape>                         LOF;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> MOF;
  //----------------------------------
  // Loop on all faces //.
  //----------------------------------
  for (itr.Initialize(Roots); itr.More(); itr.Next())
  {
    SHOW_TOPO_SHAPE(itr.Value(), "BuildFacesRoot");
    // Each of the face's pieces, not the first alone: the side of a cylinder
    // with a slot along its bottom, the left wall removed inward with the
    // Intersection join, comes in two -- the ceiling's closed section with
    // it trimmed to one span over the far side -- and the second piece holds
    // the lip's edges, cut where the lip meets the ceiling. Left as built, it
    // kept them whole, the lip had a free edge there, and the offset was
    // refused (the right wall, whose lip edges the first piece holds, came
    // out right).
    for (NCollection_List<TopoDS_Shape>::Iterator itFI(myInitOffsetFace.Image(itr.Value()));
         itFI.More();
         itFI.Next())
    {
      TopoDS_Face FI = TopoDS::Face(itFI.Value());
      if (!myImageOffset.HasImage(FI))
      {
        LOF.Append(FI);
        SHOW_TOPO_SHAPE(FI, "BuildFacesImage");
      }
      else
      {
        SHOW_TOPO_SHAPE(FI, "BuildFacesImage", myImageOffset.Image(FI));
        // A face built before a later loop cut one of its edges still holds the
        // edge whole: the tube closing a removed face's tangent edge, its edge
        // on the removed face cut where the face's own outline crosses it. The
        // rim took the pieces, the tube kept the edge, and the shell had a free
        // edge there. Such a face takes the pieces too.
        const NCollection_List<TopoDS_Shape> aLIm = myImageOffset.Image(FI);
        for (NCollection_List<TopoDS_Shape>::Iterator itIm(aLIm); itIm.More(); itIm.Next())
        {
          const TopoDS_Face& aBuilt = TopoDS::Face(itIm.Value());
          auto               isCut  = [this](const TopoDS_Shape& theE) {
            if (!myImageOffset.HasImage(theE))
            {
              return false;
            }
            const NCollection_List<TopoDS_Shape>& aLCE = myImageOffset.Image(theE);
            return !(aLCE.Extent() == 1 && aLCE.First().IsSame(theE));
          };
          bool hasCut = false;
          for (TopExp_Explorer anExpE(aBuilt, TopAbs_EDGE); anExpE.More() && !hasCut; anExpE.Next())
          {
            hasCut = isCut(anExpE.Current());
          }
          if (!hasCut)
          {
            continue;
          }
          BRep_Builder aBB;
          TopoDS_Face  aNew = TopoDS::Face(aBuilt.EmptyCopied().Oriented(TopAbs_FORWARD));
          for (TopoDS_Iterator itW(aBuilt.Oriented(TopAbs_FORWARD)); itW.More(); itW.Next())
          {
            if (itW.Value().ShapeType() != TopAbs_WIRE)
            {
              aBB.Add(aNew, itW.Value());
              continue;
            }
            TopoDS_Wire aNW;
            aBB.MakeWire(aNW);
            for (TopoDS_Iterator itE(itW.Value().Oriented(TopAbs_FORWARD)); itE.More(); itE.Next())
            {
              const TopoDS_Shape& aE = itE.Value();
              if (!isCut(aE))
              {
                aBB.Add(aNW, aE);
                continue;
              }
              for (NCollection_List<TopoDS_Shape>::Iterator itP(myImageOffset.Image(aE));
                   itP.More();
                   itP.Next())
              {
                aBB.Add(aNW, itP.Value().Oriented(aE.Orientation()));
              }
            }
            aNW.Closed(itW.Value().Closed());
            aBB.Add(aNew, aNW.Oriented(itW.Value().Orientation()));
          }
          aNew.Orientation(aBuilt.Orientation());
          SHOW_TOPO_SHAPE(aBuilt, "BuiltFaceTakesPieces", aNew);
          myImageOffset.Remove(aBuilt);
          if (myImageOffset.HasImage(FI))
          {
            myImageOffset.Add(FI, aNew);
          }
          else
          {
            myImageOffset.Bind(FI, aNew);
          }
        }
      }
    }
  }
  for (int ii = 1; ii <= myFaces.Extent(); ++ii)
  {
    const TopoDS_Shape& F = myFaces(ii);
    for (TopExp_Explorer Exp(F, TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      const TopoDS_Shape& E = Exp.Current();
      if (!myImageOffset.HasImage(E) || !myAnalyse.HasAncestor(E))
      {
        continue;
      }
      SHOW_TOPO_SHAPE(E, "BuildFacesRootE", myImageOffset.Image(E));
      const NCollection_List<TopoDS_Shape>& LA = myAnalyse.Ancestors(E);
      for (itr.Initialize(LA); itr.More(); itr.Next())
      {
        const TopoDS_Shape& OF = itr.Value();
        if (!OF.IsSame(F) && MOF.Add(OF))
        {
          SHOW_TOPO_SHAPE(OF, "BuildFacesRootOF");
          LOF.Append(OF);
          NCollection_List<TopoDS_Shape> LE;
          for (TopExp_Explorer Exp1(OF, TopAbs_EDGE); Exp1.More(); Exp1.Next())
          {
            LE.Append(Exp1.Current());
          }
          myAsDes->Add(OF, LE);
        }
      }
    }
  }

  //
  Message_ProgressScope aPS(theRange, nullptr, 1);
  if ((myJoin == GeomAbs_Intersection) && myInter && myIsPlanar)
  {
    BuildSplitsOfTrimmedFaces(LOF, myAsDes, myImageOffset, aPS.Next());
  }
  else
  {
    myMakeLoops.BuildFaces(LOF, myAsDes, myImageOffset, aPS.Next());
  }
  if (!aPS.More())
  {
    myError = BRepOffset_UserBreak;
    return;
  }
#ifdef OCCT_DEBUG
  if (ChronBuild)
    Clock.Show();
#endif
}

//=======================================================================
// function : UpdateInitOffset
// purpose  : Update and cleaning of myInitOffset
//=======================================================================
static void UpdateInitOffset(BRepAlgo_Image&         myInitOffset,
                             BRepAlgo_Image&         myImageOffset,
                             const TopoDS_Shape&     myOffsetShape,
                             const TopAbs_ShapeEnum& theShapeType) // skv
{
  BRepAlgo_Image                           NIOF;
  const NCollection_List<TopoDS_Shape>&    Roots = myInitOffset.Roots();
  NCollection_List<TopoDS_Shape>::Iterator it(Roots);
  for (; it.More(); it.Next())
  {
    NIOF.SetRoot(it.Value());
  }
  for (it.Initialize(Roots); it.More(); it.Next())
  {
    const TopoDS_Shape&            SI = it.Value();
    NCollection_List<TopoDS_Shape> LI;
    NCollection_List<TopoDS_Shape> L1;
    myInitOffset.LastImage(SI, L1);
    NCollection_List<TopoDS_Shape>::Iterator itL1(L1);
    for (; itL1.More(); itL1.Next())
    {
      const TopoDS_Shape&            O1 = itL1.Value();
      NCollection_List<TopoDS_Shape> L2;
      myImageOffset.LastImage(O1, L2);
      LI.Append(L2);
    }
    NIOF.Bind(SI, LI);
  }
  //  Modified by skv - Mon Apr  4 18:17:27 2005 Begin
  //  Supporting history.
  //   NIOF.Filter(myOffsetShape,TopAbs_FACE);
  NIOF.Filter(myOffsetShape, theShapeType);
  //  Modified by skv - Mon Apr  4 18:17:27 2005 End
  myInitOffset = NIOF;
}

//=================================================================================================

void BRepOffset_MakeOffset::MakeMissingWalls(const Message_ProgressRange& theRange)
{
  // clang-format off
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> Contours; //Start vertex + list of connected edges (free boundary)
  // clang-format on
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>
         MapEF; // Edges of contours: edge + face
  double OffsetVal = std::abs(myOffset);

  FillContours(myFaceComp, myAnalyse, Contours, MapEF);

  Message_ProgressScope aPS(theRange, "Making missing walls", Contours.Extent());
  for (int ic = 1; ic <= Contours.Extent(); ic++, aPS.Next())
  {
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    TopoDS_Vertex                            StartVertex = TopoDS::Vertex(Contours.FindKey(ic));
    TopoDS_Edge                              StartEdge;
    const NCollection_List<TopoDS_Shape>&    aContour = Contours(ic);
    NCollection_List<TopoDS_Shape>::Iterator itl(aContour);
    bool                                     FirstStep = true;
    TopoDS_Edge                              PrevEdge;
    TopoDS_Vertex                            PrevVertex         = StartVertex;
    bool                                     isBuildFromScratch = false; // Problems with edges.
    for (; itl.More(); itl.Next())
    {
      TopoDS_Edge anEdge      = TopoDS::Edge(itl.Value());
      TopoDS_Face aFaceOfEdge = TopoDS::Face(MapEF(anEdge));

      // Check for offset existence.
      if (!myInitOffsetEdge.HasImage(anEdge))
      {
        continue;
      }

      // Check for existence of two different vertices.
      NCollection_List<TopoDS_Shape> LOE, LOE2;
      myInitOffsetEdge.LastImage(anEdge, LOE);
      myImageOffset.LastImage(LOE.Last(), LOE2);
      TopoDS_Edge   OE = TopoDS::Edge(LOE2.Last());
      TopoDS_Vertex V1, V2, V3, V4;
      TopExp::Vertices(OE, V4, V3);
      TopExp::Vertices(anEdge, V1, V2);
      double                        aF, aL;
      const occ::handle<Geom_Curve> aC = BRep_Tool::Curve(anEdge, aF, aL);
      if (V3.IsNull() && V4.IsNull())
      {
        // Initially offset edge is created without vertices.
        // Then edge is trimmed by intersection line between
        // two adjacent extended offset faces and get vertices.
        // When intersection lines are invalid for any reason,
        // (one reason is mixed connectivity of faces)
        // algorithm of cutting offset edge by intersection line
        // can fail and offset edge cannot get vertices.
        // Following workaround is only to avoid exception if V3 and V4 are Null
        // Vertex points are invalid.
        double             anOEF, anOEL;
        TopAbs_Orientation anOEOri = OE.Orientation();
        OE.Orientation(TopAbs_FORWARD);
        occ::handle<Geom_Curve> anOEC = BRep_Tool::Curve(OE, anOEF, anOEL);
        BRep_Builder            aBB;
        gp_Pnt                  aP1 = anOEC->Value(aF);
        gp_Pnt                  aP2 = anOEC->Value(aL);
        TopoDS_Vertex           anOEV1, anOEV2;
        double                  aTol = std::max(BRep_Tool::Tolerance(V1), BRep_Tool::Tolerance(V2));
        aBB.MakeVertex(anOEV1, aP1, aTol);
        anOEV1.Orientation(TopAbs_FORWARD);
        aBB.MakeVertex(anOEV2, aP2, aTol);
        anOEV2.Orientation(TopAbs_REVERSED);
        aBB.Add(OE, anOEV1);
        aBB.Add(OE, anOEV2);
        aBB.Range(OE, aF, aL);
        OE.Orientation(anOEOri);
        TopExp::Vertices(OE, V4, V3);
      }
      if (!aC.IsNull() && (!aC->IsClosed() && !aC->IsPeriodic()))
      {
        gp_Pnt aPntF  = BRep_Tool::Pnt(V1);
        gp_Pnt aPntL  = BRep_Tool::Pnt(V2);
        double aDistE = aPntF.SquareDistance(aPntL);
        if (aDistE < Precision::SquareConfusion())
        {
          // Bad case: non closed, but vertexes mapped to same 3d point.
          continue;
        }

        double anEdgeTol = BRep_Tool::Tolerance(anEdge);
        if (aDistE < anEdgeTol)
        {
          // Potential problems not detected via checkshape.
          gp_Pnt aPntOF = BRep_Tool::Pnt(V4);
          gp_Pnt aPntOL = BRep_Tool::Pnt(V3);
          if (aPntOF.SquareDistance(aPntOL) > gp::Resolution())
          {
            // To avoid computation of complex analytical continuation of Sin / ArcSin.
            double aSinValue = std::min(2 * anEdgeTol / aPntOF.Distance(aPntOL), 1.0);
            double aMaxAngle = std::min(std::abs(std::asin(aSinValue)), M_PI_4); // Maximal angle.
            double aCurrentAngle = gp_Vec(aPntF, aPntL).Angle(gp_Vec(aPntOF, aPntOL));
            if (aC->IsKind(STANDARD_TYPE(Geom_Line)) && std::abs(aCurrentAngle) > aMaxAngle)
            {
              // anEdge not collinear to offset edge.
              isBuildFromScratch = true;
              myIsPerformSewing  = true;
              continue;
            }
          }
        }
      }

      bool ToReverse = false;
      if (!V1.IsSame(PrevVertex))
      {
        TopoDS_Vertex aVtx = V1;
        V1                 = V2;
        V2                 = aVtx;
        aVtx               = V3;
        V3                 = V4;
        V4                 = aVtx;
        ToReverse          = true;
      }

      OE.Orientation(TopAbs::Reverse(anEdge.Orientation()));
      TopoDS_Edge E3, E4;
      bool        ArcOnV2 = ((myJoin == GeomAbs_Arc) && (myInitOffsetEdge.HasImage(V2)));
      if (FirstStep || isBuildFromScratch)
      {
        E4 = BRepLib_MakeEdge(V1, V4);
        if (FirstStep)
        {
          StartEdge = E4;
        }
      }
      else
      {
        E4 = PrevEdge;
      }
      if (V2.IsSame(StartVertex) && !ArcOnV2)
      {
        E3 = StartEdge;
      }
      else
      {
        E3 = BRepLib_MakeEdge(V2, V3);
      }
      E4.Reverse();

      if (isBuildFromScratch)
      {
        E3.Reverse();
        E4.Reverse();
      }

      TopoDS_Shape       localAnEdge = anEdge.Oriented(TopAbs_FORWARD);
      const TopoDS_Edge& anEdgeFWD   = TopoDS::Edge(localAnEdge);
      double             ParV1       = BRep_Tool::Parameter(V1, anEdgeFWD);
      double             ParV2       = BRep_Tool::Parameter(V2, anEdgeFWD);
      BRep_Builder       BB;
      TopoDS_Wire        theWire;
      BB.MakeWire(theWire);
      if (ToReverse)
      {
        BB.Add(theWire, anEdge.Reversed());
        BB.Add(theWire, E3.Reversed());
        BB.Add(theWire, OE.Reversed());
        BB.Add(theWire, E4.Reversed());
      }
      else
      {
        BB.Add(theWire, anEdge);
        BB.Add(theWire, E3);
        BB.Add(theWire, OE);
        BB.Add(theWire, E4);
      }

      BRepLib::BuildCurves3d(theWire, myTol);
      theWire.Closed(true);
      TopoDS_Face               NewFace;
      occ::handle<Geom_Surface> theSurf;
      BRepAdaptor_Curve         BAcurve(anEdge);
      BRepAdaptor_Curve         BAcurveOE(OE);
      double                    fpar      = BAcurve.FirstParameter();
      double                    lpar      = BAcurve.LastParameter();
      gp_Pnt                    PonE      = BAcurve.Value(fpar);
      gp_Pnt                    PonOE     = BAcurveOE.Value(fpar);
      gp_Dir                    OffsetDir = gce_MakeDir(PonE, PonOE);
      occ::handle<Geom2d_Line>  EdgeLine2d, OELine2d, aLine2d, aLine2d2;
      bool                      IsPlanar = false;
      if (BAcurve.GetType() == GeomAbs_Circle && BAcurveOE.GetType() == GeomAbs_Circle)
      {
        gp_Circ aCirc   = BAcurve.Circle();
        gp_Circ aCircOE = BAcurveOE.Circle();
        gp_Lin  anAxisLine(aCirc.Axis());
        gp_Dir  CircAxisDir = aCirc.Axis().Direction();
        if (aCirc.Axis().IsParallel(aCircOE.Axis(), Precision::Confusion())
            && anAxisLine.Contains(aCircOE.Location(), Precision::Confusion()))
        { // cylinder, plane or cone
          if (std::abs(aCirc.Radius() - aCircOE.Radius()) <= Precision::Confusion())
          { // case of cylinder
            theSurf = GC_MakeCylindricalSurface(aCirc).Value();
          }
          else if (aCirc.Location().Distance(aCircOE.Location()) <= Precision::Confusion())
          { // case of plane
            IsPlanar = true;
            //
            gp_Pnt PonEL = BAcurve.Value(lpar);
            if (PonEL.Distance(PonE) <= Precision::PConfusion())
            {
              bool                    bIsHole;
              TopoDS_Edge             aE1, aE2;
              TopoDS_Wire             aW1, aW2;
              occ::handle<Geom_Plane> aPL;
              IntTools_FClass2d       aClsf;
              //
              if (aCirc.Radius() > aCircOE.Radius())
              {
                aE1 = anEdge;
                aE2 = OE;
              }
              else
              {
                aE1 = OE;
                aE2 = anEdge;
              }
              //
              BB.MakeWire(aW1);
              BB.Add(aW1, aE1);
              BB.MakeWire(aW2);
              BB.Add(aW2, aE2);
              //
              aPL = new Geom_Plane(aCirc.Location(), CircAxisDir);
              for (int i = 0; i < 2; ++i)
              {
                TopoDS_Wire& aW = (i == 0) ? aW1 : aW2;
                TopoDS_Edge& aE = (i == 0) ? aE1 : aE2;
                //
                TopoDS_Face aFace;
                BB.MakeFace(aFace, aPL, Precision::Confusion());
                BB.Add(aFace, aW);
                aClsf.Init(aFace, Precision::Confusion());
                bIsHole = aClsf.IsHole();
                if ((bIsHole && !i) || (!bIsHole && i))
                {
                  aW.Nullify();
                  BB.MakeWire(aW);
                  BB.Add(aW, aE.Reversed());
                }
              }
              //
              BB.MakeFace(NewFace, aPL, Precision::Confusion());
              BB.Add(NewFace, aW1);
              BB.Add(NewFace, aW2);
            }
          }
          else // case of cone
          {
            gp_Cone theCone =
              gce_MakeCone(aCirc.Location(), aCircOE.Location(), aCirc.Radius(), aCircOE.Radius());
            gp_Ax3 theAx3(aCirc.Position());
            if (CircAxisDir * theCone.Axis().Direction() < 0.)
            {
              theAx3.ZReverse();
              CircAxisDir.Reverse();
            }
            theCone.SetPosition(theAx3);
            theSurf = new Geom_ConicalSurface(theCone);
          }
          if (!IsPlanar)
          {
            TopLoc_Location Loc;
            EdgeLine2d = new Geom2d_Line(gp_Pnt2d(0., 0.), gp_Dir2d(gp_Dir2d::D::X));
            BB.UpdateEdge(anEdge, EdgeLine2d, theSurf, Loc, Precision::Confusion());
            double Coeff = (OffsetDir * CircAxisDir > 0.) ? 1. : -1.;
            OELine2d = new Geom2d_Line(gp_Pnt2d(0., OffsetVal * Coeff), gp_Dir2d(gp_Dir2d::D::X));
            BB.UpdateEdge(OE, OELine2d, theSurf, Loc, Precision::Confusion());
            aLine2d  = new Geom2d_Line(gp_Pnt2d(ParV2, 0.), gp_Dir2d(0., Coeff));
            aLine2d2 = new Geom2d_Line(gp_Pnt2d(ParV1, 0.), gp_Dir2d(0., Coeff));
            if (E3.IsSame(E4))
            {
              if (Coeff > 0.)
              {
                BB.UpdateEdge(E3, aLine2d, aLine2d2, theSurf, Loc, Precision::Confusion());
              }
              else
              {
                BB.UpdateEdge(E3, aLine2d2, aLine2d, theSurf, Loc, Precision::Confusion());
                theWire.Nullify();
                BB.MakeWire(theWire);
                BB.Add(theWire, anEdge.Oriented(TopAbs_REVERSED));
                BB.Add(theWire, E4);
                BB.Add(theWire, OE.Oriented(TopAbs_FORWARD));
                BB.Add(theWire, E3);
                theWire.Closed(true);
              }
            }
            else
            {
              BB.SameParameter(E3, false);
              BB.SameRange(E3, false);
              BB.SameParameter(E4, false);
              BB.SameRange(E4, false);
              BB.UpdateEdge(E3, aLine2d, theSurf, Loc, Precision::Confusion());
              BB.Range(E3, theSurf, Loc, 0., OffsetVal);
              BB.UpdateEdge(E4, aLine2d2, theSurf, Loc, Precision::Confusion());
              BB.Range(E4, theSurf, Loc, 0., OffsetVal);
            }
            NewFace = BRepLib_MakeFace(theSurf, theWire);
          }
        } // cylinder or cone
      } // if both edges are arcs of circles
      if (NewFace.IsNull())
      {
        double anEdgeTol = BRep_Tool::Tolerance(anEdge);
        // Tolerances of input shape should not be increased by BRepLib_MakeFace
        BRepLib_FindSurface aFindPlane(theWire, anEdgeTol, true); // only plane
        IsPlanar = false;
        if (aFindPlane.Found() && aFindPlane.ToleranceReached() <= anEdgeTol)
        {
          double                  f, l;
          occ::handle<Geom_Curve> aGC      = BRep_Tool::Curve(anEdge, f, l);
          occ::handle<Geom_Plane> aPln     = occ::down_cast<Geom_Plane>(aFindPlane.Surface());
          double                  aMaxDist = ComputeMaxDist(aPln->Pln(), aGC, f, l);
          if (aMaxDist <= anEdgeTol)
          {
            BRepLib_MakeFace MF(aPln->Pln(), theWire);
            if (MF.IsDone())
            {
              NewFace = MF.Face();
              TopoDS_Iterator anItE(theWire);
              for (; anItE.More(); anItE.Next())
              {
                const TopoDS_Edge& anE = TopoDS::Edge(anItE.Value());
                if (anE.IsSame(anEdge))
                {
                  continue;
                }
                aGC      = BRep_Tool::Curve(anE, f, l);
                aMaxDist = ComputeMaxDist(aPln->Pln(), aGC, f, l);
                BB.UpdateEdge(anE, aMaxDist);
              }
              IsPlanar = true;
            }
          }
        }
        //
        if (!IsPlanar) // Extrusion (by thrusections)
        {
          occ::handle<Geom_Curve>        EdgeCurve   = BRep_Tool::Curve(anEdge, fpar, lpar);
          occ::handle<Geom_TrimmedCurve> TrEdgeCurve = new Geom_TrimmedCurve(EdgeCurve, fpar, lpar);
          double                         fparOE, lparOE;
          occ::handle<Geom_Curve>        OffsetCurve = BRep_Tool::Curve(OE, fparOE, lparOE);
          occ::handle<Geom_TrimmedCurve> TrOffsetCurve =
            new Geom_TrimmedCurve(OffsetCurve, fparOE, lparOE);
          GeomFill_Generator ThrusecGenerator;
          ThrusecGenerator.AddCurve(TrEdgeCurve);
          ThrusecGenerator.AddCurve(TrOffsetCurve);
          ThrusecGenerator.Perform(Precision::PConfusion());
          theSurf = ThrusecGenerator.Surface();
          double Uf, Ul, Vf, Vl;
          theSurf->Bounds(Uf, Ul, Vf, Vl);
          TopLoc_Location Loc;
          EdgeLine2d = new Geom2d_Line(gp_Pnt2d(0., Vf), gp_Dir2d(gp_Dir2d::D::X));
          BB.UpdateEdge(anEdge, EdgeLine2d, theSurf, Loc, Precision::Confusion());
          OELine2d = new Geom2d_Line(gp_Pnt2d(0., Vl), gp_Dir2d(gp_Dir2d::D::X));
          BB.UpdateEdge(OE, OELine2d, theSurf, Loc, Precision::Confusion());
          double UonV1 = (ToReverse) ? Ul : Uf;
          double UonV2 = (ToReverse) ? Uf : Ul;
          aLine2d      = new Geom2d_Line(gp_Pnt2d(UonV2, 0.), gp_Dir2d(gp_Dir2d::D::Y));
          aLine2d2     = new Geom2d_Line(gp_Pnt2d(UonV1, 0.), gp_Dir2d(gp_Dir2d::D::Y));
          if (E3.IsSame(E4))
          {
            BB.UpdateEdge(E3, aLine2d, aLine2d2, theSurf, Loc, Precision::Confusion());
            occ::handle<Geom_Curve> BSplC34 = theSurf->UIso(Uf);
            BB.UpdateEdge(E3, BSplC34, Precision::Confusion());
            BB.Range(E3, Vf, Vl);
          }
          else
          {
            BB.SameParameter(E3, false);
            BB.SameRange(E3, false);
            BB.SameParameter(E4, false);
            BB.SameRange(E4, false);
            BB.UpdateEdge(E3, aLine2d, theSurf, Loc, Precision::Confusion());
            BB.Range(E3, theSurf, Loc, Vf, Vl);
            BB.UpdateEdge(E4, aLine2d2, theSurf, Loc, Precision::Confusion());
            BB.Range(E4, theSurf, Loc, Vf, Vl);
            occ::handle<Geom_Curve> BSplC3 = theSurf->UIso(UonV2);
            BB.UpdateEdge(E3, BSplC3, Precision::Confusion());
            BB.Range(E3, Vf, Vl, true); // only for 3d curve
            occ::handle<Geom_Curve> BSplC4 = theSurf->UIso(UonV1);
            BB.UpdateEdge(E4, BSplC4, Precision::Confusion());
            BB.Range(E4, Vf, Vl, true); // only for 3d curve
          }
          NewFace = BRepLib_MakeFace(theSurf, theWire);
        }
      }
      if (!IsPlanar)
      {
        double          fparOE = BAcurveOE.FirstParameter();
        double          lparOE = BAcurveOE.LastParameter();
        TopLoc_Location Loc;
        if (std::abs(fpar - fparOE) > Precision::Confusion())
        {
          const TopoDS_Edge& anE4   = (ToReverse) ? E3 : E4;
          gp_Pnt2d           fp2d   = EdgeLine2d->Value(fpar);
          gp_Pnt2d           fp2dOE = OELine2d->Value(fparOE);
          aLine2d2                  = GC_MakeLine2d(fp2d, fp2dOE).Value();
          occ::handle<Geom_Curve>          aCurve;
          double                           FirstPar = 0., LastPar = fp2d.Distance(fp2dOE);
          Geom2dAdaptor_Curve              AC2d(aLine2d2, FirstPar, LastPar);
          GeomAdaptor_Surface              GAsurf(theSurf);
          occ::handle<Geom2dAdaptor_Curve> HC2d  = new Geom2dAdaptor_Curve(AC2d);
          occ::handle<GeomAdaptor_Surface> HSurf = new GeomAdaptor_Surface(GAsurf);
          Adaptor3d_CurveOnSurface         ConS(HC2d, HSurf);
          double                           max_deviation = 0., average_deviation;
          GeomLib::BuildCurve3d(Precision::Confusion(),
                                ConS,
                                FirstPar,
                                LastPar,
                                aCurve,
                                max_deviation,
                                average_deviation);
          BB.UpdateEdge(anE4, aCurve, max_deviation);
          BB.UpdateEdge(anE4, aLine2d2, theSurf, Loc, max_deviation);
          BB.Range(anE4, FirstPar, LastPar);
        }
        if (std::abs(lpar - lparOE) > Precision::Confusion())
        {
          const TopoDS_Edge& anE3   = (ToReverse) ? E4 : E3;
          gp_Pnt2d           lp2d   = EdgeLine2d->Value(lpar);
          gp_Pnt2d           lp2dOE = OELine2d->Value(lparOE);
          aLine2d                   = GC_MakeLine2d(lp2d, lp2dOE).Value();
          occ::handle<Geom_Curve>          aCurve;
          double                           FirstPar = 0., LastPar = lp2d.Distance(lp2dOE);
          Geom2dAdaptor_Curve              AC2d(aLine2d, FirstPar, LastPar);
          GeomAdaptor_Surface              GAsurf(theSurf);
          occ::handle<Geom2dAdaptor_Curve> HC2d  = new Geom2dAdaptor_Curve(AC2d);
          occ::handle<GeomAdaptor_Surface> HSurf = new GeomAdaptor_Surface(GAsurf);
          Adaptor3d_CurveOnSurface         ConS(HC2d, HSurf);
          double                           max_deviation = 0., average_deviation;
          GeomLib::BuildCurve3d(Precision::Confusion(),
                                ConS,
                                FirstPar,
                                LastPar,
                                aCurve,
                                max_deviation,
                                average_deviation);
          BB.UpdateEdge(anE3, aCurve, max_deviation);
          BB.UpdateEdge(anE3, aLine2d, theSurf, Loc, max_deviation);
          BB.Range(anE3, FirstPar, LastPar);
        }
      }

      if (!IsPlanar)
      {
        // For planar faces these operations are useless,
        // because there are no curves on surface
        BRepLib::SameParameter(NewFace);
        BRepTools::Update(NewFace);
      }
      // Check orientation
      TopAbs_Orientation anOr        = OrientationOfEdgeInFace(anEdge, aFaceOfEdge);
      TopAbs_Orientation OrInNewFace = OrientationOfEdgeInFace(anEdge, NewFace);
      if (OrInNewFace != TopAbs::Reverse(anOr))
      {
        NewFace.Reverse();
      }
      ///////////////////
      myWalls.Append(NewFace);
      if (ArcOnV2)
      {
        TopoDS_Edge   anArc = TopoDS::Edge(myInitOffsetEdge.Image(V2).First());
        TopoDS_Vertex arcV1, arcV2;
        TopExp::Vertices(anArc, arcV1, arcV2);
        bool ArcReverse = false;
        if (!arcV1.IsSame(V3))
        {
          TopoDS_Vertex aVtx = arcV1;
          arcV1              = arcV2;
          arcV2              = aVtx;
          ArcReverse         = true;
        }
        TopoDS_Edge EA1, EA2;
        // EA1 = (ToReverse)? E3 : TopoDS::Edge(E3.Reversed());
        EA1 = E3;
        EA1.Reverse();
        if (ToReverse)
        {
          EA1.Reverse();
        }
        //////////////////////////////////////////////////////
        if (V2.IsSame(StartVertex))
        {
          EA2 = StartEdge;
        }
        else
        {
          EA2 = BRepLib_MakeEdge(V2, arcV2);
        }
        anArc.Orientation(((ArcReverse) ? TopAbs_REVERSED : TopAbs_FORWARD));
        if (EA1.Orientation() == TopAbs_REVERSED)
        {
          anArc.Reverse();
        }
        EA2.Orientation(TopAbs::Reverse(EA1.Orientation()));
        TopoDS_Wire arcWire;
        BB.MakeWire(arcWire);
        BB.Add(arcWire, EA1);
        BB.Add(arcWire, anArc);
        BB.Add(arcWire, EA2);
        BRepLib::BuildCurves3d(arcWire, myTol);
        arcWire.Closed(true);
        TopoDS_Face arcFace = BRepLib_MakeFace(arcWire, true);
        BRepTools::Update(arcFace);
        myWalls.Append(arcFace);
        TopoDS_Shape       localEA2 = EA2.Oriented(TopAbs_FORWARD);
        const TopoDS_Edge& CEA2     = TopoDS::Edge(localEA2);
        PrevEdge                    = CEA2;
        PrevVertex                  = V2;
      }
      else
      {
        if (isBuildFromScratch)
        {
          PrevEdge           = TopoDS::Edge(E4);
          PrevVertex         = V1;
          isBuildFromScratch = false;
        }
        else
        {
          PrevEdge   = E3;
          PrevVertex = V2;
        }
      }
      FirstStep = false;
    }
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::MakeShells(const Message_ProgressRange& theRange)
{
#ifdef OCCT_DEBUG
  if (ChronBuild)
  {
    std::cout << " RECONSTRUCTION OF SHELLS:" << std::endl;
    Clock.Reset();
    Clock.Start();
  }
#endif
  //
  Message_ProgressScope aPS(theRange, "Making shells", 1);
  // Prepare list of splits of the offset faces to make the shells
  NCollection_List<TopoDS_Shape>           aLSF;
  const NCollection_List<TopoDS_Shape>&    R = myImageOffset.Roots();
  NCollection_List<TopoDS_Shape>::Iterator it(R);
  //
  for (; it.More(); it.Next())
  {
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    TopoDS_Shape aF = it.Value();
    if (myThickening)
    { // offsetted faces must change their orientations
      aF.Reverse();
    }
    //
    NCollection_List<TopoDS_Shape> Image;
    myImageOffset.LastImage(aF, Image);
    SHOW_TOPO_SHAPE(aF, "aFIm", Image);
    NCollection_List<TopoDS_Shape>::Iterator it2(Image);
    for (; it2.More(); it2.Next())
    {
      const TopoDS_Shape& aFIm = it2.Value();
      aLSF.Append(aFIm);
    }
  }
  //
  if (myThickening)
  {
    TopExp_Explorer Explo(myShape, TopAbs_FACE);
    for (; Explo.More(); Explo.Next())
    {
      const TopoDS_Shape& aF = Explo.Current();
      aLSF.Append(aF);
      SHOW_TOPO_SHAPE(aF, "aF");
    }
    //
    it.Initialize(myWalls);
    for (; it.More(); it.Next())
    {
      const TopoDS_Shape& aF = it.Value();
      aLSF.Append(aF);
      SHOW_TOPO_SHAPE(aF, "aF1_");
    }
  }
  //
  if (aLSF.IsEmpty())
  {
    return;
  }
  //
  bool bDone = false;
  if ((myJoin == GeomAbs_Intersection) && myInter && !myThickening && myFaces.IsEmpty()
      && IsSolid(myShape) && myIsPlanar)
  {
    //
    TopoDS_Shape aShells;
    bDone = BuildShellsCompleteInter(aLSF, myImageOffset, aShells, aPS.Next());
    if (bDone)
    {
      myOffsetShape = aShells;
    }
  }
  //
  if (!bDone && BRepOffset_FixLevel() >= 5 && myJoin == GeomAbs_Arc)
  {
    sewAlongShrunkRounds(this, myInitialShape, aLSF, myImageOffset);
  }
  if (!bDone)
  {
    BRepTools_Quilt                          Glue;
    NCollection_List<TopoDS_Shape>::Iterator aItLS(aLSF);
    for (; aItLS.More(); aItLS.Next())
    {
      Glue.Add(aItLS.Value());
    }
    myOffsetShape = Glue.Shells();
  }
  //
  // Set correct value for closed flag
  TopExp_Explorer Explo(myOffsetShape, TopAbs_SHELL);
  for (; Explo.More(); Explo.Next())
  {
    TopoDS_Shape aS = Explo.Current();
    if (!aS.Closed())
    {
      if (BRep_Tool::IsClosed(aS))
      {
        aS.Closed(true);
      }
    }
  }
  SHOW_TOPO_SHAPE(myOffsetShape, "OffsetShape");
  if (theIsKeepingHollow)
  {
    theGluedOffsetShells = myOffsetShape;
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::MakeSolid(const Message_ProgressRange& theRange)
{
  if (myOffsetShape.IsNull())
  {
    return;
  }

  //  Modified by skv - Mon Apr  4 18:17:27 2005 Begin
  //  Supporting history.
  UpdateInitOffset(myInitOffsetFace, myImageOffset, myOffsetShape, TopAbs_FACE);
  UpdateInitOffset(myInitOffsetEdge, myImageOffset, myOffsetShape, TopAbs_EDGE);
  //  Modified by skv - Mon Apr  4 18:17:27 2005 End
  TopExp_Explorer exp;
  BRep_Builder    B;
  int             NbShell = 0;
  TopoDS_Compound NC;
  TopoDS_Shape    S1;
  B.MakeCompound(NC);

  Message_ProgressScope aPS(theRange, "Making solid", 1);

  TopoDS_Solid Sol;
  B.MakeSolid(Sol);
  Sol.Closed(true);
  bool aMakeSolid = (myShape.ShapeType() == TopAbs_SOLID) || myThickening;
  // A closed shell smaller than a thousandth of the thickness bounds
  // nothing to speak of: where two fillets that mitre at a corner are offset
  // inward by a hair less than their radius, their offsets are tubes of that
  // hair, and at the corner they close a pair of faces of 2e-8 round one
  // edge of 0.0003 -- a shell of no volume, as many as the corners, which
  // made the solid invalid (the hexagon with its top edges filleted 1.5, a
  // side removed 1.4998 inward: six such shells beside the right one, 0.0004
  // across). Nor one within the tolerance of its own vertices. From fix
  // level 5 such a shell is dropped where another stays.
  const double aSliverSize = 1.e-3 * std::abs(myOffset);
  auto isSliver = [aSliverSize](const TopoDS_Shape& theShell) {
    Bnd_Box aBox;
    BRepBndLib::Add(theShell, aBox);
    if (aBox.IsVoid())
    {
      return true;
    }
    double aTol = Precision::Confusion();
    for (TopExp_Explorer anExpV(theShell, TopAbs_VERTEX); anExpV.More(); anExpV.Next())
    {
      aTol = std::max(aTol, BRep_Tool::Tolerance(TopoDS::Vertex(anExpV.Current())));
    }
    return std::sqrt(aBox.SquareExtent()) < std::max(2. * aTol, aSliverSize);
  };
  int aNbKept = 0;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSlivers;
  if (BRepOffset_FixLevel() >= 5)
  {
    for (exp.Init(myOffsetShape, TopAbs_SHELL); exp.More(); exp.Next())
    {
      if (BRep_Tool::IsClosed(exp.Current()) && isSliver(exp.Current()))
      {
        aSlivers.Add(exp.Current());
      }
      else
      {
        ++aNbKept;
      }
    }
    if (aNbKept == 0)
    {
      aSlivers.Clear();
    }
  }
  for (exp.Init(myOffsetShape, TopAbs_SHELL); exp.More(); exp.Next())
  {
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
    if (aSlivers.Contains(exp.Current()))
    {
      SHOW_TOPO_SHAPE(exp.Current(), "SliverShellDropped");
      continue;
    }
    TopoDS_Shell Sh = TopoDS::Shell(exp.Current());
    if (myThickening && myOffset > 0.)
    {
      Sh.Reverse();
    }
    NbShell++;
    if (Sh.Closed() && aMakeSolid)
    {
      B.Add(Sol, Sh);
    }
    else
    {
      B.Add(NC, Sh);
      if (NbShell == 1)
      {
        S1 = Sh;
      }
    }
  }
  int  nbs       = Sol.NbChildren();
  bool SolIsNull = (nbs == 0);
  // Checking solid
  if (nbs > 1)
  {
    BRepCheck_Analyzer aCheck(Sol, false);
    if (!aCheck.IsValid())
    {
      NCollection_List<TopoDS_Shape> aSolList;
      CorrectSolid(Sol, aSolList);
      if (!aSolList.IsEmpty())
      {
        B.Add(NC, Sol);
        NCollection_List<TopoDS_Shape>::Iterator aSLIt(aSolList);
        for (; aSLIt.More(); aSLIt.Next())
        {
          B.Add(NC, aSLIt.Value());
        }
        SolIsNull = true;
      }
    }
  }
  bool NCIsNull = (NC.NbChildren() == 0);
  if ((!SolIsNull) && (!NCIsNull))
  {
    B.Add(NC, Sol);
    myOffsetShape = NC;
  }
  else if (SolIsNull && (!NCIsNull))
  {
    if (NbShell == 1)
    {
      myOffsetShape = S1;
    }
    else
    {
      myOffsetShape = NC;
    }
  }
  else if ((!SolIsNull) && NCIsNull)
  {
    myOffsetShape = Sol;
  }
  else
  {
    myOffsetShape = NC;
  }
}

//=================================================================================================

// A face of a thick solid's shell with an edge no other face of the shell
// has -- and not one the shell may leave free -- hangs on it: a piece of an
// offset face cut off beyond the rest, where the section of a curved removed
// face runs round past the walls beside it (a fillet removed, inward: the
// circle its surface cuts in the floor's offset crosses the walls' offsets
// before it reaches the tubes). It hangs by the edges it shares with the faces
// it lies between. Such faces are dropped, then any this leaves hanging, as
// long as the shell keeps a piece of a removed face -- the rim that closes
// the opening; what is left is kept if nothing hangs any more. Otherwise the
// shell is left as it came, for Deboucle3D to judge.
// From fix level 5 a shell that had no piece of a removed face to begin with
// loses its hanging faces too, as long as any face is left: the walls closed
// over the whole of the removed face, and what hangs is a scrap of a tube
// round an edge of that face (the stadium with its top edge filleted 1.5, a
// straight fillet removed 1.148 to 1.155 inward: the tubes round the fillet's
// two long edges cover it by less than 0.02, the lines they cut in it reach
// the tube round its end, and the three scraps of that tube stayed on the
// closed shell of the hollow -- refused, where from 1.1555 the scraps were
// apart from the shell and it was made).
static TopoDS_Shape DropHangingFaces(
  const TopoDS_Shape&                                           theShape,
  const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theFree,
  const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theRim)
{
  BRep_Builder aBB;
  if (theShape.ShapeType() == TopAbs_COMPOUND)
  {
    TopoDS_Compound aC;
    aBB.MakeCompound(aC);
    for (TopoDS_Iterator aIt(theShape); aIt.More(); aIt.Next())
    {
      aBB.Add(aC, DropHangingFaces(aIt.Value(), theFree, theRim));
    }
    return aC;
  }
  if (theShape.ShapeType() != TopAbs_SHELL)
  {
    return theShape;
  }
  TopoDS_Shape aShell = theShape;
  bool         hadRim = false;
  for (TopoDS_Iterator aIt(theShape); aIt.More() && !hadRim; aIt.Next())
  {
    hadRim = theRim.Contains(aIt.Value());
  }
  for (;;)
  {
    NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
      aMEF;
    TopExp::MapShapesAndAncestors(aShell, TopAbs_EDGE, TopAbs_FACE, aMEF);
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aHanging;
    for (int i = 1; i <= aMEF.Extent(); ++i)
    {
      const NCollection_List<TopoDS_Shape>& aLF = aMEF(i);
      const TopoDS_Edge&                    anE = TopoDS::Edge(aMEF.FindKey(i));
      if (aLF.Extent() != 1 || theFree.Contains(anE) || BRep_Tool::Degenerated(anE)
          || (anE.Orientation() == TopAbs_INTERNAL
              && aLF.First().Orientation() != TopAbs_INTERNAL))
      {
        continue;
      }
      aHanging.Add(aLF.First());
    }
    if (aHanging.IsEmpty())
    {
      if (aShell.IsSame(theShape))
      {
        return theShape;
      }
      aShell.Closed(BRep_Tool::IsClosed(aShell));
      SHOW_TOPO_SHAPE(aShell, "HangingFacesDropped");
      return aShell;
    }
    TopoDS_Shell aRest;
    aBB.MakeShell(aRest);
    bool hasRim = false;
    for (TopoDS_Iterator aIt(aShell); aIt.More(); aIt.Next())
    {
      if (aHanging.Contains(aIt.Value()))
      {
        SHOW_TOPO_SHAPE(aIt.Value(), "HangingFace");
        continue;
      }
      aBB.Add(aRest, aIt.Value());
      hasRim = hasRim || theRim.Contains(aIt.Value());
    }
    if (!hasRim && (hadRim || BRepOffset_FixLevel() < 5 || !TopoDS_Iterator(aRest).More()))
    {
      return theShape;
    }
    aRest.Orientation(aShell.Orientation());
    aShell = aRest;
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::SelectShells()
{
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> FreeEdges;
  TopExp_Explorer                                        exp(myFaceComp, TopAbs_EDGE);
  //-------------------------------------------------------------
  // FreeEdges all edges that can have free border in the
  // parallel shell
  // 1 - free borders of myShape .
  //-------------------------------------------------------------
  for (; exp.More(); exp.Next())
  {
    const TopoDS_Edge&                    E  = TopoDS::Edge(exp.Current());
    const NCollection_List<TopoDS_Shape>& LA = myAnalyse.Ancestors(E);
    SHOW_TOPO_SHAPE(E, "CheckFree", LA);
    if (LA.Extent() < 2)
    {
      if (myAnalyse.Type(E).First().Type() == ChFiDS_FreeBound)
      {
        FreeEdges.Add(E);
        SHOW_TOPO_SHAPE(E, "AddFree");
      }
    }
  }
  // A removed face's tangent edge closed by a wall (BRepOffset_Analyse::
  // TreatTangentCaps) may have a strip for a second ancestor, but it is a
  // free border all the same.
  for (int i = 1; i <= myFaces.Extent(); ++i)
  {
    const TopoDS_Face& aCF = TopoDS::Face(myFaces(i));
    for (TopExp_Explorer anExpE(aCF, TopAbs_EDGE); anExpE.More(); anExpE.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(anExpE.Current());
      if (!myAnalyse.EdgeReplacement(aCF, aE).IsSame(aE))
      {
        FreeEdges.Add(aE);
      }
    }
  }
  // myShape has free borders and there are no caps
  // no unwinding 3d.
  if (!FreeEdges.IsEmpty() && myFaces.IsEmpty())
  {
    return;
  }

#if 1
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>::
    Iterator itM(BRepAlgo_LoopIntersectingEdgeMap::EdgeMap());
  for (; itM.More(); itM.Next())
  {
    if (!FreeEdges.Contains(itM.Key()))
    {
      TopoDS_Shape                   S     = itM.Key();
      bool                           Found = false;
      NCollection_List<TopoDS_Shape> LE;
      while (myImageOffset.IsImage(S))
      {
        const TopoDS_Shape& NS = myImageOffset.ImageFrom(S);
        if (S.IsSame(NS))
        {
          break;
        }
        LE.Append(NS);
        if (FreeEdges.Contains(NS))
        {
          Found = true;
        }
        S = NS;
      }
      if (Found)
      {
        SHOW_TOPO_SHAPE(itM.Key(), "AddFreeSkip", LE);
      }
      else
      {
        continue;
      }
    }
    NCollection_List<TopoDS_Shape>::Iterator itL(itM.Value());
    for (; itL.More(); itL.Next())
    {
      SHOW_TOPO_SHAPE(itL.Value(), "AddFree1");
      FreeEdges.Add(itL.Value());
    }
  }
#endif

  if (!myFaces.IsEmpty())
  {
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aRim;
    for (int i = 1; i <= myFaces.Extent(); ++i)
    {
      if (myImageOffset.HasImage(myFaces(i)))
      {
        NCollection_List<TopoDS_Shape> aLI;
        myImageOffset.LastImage(myFaces(i), aLI);
        for (NCollection_List<TopoDS_Shape>::Iterator itI(aLI); itI.More(); itI.Next())
        {
          aRim.Add(itI.Value());
        }
      }
    }
    if (!aRim.IsEmpty())
    {
      SHOW_TOPO_SHAPE(myOffsetShape, "BeforeDrop");
      myOffsetShape = DropHangingFaces(myOffsetShape, FreeEdges, aRim);
    }
  }

  myOffsetShape = BRepOffset_Tool::Deboucle3D(myOffsetShape, FreeEdges);
  SHOW_TOPO_SHAPE(myOffsetShape, "AfterDeboucle");
}

//=================================================================================================

const BRepAlgo_Image& BRepOffset_MakeOffset::OffsetFacesFromShapes() const
{
  return myInitOffsetFace;
}

//  Modified by skv - Tue Mar 15 16:20:43 2005 Begin

//=================================================================================================

GeomAbs_JoinType BRepOffset_MakeOffset::GetJoinType() const
{
  return myJoin;
}

//=================================================================================================

const BRepAlgo_Image& BRepOffset_MakeOffset::OffsetEdgesFromShapes() const
{
  return myInitOffsetEdge;
}

//  Modified by skv - Tue Mar 15 16:20:43 2005 End

//=================================================================================================

const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& BRepOffset_MakeOffset::
  ClosingFaces() const
{
  return myOriginalFaces;
}

//=================================================================================================

void BRepOffset_MakeOffset::EncodeRegularity()
{
#ifdef OCCT_DEBUG
  if (ChronBuild)
  {
    std::cout << " CODING OF REGULARITIES:" << std::endl;
    Clock.Reset();
    Clock.Start();
  }
#endif

  if (myOffsetShape.IsNull())
  {
    return;
  }
  // find edges G1 in the result
  TopExp_Explorer exp(myOffsetShape, TopAbs_EDGE);

  BRep_Builder                                           B;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> MS;

  for (; exp.More(); exp.Next())
  {
    TopoDS_Edge OE = TopoDS::Edge(exp.Current());
    BRepLib::BuildCurve3d(OE, myTol);
    TopoDS_Edge ROE = OE;

    if (!MS.Add(OE))
    {
      continue;
    }

    if (myImageOffset.IsImage(OE))
    {
      ROE = TopoDS::Edge(myImageOffset.Root(OE));
    }

    const NCollection_List<TopoDS_Shape>& LofOF = myAsDes->Ascendant(ROE);

    if (LofOF.Extent() != 2)
    {
#ifdef OCCT_DEBUG_VERB
      std::cout << " Edge shared by " << LofOF.Extent() << " Faces" << std::endl;
#endif
      continue;
    }

    const TopoDS_Face& F1 = TopoDS::Face(LofOF.First());
    const TopoDS_Face& F2 = TopoDS::Face(LofOF.Last());

    if (F1.IsNull() || F2.IsNull())
    {
      continue;
    }

    const TopoDS_Shape& Root1 = myInitOffsetFace.Root(F1);
    const TopoDS_Shape& Root2 = myInitOffsetFace.Root(F2);

    TopAbs_ShapeEnum Type1 = Root1.ShapeType();
    TopAbs_ShapeEnum Type2 = Root2.ShapeType();

    if (F1.IsSame(F2))
    {
      if (BRep_Tool::IsClosed(OE, F1))
      {
        // Temporary Debug for the Bench.
        // Check with YFR.
        // In mode intersection, the edges are not coded in myInitOffsetEdge
        // so, manage case by case
        // Note DUB; for Hidden parts, it is NECESSARY to code CN
        // Analytic Surfaces.
        if (myJoin == GeomAbs_Intersection)
        {
          BRepAdaptor_Surface BS(F1, false);
          GeomAbs_SurfaceType SType = BS.GetType();
          if (SType == GeomAbs_Cylinder || SType == GeomAbs_Cone || SType == GeomAbs_Sphere
              || SType == GeomAbs_Torus)
          {
            B.Continuity(OE, F1, F1, GeomAbs_CN);
          }
          else
          {
            // See YFR : MaJ of myInitOffsetFace
          }
        }
        else if (myInitOffsetEdge.IsImage(ROE))
        {
          if (Type1 == TopAbs_FACE && Type2 == TopAbs_FACE)
          {
            const TopoDS_Face& FRoot = TopoDS::Face(Root1);
            const TopoDS_Edge& EI    = TopoDS::Edge(myInitOffsetEdge.ImageFrom(ROE));
            GeomAbs_Shape      Conti = BRep_Tool::Continuity(EI, FRoot, FRoot);
            if (Conti == GeomAbs_CN)
            {
              B.Continuity(OE, F1, F1, GeomAbs_CN);
            }
            else if (Conti > GeomAbs_C0)
            {
              B.Continuity(OE, F1, F1, GeomAbs_G1);
            }
          }
        }
      }
      continue;
    }

    //  code regularities G1 between :
    //    - sphere and tube : one root is a vertex, the other is an edge
    //                        and the vertex is included in the edge
    //    - face and tube   : one root is a face, the other an edge
    //                        and the edge is included in the face
    //    - face and face    : if two root faces are tangent in
    //                        the initial shape, they will be tangent in the offset shape
    //    - tube and tube  : if 2 edges generating tubes are
    //                        tangents, the 2 will be tangent either.
    if (Type1 == TopAbs_EDGE && Type2 == TopAbs_VERTEX)
    {
      TopoDS_Vertex V1, V2;
      TopExp::Vertices(TopoDS::Edge(Root1), V1, V2);
      if (V1.IsSame(Root2) || V2.IsSame(Root2))
      {
        B.Continuity(OE, F1, F2, GeomAbs_G1);
      }
    }
    else if (Type1 == TopAbs_VERTEX && Type2 == TopAbs_EDGE)
    {
      TopoDS_Vertex V1, V2;
      TopExp::Vertices(TopoDS::Edge(Root2), V1, V2);
      if (V1.IsSame(Root1) || V2.IsSame(Root1))
      {
        B.Continuity(OE, F1, F2, GeomAbs_G1);
      }
    }
    else if (Type1 == TopAbs_FACE && Type2 == TopAbs_EDGE)
    {
      TopExp_Explorer exp2(Root1, TopAbs_EDGE);
      for (; exp2.More(); exp2.Next())
      {
        if (exp2.Current().IsSame(Root2))
        {
          B.Continuity(OE, F1, F2, GeomAbs_G1);
          break;
        }
      }
    }
    else if (Type1 == TopAbs_EDGE && Type2 == TopAbs_FACE)
    {
      TopExp_Explorer exp2(Root2, TopAbs_EDGE);
      for (; exp2.More(); exp2.Next())
      {
        if (exp2.Current().IsSame(Root1))
        {
          B.Continuity(OE, F1, F2, GeomAbs_G1);
          break;
        }
      }
    }
    else if (Type1 == TopAbs_FACE && Type2 == TopAbs_FACE)
    {
      //  if two root faces are tangent in
      //  the initial shape, they will be tangent in the offset shape
      NCollection_List<TopoDS_Shape> LE;
      BRepOffset_Tool::FindCommonShapes(Root1, Root2, TopAbs_EDGE, LE);
      if (LE.Extent() == 1)
      {
        const TopoDS_Edge& Ed = TopoDS::Edge(LE.First());
        if (myAnalyse.HasAncestor(Ed))
        {
          const NCollection_List<BRepOffset_Interval>& LI = myAnalyse.Type(Ed);
          if (LI.Extent() == 1 && LI.First().Type() == ChFiDS_Tangential)
          {
            B.Continuity(OE, F1, F2, GeomAbs_G1);
          }
        }
      }
    }
    else if (Type1 == TopAbs_EDGE && Type2 == TopAbs_EDGE)
    {
      NCollection_List<TopoDS_Shape> LV;
      BRepOffset_Tool::FindCommonShapes(Root1, Root2, TopAbs_VERTEX, LV);
      if (LV.Extent() == 1)
      {
        NCollection_List<TopoDS_Shape> LEdTg;
        myAnalyse.TangentEdges(TopoDS::Edge(Root1), TopoDS::Vertex(LV.First()), LEdTg);
        NCollection_List<TopoDS_Shape>::Iterator it(LEdTg);
        for (; it.More(); it.Next())
        {
          if (it.Value().IsSame(Root2))
          {
            B.Continuity(OE, F1, F2, GeomAbs_G1);
            break;
          }
        }
      }
    }
  }

#ifdef OCCT_DEBUG
  if (ChronBuild)
    Clock.Show();
#endif
}

//=================================================================================================

double ComputeMaxDist(const gp_Pln&                  thePlane,
                      const occ::handle<Geom_Curve>& theCrv,
                      const double                   theFirst,
                      const double                   theLast)
{
  double aMaxDist = 0.;
  int    i, NCONTROL = 23;
  double aPrm, aDist2;
  gp_Pnt aP;
  for (i = 0; i < NCONTROL; i++)
  {
    aPrm = ((NCONTROL - 1 - i) * theFirst + i * theLast) / (NCONTROL - 1);
    aP   = theCrv->Value(aPrm);
    if (Precision::IsInfinite(aP.X()) || Precision::IsInfinite(aP.Y())
        || Precision::IsInfinite(aP.Z()))
    {
      return Precision::Infinite();
    }
    aDist2 = thePlane.SquareDistance(aP);
    if (aDist2 > aMaxDist)
    {
      aMaxDist = aDist2;
    }
  }
  return sqrt(aMaxDist) * 1.05;
}

//=================================================================================================

void UpdateTolerance(TopoDS_Shape&                                                        S,
                     const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& Faces,
                     const TopoDS_Shape& theInitShape)
{
  BRep_Builder                                           B;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> View;
  TopoDS_Vertex                                          V[2];

  // The edges of caps are not modified.
  int j;
  for (j = 1; j <= Faces.Extent(); j++)
  {
    const TopoDS_Shape& F = Faces(j);
    TopExp_Explorer     Exp;
    for (Exp.Init(F, TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      View.Add(Exp.Current());
    }
    // Nor are their vertices measured anew, from fix level 5: a new edge
    // may end on one (the flat faces where a mitre fades out,
    // MitreFadePatches), and the vertex is the shape's -- measured again it
    // came back at 2.02e-7 for the 2.78e-7 it was given with.
    if (BRepOffset_FixLevel() >= 5)
    {
      for (Exp.Init(F, TopAbs_VERTEX); Exp.More(); Exp.Next())
      {
        View.Add(Exp.Current());
      }
    }
  }

  // The edges of initial shape are  not modified
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aMapInitF;
  if (!theInitShape.IsNull())
  {
    TopExp_Explorer anExpF(theInitShape, TopAbs_FACE);
    for (; anExpF.More(); anExpF.Next())
    {
      aMapInitF.Add(anExpF.Current());
      TopExp_Explorer anExpE;
      for (anExpE.Init(anExpF.Current(), TopAbs_EDGE); anExpE.More(); anExpE.Next())
      {
        View.Add(anExpE.Current());
        TopoDS_Iterator anItV(anExpE.Current());
        for (; anItV.More(); anItV.Next())
        {
          View.Add(anItV.Value());
        }
      }
    }
  }

  // Nor is a piece of a cap's edge: a face beyond the cap cut short (the
  // tangent caps' strip ending on it, Thickness.md sec 52) has the edge's
  // curve copied and trimmed, and measured again over the shorter range its
  // samples fall elsewhere and find the gap a few 1e-8 wider than the cap's
  // edge says -- and the vertex the piece shares with the input, at the
  // cap's corner, was grown to it: the input edited. The piece keeps the
  // tolerance it was copied with, as the edge it is cut from does.
  NCollection_List<TopoDS_Edge> aCapEdges;
  for (j = 1; j <= Faces.Extent(); j++)
  {
    for (TopExp_Explorer Exp(Faces(j), TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      if (!BRep_Tool::Degenerated(TopoDS::Edge(Exp.Current())))
      {
        aCapEdges.Append(TopoDS::Edge(Exp.Current()));
      }
    }
  }
  auto aPieceOfCapEdge = [&aCapEdges](const TopoDS_Edge& theE) {
    double                  aF, aL;
    occ::handle<Geom_Curve> aC = BRep_Tool::Curve(theE, aF, aL);
    if (aC.IsNull())
    {
      return false;
    }
    for (NCollection_List<TopoDS_Edge>::Iterator anIt(aCapEdges); anIt.More(); anIt.Next())
    {
      double                  aFC, aLC;
      occ::handle<Geom_Curve> aCC = BRep_Tool::Curve(anIt.Value(), aFC, aLC);
      if (aCC.IsNull() || aCC->DynamicType() != aC->DynamicType()
          || aF < aFC - Precision::PConfusion() || aL > aLC + Precision::PConfusion())
      {
        continue;
      }
      // the same parameters giving the same points: the cap edge's curve
      bool isSame = true;
      for (int k = 0; k <= 4 && isSame; k++)
      {
        const double aT = aF + 0.25 * k * (aL - aF);
        isSame          = aC->Value(aT).Distance(aCC->Value(aT)) <= Precision::Confusion();
      }
      if (isSame)
      {
        return true;
      }
    }
    return false;
  };

  double          Tol;
  TopExp_Explorer anExpF(S, TopAbs_FACE);
  for (; anExpF.More(); anExpF.Next())
  {
    const TopoDS_Shape& F = anExpF.Current();
    if (Faces.Contains(F) || aMapInitF.Contains(F))
    {
      continue;
    }
    BRepAdaptor_Surface aBAS(TopoDS::Face(F), false);
    TopExp_Explorer     Exp;
    for (Exp.Init(F, TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      TopoDS_Edge E         = TopoDS::Edge(Exp.Current());
      bool        isUpdated = false;
      double      aCurrTol  = BRep_Tool::Tolerance(E);
      if (aBAS.GetType() == GeomAbs_Plane)
      {
        // Edge does not seem to have pcurve on plane,
        // so EdgeCorrector does not include it in tolerance calculation
        double                  aFirst, aLast;
        occ::handle<Geom_Curve> aCrv     = BRep_Tool::Curve(E, aFirst, aLast);
        double                  aMaxDist = ComputeMaxDist(aBAS.Plane(), aCrv, aFirst, aLast);
        if (aMaxDist > aCurrTol)
        {
          B.UpdateEdge(E, aMaxDist);
          isUpdated = true;
        }
      }
      if (!View.Contains(E) && aPieceOfCapEdge(E))
      {
        View.Add(E);
      }
      if (View.Add(E))
      {
        E.Locked(false);
        BRepCheck_Edge EdgeCorrector(E);
        Tol = EdgeCorrector.Tolerance();
        if (Tol > aCurrTol)
        {
          B.UpdateEdge(E, Tol);
          isUpdated = true;
        }
      }
      if (isUpdated)
      {
        Tol = BRep_Tool::Tolerance(E);
        // Update the vertices.
        TopExp::Vertices(E, V[0], V[1]);

        for (int i = 0; i <= 1; i++)
        {
          V[i].Locked(false);
          if (View.Add(V[i]))
          {
            occ::handle<BRep_TVertex> TV = occ::down_cast<BRep_TVertex>(V[i].TShape());
            TV->Tolerance(0.);
            BRepCheck_Vertex VertexCorrector(V[i]);
            B.UpdateVertex(V[i], VertexCorrector.Tolerance());
            // use the occasion to clean the vertices.
            (TV->ChangePoints()).Clear();
          }
          B.UpdateVertex(V[i], Tol);
        }
      }
    }
  }
}

//=================================================================================================

void CorrectSolid(TopoDS_Solid& theSol, NCollection_List<TopoDS_Shape>& theSolList)
{
  BRep_Builder             aBB;
  TopoDS_Shape             anOuterShell;
  NCollection_List<double> aVols;
  double                   aVolMax = 0., anOuterVol = 0.;

  TopoDS_Iterator anIt(theSol);
  for (; anIt.More(); anIt.Next())
  {
    const TopoDS_Shape& aSh = anIt.Value();
    GProp_GProps        aVProps;
    BRepGProp::VolumeProperties(aSh, aVProps, true);
    if (std::abs(aVProps.Mass()) > aVolMax)
    {
      anOuterVol   = aVProps.Mass();
      aVolMax      = std::abs(anOuterVol);
      anOuterShell = aSh;
    }
    aVols.Append(aVProps.Mass());
  }
  //
  if (std::abs(anOuterVol) < Precision::Confusion())
  {
    return;
  }
  if (anOuterVol < 0.)
  {
    anOuterShell.Reverse();
  }
  TopoDS_Solid aNewSol;
  aBB.MakeSolid(aNewSol);
  aNewSol.Closed(true);
  aBB.Add(aNewSol, anOuterShell);
  BRepClass3d_SolidClassifier aSolClass(aNewSol);
  //
  anIt.Initialize(theSol);
  NCollection_List<double>::Iterator aVIt(aVols);
  for (; anIt.More(); anIt.Next(), aVIt.Next())
  {
    TopoDS_Shell aSh = TopoDS::Shell(anIt.Value());
    if (aSh.IsSame(anOuterShell))
    {
      continue;
    }
    else
    {
      TopExp_Explorer      aVExp(aSh, TopAbs_VERTEX);
      const TopoDS_Vertex& aV = TopoDS::Vertex(aVExp.Current());
      gp_Pnt               aP = BRep_Tool::Pnt(aV);
      aSolClass.Perform(aP, BRep_Tool::Tolerance(aV));
      if (aSolClass.State() == TopAbs_IN)
      {
        if (aVIt.Value() > 0.)
        {
          aSh.Reverse();
        }
        aBB.Add(aNewSol, aSh);
      }
      else
      {
        if (aVIt.Value() < 0.)
        {
          aSh.Reverse();
        }
        TopoDS_Solid aSol;
        aBB.MakeSolid(aSol);
        aSol.Closed(true);
        aBB.Add(aSol, aSh);
        theSolList.Append(aSol);
      }
    }
  }
  theSol = aNewSol;
}

//=======================================================================
// function : CheckInputData
// purpose  : Check input data for possibility of offset perform.
//=======================================================================
bool BRepOffset_MakeOffset::CheckInputData(const Message_ProgressRange& theRange)
{
  // Set initial error state.
  myError = BRepOffset_NoError;
  TopoDS_Shape aTmpShape;
  myBadShape = aTmpShape;
  Message_ProgressScope aPS(theRange, nullptr, 1);
  // Non-null offset.
  if (std::abs(myOffset) <= myTol)
  {
    bool                                                                         isFound = false;
    NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher>::Iterator anIter(
      myFaceOffset);
    for (; anIter.More(); anIter.Next())
    {
      if (std::abs(anIter.Value()) > myTol)
      {
        isFound = true;
        break;
      }
    }

    if (!isFound)
    {
      // No face with non-null offset found.
      myError = BRepOffset_NullOffset;
      return false;
    }
  }

  // Connectivity of input shape.
  if (!IsConnectedShell(myFaceComp))
  {
    SHOW_TOPO_SHAPE(myFaceComp, "NotConnectedShell");
    myError = BRepOffset_NotConnectedShell;
    return false;
  }

  // Normals check and continuity check.
  const int                                   aPntPerDim = 20; // 21 points on each dimension.
  double                                      aUmin, aUmax, aVmin, aVmax;
  TopExp_Explorer                             anExpSF(myFaceComp, TopAbs_FACE);
  NCollection_Map<occ::handle<TopoDS_TShape>> aPresenceMap;
  TopLoc_Location                             L;
  gp_Pnt2d                                    aPnt2d;
  for (; anExpSF.More(); anExpSF.Next())
  {
    if (!aPS.More())
    {
      myError = BRepOffset_UserBreak;
      return false;
    }
    const TopoDS_Face& aF = TopoDS::Face(anExpSF.Current());

    if (aPresenceMap.Contains(aF.TShape()))
    {
      // Not perform computations with partner shapes,
      // since they are contain same geometry.
      continue;
    }
    aPresenceMap.Add(aF.TShape());

    const occ::handle<Geom_Surface>& aSurf = BRep_Tool::Surface(aF, L);
    BRepTools::UVBounds(aF, aUmin, aUmax, aVmin, aVmax);

    // Continuity check.
    if (aSurf->Continuity() == GeomAbs_C0)
    {
      myError = BRepOffset_C0Geometry;
      return false;
    }

    // Get degenerated points, to avoid check them. They are compared with
    // points of the surface as it lies before the face's location, and are
    // taken back there: left as placed, the pole of a shape that had been
    // moved was not known for one, and the shape was refused for its normal.
    NCollection_DynamicArray<gp_Pnt> aBad3dPnts;
    TopExp_Explorer                  anExpFE(aF, TopAbs_EDGE);
    const gp_Trsf                    aToSurf = L.Transformation().Inverted();
    for (; anExpFE.More(); anExpFE.Next())
    {
      const TopoDS_Edge& aE = TopoDS::Edge(anExpFE.Current());
      if (BRep_Tool::Degenerated(aE))
      {
        aBad3dPnts.Append(BRep_Tool::Pnt((TopExp::FirstVertex(aE))).Transformed(aToSurf));
      }
    }

    // Geometry grid check.
    for (int i = 0; i <= aPntPerDim; i++)
    {
      double aUParam = aUmin + (aUmax - aUmin) * i / aPntPerDim;
      for (int j = 0; j <= aPntPerDim; j++)
      {
        double aVParam = aVmin + (aVmax - aVmin) * j / aPntPerDim;

        myError = checkSinglePoint(aUParam, aVParam, aSurf, aBad3dPnts);
        if (myError != BRepOffset_NoError)
        {
          return false;
        }
      }
    }

    // Vertex list check.
    TopExp_Explorer anExpFV(aF, TopAbs_VERTEX);
    for (; anExpFV.More(); anExpFV.Next())
    {
      const TopoDS_Vertex& aV = TopoDS::Vertex(anExpFV.Current());
      aPnt2d                  = BRep_Tool::Parameters(aV, aF);

      myError = checkSinglePoint(aPnt2d.X(), aPnt2d.Y(), aSurf, aBad3dPnts);
      if (myError != BRepOffset_NoError)
      {
        return false;
      }
    }
  }

  return true;
}

//=======================================================================
// function : GetBadShape
// purpose  : Get shape where problems detected.
//=======================================================================
const TopoDS_Shape& BRepOffset_MakeOffset::GetBadShape() const
{
  return myBadShape;
}

//=================================================================================================

void BRepOffset_MakeOffset::RemoveInternalEdges()
{
  bool            bRemoveWire, bRemoveEdge;
  TopExp_Explorer aExpF, aExpW, aExpE;
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aDMELF;
  //
  TopExp::MapShapesAndAncestors(myOffsetShape, TopAbs_EDGE, TopAbs_FACE, aDMELF);
  //
  aExpF.Init(myOffsetShape, TopAbs_FACE);
  for (; aExpF.More(); aExpF.Next())
  {
    TopoDS_Face& aF = *(TopoDS_Face*)&aExpF.Current();
    //
    NCollection_List<TopoDS_Shape> aLIW;
    //
    aExpW.Init(aF, TopAbs_WIRE);
    for (; aExpW.More(); aExpW.Next())
    {
      TopoDS_Wire& aW = *(TopoDS_Wire*)&aExpW.Current();
      //
      bRemoveWire = true;
      NCollection_List<TopoDS_Shape> aLIE;
      //
      aExpE.Init(aW, TopAbs_EDGE);
      for (; aExpE.More(); aExpE.Next())
      {
        const TopoDS_Edge& aE = *(TopoDS_Edge*)&aExpE.Current();
        if (aE.Orientation() != TopAbs_INTERNAL)
        {
          bRemoveWire = false;
          continue;
        }
        //
        const NCollection_List<TopoDS_Shape>& aLF = aDMELF.FindFromKey(aE);
        bRemoveEdge                               = (aLF.Extent() == 1);
        if (bRemoveEdge)
        {
          aLIE.Append(aE);
        }
        else
        {
          bRemoveWire = false;
        }
      }
      //
      if (bRemoveWire)
      {
        aLIW.Append(aW);
      }
      else if (aLIE.Extent())
      {
        RemoveShapes(aW, aLIE);
      }
    }
    //
    if (aLIW.Extent())
    {
      RemoveShapes(aF, aLIW);
    }
  }
}

//=======================================================================
// static methods implementation
//=======================================================================

//=======================================================================
// function : checkSinglePoint
// purpose  : Check single point on surface for bad normals
//=======================================================================
BRepOffset_Error checkSinglePoint(const double                            theUParam,
                                  const double                            theVParam,
                                  const occ::handle<Geom_Surface>&        theSurf,
                                  const NCollection_DynamicArray<gp_Pnt>& theBadPoints)
{
  gp_Pnt aPnt;
  gp_Vec aD1U, aD1V;
  theSurf->D1(theUParam, theVParam, aPnt, aD1U, aD1V);

  if (aD1U.SquareMagnitude() < Precision::SquareConfusion()
      || aD1V.SquareMagnitude() < Precision::SquareConfusion())
  {
    bool isKnownBadPnt = false;
    for (int anIdx = theBadPoints.Lower(); anIdx <= theBadPoints.Upper(); ++anIdx)
    {
      if (aPnt.SquareDistance(theBadPoints(anIdx)) < Precision::SquareConfusion())
      {
        isKnownBadPnt = true;
        break;
      }
    } // for(int anIdx  = theBadPoints.Lower();

    if (!isKnownBadPnt)
    {
      return BRepOffset_BadNormalsOnGeometry;
    }
    else
    {
      return BRepOffset_NoError;
    }
  } //  if (aD1U.SquareMagnitude() < Precision::SquareConfusion() ||

  if (aD1U.IsParallel(aD1V, Precision::Confusion()))
  {
    // Isolines are collinear.
    return BRepOffset_BadNormalsOnGeometry;
  }

  return BRepOffset_NoError;
}

//=======================================================================
// function : RemoveShapes
// purpose  : Removes the shapes <theLS> from the shape <theS>
//=======================================================================
void RemoveShapes(TopoDS_Shape& theS, const NCollection_List<TopoDS_Shape>& theLS)
{
  BRep_Builder aBB;
  //
  bool bFree = theS.Free();
  theS.Free(true);
  //
  NCollection_List<TopoDS_Shape>::Iterator aIt(theLS);
  for (; aIt.More(); aIt.Next())
  {
    const TopoDS_Shape& aSI = aIt.Value();
    aBB.Remove(theS, aSI);
  }
  //
  theS.Free(bFree);
}

//=======================================================================
// function : UpdateHistory
// purpose  : Updates the history information
//=======================================================================
void UpdateHistory(const NCollection_List<TopoDS_Shape>& theLF,
                   BOPAlgo_Builder&                      theGF,
                   BRepAlgo_Image&                       theImage)
{
  NCollection_List<TopoDS_Shape>::Iterator aIt(theLF);
  for (; aIt.More(); aIt.Next())
  {
    const TopoDS_Shape&                   aF    = aIt.Value();
    const NCollection_List<TopoDS_Shape>& aLFIm = theGF.Modified(aF);
    if (aLFIm.Extent())
    {
      if (theImage.HasImage(aF))
      {
        theImage.Add(aF, aLFIm);
      }
      else
      {
        theImage.Bind(aF, aLFIm);
      }
    }
  }
}

//=================================================================================================

void BRepOffset_MakeOffset::IntersectEdges(
  const NCollection_List<TopoDS_Shape>&                                          theFaces,
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theMapSF,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theMES,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theBuild,
  occ::handle<BRepAlgo_AsDes>&                                                   theAsDes,
  occ::handle<BRepAlgo_AsDes>&                                                   theAsDes2d,
  const Message_ProgressRange&                                                   theRange)
{
  double aTolF;
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aDMVV;
  // intersect edges created from edges
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aMFV;
  Message_ProgressScope                                         aPSOuter(theRange, nullptr, 2);
  Message_ProgressScope aPS1(aPSOuter.Next(), nullptr, theFaces.Extent());
  for (NCollection_List<TopoDS_Shape>::Iterator it(theFaces); it.More(); it.Next())
  {
    const TopoDS_Face& aF = TopoDS::Face(it.Value());
    aTolF                 = BRep_Tool::Tolerance(aF);
    if (!BRepOffset_Inter2d::ConnexIntByInt(aF,
                                            theMapSF.Seek(aF),
                                            theMES,
                                            theBuild,
                                            theAsDes,
                                            theAsDes2d,
                                            myOffset,
                                            aTolF,
                                            myAnalyse,
                                            aMFV,
                                            myImageVV,
                                            myEdgeIntEdges,
                                            aDMVV,
                                            aPS1.Next()))
    {
      myError = BRepOffset_CannotExtentEdge;
      return;
    }
    if (!aPS1.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
  }
  // intersect edges created from vertices
  int                   i, aNbF = aMFV.Extent();
  Message_ProgressScope aPS2(aPSOuter.Next(), "Intersecting edges created from vertices", aNbF);
  for (i = 1; i <= aNbF; ++i)
  {
    const TopoDS_Face&       aF  = TopoDS::Face(aMFV(i));
    const BRepOffset_Offset* OFI = theMapSF.Seek(aF);
    if (!OFI)
    {
      continue;
    }
    aTolF = BRep_Tool::Tolerance(aF);
    BRepOffset_Inter2d::ConnexIntByIntInVert(aF,
                                             OFI,
                                             theMES,
                                             theBuild,
                                             theAsDes,
                                             theAsDes2d,
                                             aTolF,
                                             myAnalyse,
                                             aDMVV,
                                             aPS2.Next());
    if (!aPS2.More())
    {
      myError = BRepOffset_UserBreak;
      return;
    }
  }
  //
  // fuse vertices on edges
  if (!BRepOffset_Inter2d::FuseVertices(aDMVV, theAsDes2d, myImageVV))
  {
    myError = BRepOffset_CannotFuseVertices;
    return;
  }
}

//=================================================================================================

bool TrimEdges(
  const NCollection_List<TopoDS_Shape>&                                          aLFaces,
  const double                                                                   theOffset,
  const BRepOffset_Analyse&                                                      Analyse,
  NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theMapSF,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theMES,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theBuild,
  occ::handle<BRepAlgo_AsDes>&                                                   theAsDes,
  occ::handle<BRepAlgo_AsDes>&                                                   theAsDes2d,
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>&                 theNewEdges,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theETrimEInf,
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>&
    theEdgesOrigins)
{
  TopExp_Explorer Exp, Exp2, ExpC;
  TopoDS_Shape    NE;
  TopoDS_Edge     TNE;
  TopoDS_Face     NF;
  BRep_Builder    B;

  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aMFGenerated;
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aDMEF;
  for (NCollection_List<TopoDS_Shape>::Iterator it(Analyse.NewFaces()); it.More(); it.Next())
  {
    const TopoDS_Shape& aFG = it.Value();
    // aLFaces.Append (aFG);
    aMFGenerated.Add(aFG);
    TopExp::MapShapesAndUniqueAncestors(aFG, TopAbs_EDGE, TopAbs_FACE, aDMEF);
  }

  for (NCollection_List<TopoDS_Shape>::Iterator it(aLFaces); it.More(); it.Next())
  {
    const TopoDS_Face&       FI  = TopoDS::Face(it.Value());
    const BRepOffset_Offset* OFI = theMapSF.Seek(FI);
    NF                           = OFI ? OFI->Face() : FI;
    if (theMES.IsBound(NF))
    {
      NF = TopoDS::Face(theMES(NF));
    }
    // SHOW_TOPO_SHAPE(NF, "TrimEdges");
    //
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>        View;
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> VEmap;
    int                                                           i, aNb;
    //
    TopExp::MapShapes(FI.Oriented(TopAbs_FORWARD), TopAbs_EDGE, VEmap);
    TopExp::MapShapes(FI.Oriented(TopAbs_FORWARD), TopAbs_VERTEX, VEmap);
    //
    aNb = VEmap.Extent();
    for (i = 1; i <= aNb; ++i)
    {
      const TopoDS_Shape& aS = VEmap(i);
      if (!View.Add(aS))
      {
        continue;
      }
      SHOW_TOPO_SHAPE(aS, "Trimming");
      // The face's edges a section is the image of, or a piece of (a closed
      // section: TrimEdge).
      auto anOriginsOf = [&](const TopoDS_Shape& theSec) {
        NCollection_List<TopoDS_Shape> aList;
        for (int j = 1; j <= aNb; ++j)
        {
          if (VEmap(j).ShapeType() != TopAbs_EDGE || !theBuild.IsBound(VEmap(j)))
          {
            continue;
          }
          for (TopExp_Explorer aX(theBuild(VEmap(j)), TopAbs_EDGE); aX.More(); aX.Next())
          {
            if (aX.Current().IsSame(theSec))
            {
              aList.Append(VEmap(j));
              break;
            }
          }
        }
        return aList;
      };
      // An edge the face holds through another (BRepOffset_Analyse::
      // EdgeReplacement) and no section of its own: its image is the other's,
      // trimmed with the face owning it -- the tangent edge of a planar face
      // closed by a wall (TreatTangentCaps).
      if (aS.ShapeType() == TopAbs_EDGE && !theBuild.IsBound(aS)
          && !Analyse.EdgeReplacement(FI, TopoDS::Edge(aS)).IsSame(aS))
      {
        SHOW_TOPO_SHAPE(aS, "TrimReplaced");
        continue;
      }
      //
      if (theBuild.IsBound(aS))
      {
        NE = theBuild(aS);
        // keep connection to original edges
        ExpC.Init(NE, TopAbs_EDGE);
        for (; ExpC.More(); ExpC.Next())
        {
          const TopoDS_Edge&              NEC   = TopoDS::Edge(ExpC.Current());
          NCollection_List<TopoDS_Shape>* pLEOr = theEdgesOrigins.ChangeSeek(NEC);
          if (!pLEOr)
          {
            pLEOr = theEdgesOrigins.Bound(NEC, NCollection_List<TopoDS_Shape>());
          }
          AppendToList(*pLEOr, aS);
          SHOW_TOPO_SHAPE(NEC, "TrimedOriginal", *pLEOr);
        }
        // trim edges
        if (NE.ShapeType() == TopAbs_EDGE)
        {
          if (AddNew(theNewEdges, NE))
          {
            const NCollection_List<TopoDS_Shape> aOrigins = anOriginsOf(NE);
            if (!TrimEdge(TopoDS::Edge(NE),
                          theAsDes2d,
                          theAsDes,
                          theETrimEInf,
                          TopoDS_Vertex(),
                          &aOrigins))
            {
              SHOW_TOPO_SHAPE(NE, "NoTrim");
              return false;
            }
          }
        }
        else
        {
          //------------------------------------------------------------
          // The Intersections are on several edges.
          // The pieces without intersections with neighbors
          // are removed from AsDes.
          //------------------------------------------------------------
          // A section split in two at a seam of the surface it lies on, each
          // piece crossed once, runs on through the end the two share: the
          // side and the groove of #363's Thickness001 offset outward with
          // the Intersection join, the loop they cross in split at the
          // groove's seam, the bottoms' offset crossing it once on each side.
          // Trimmed each to its one vertex alone, neither was, and the side
          // lost its notch over the groove (the offset a null shape).
          // Both pieces crossed, a vertex on each besides its ends: one with
          // none runs on past its face, and a piece trimmed to it lay on it --
          // a groove of two quarter cylinders, each one's section with the
          // side running on over the other's, cut at thousands of points.
          auto isCrossed = [&](const TopoDS_Shape& thePiece) {
            TopoDS_Vertex aV1, aV2;
            TopExp::Vertices(TopoDS::Edge(thePiece), aV1, aV2);
            // a vertex at one of its ends, if not the same, counts as that end
            auto isAt = [](const TopoDS_Vertex& theV, const TopoDS_Vertex& theEnd) {
              return !theEnd.IsNull()
                     && (theV.IsSame(theEnd)
                         || BRep_Tool::Pnt(theV).Distance(BRep_Tool::Pnt(theEnd))
                              <= BRep_Tool::Tolerance(theV) + BRep_Tool::Tolerance(theEnd));
            };
            for (NCollection_List<TopoDS_Shape>::Iterator itD(theAsDes2d->Descendant(thePiece));
                 itD.More();
                 itD.Next())
            {
              const TopoDS_Vertex& aV = TopoDS::Vertex(itD.Value());
              if (!isAt(aV, aV1) && !isAt(aV, aV2))
              {
                return true;
              }
            }
            return false;
          };
          // The two split at a seam: on a periodic surface both lie on, a
          // period apart at the end they share. Two quarter cylinders' sections
          // meet at the edge between the quarters, not at a seam, and are not
          // one section.
          auto isSeamJoint = [](const TopoDS_Edge&   theP,
                                const TopoDS_Edge&   theQ,
                                const TopoDS_Vertex& theV) {
            double aTP, aTQ;
            if (!BRep_Tool::Parameter(theV, theP, aTP) || !BRep_Tool::Parameter(theV, theQ, aTQ))
            {
              return false;
            }
            for (int i = 1;; ++i)
            {
              occ::handle<Geom2d_Curve> aCP;
              occ::handle<Geom_Surface> aS;
              TopLoc_Location           aL;
              double                    aF, aLst;
              BRep_Tool::CurveOnSurface(theP, aCP, aS, aL, aF, aLst, i);
              if (aCP.IsNull())
              {
                return false;
              }
              if (!aS->IsUPeriodic() && !aS->IsVPeriodic())
              {
                continue;
              }
              const occ::handle<Geom2d_Curve> aCQ = BRep_Tool::CurveOnSurface(theQ, aS, aL, aF, aLst);
              if (aCQ.IsNull())
              {
                continue;
              }
              const gp_Vec2d aD(aCP->Value(aTP), aCQ->Value(aTQ));
              if ((aS->IsUPeriodic() && std::abs(std::abs(aD.X()) - aS->UPeriod()) < 1.e-6)
                  || (aS->IsVPeriodic() && std::abs(std::abs(aD.Y()) - aS->VPeriod()) < 1.e-6))
              {
                return true;
              }
            }
          };
          // A piece not crossed at all beyond the shared end runs on past
          // its face: a groove of two quarter cylinders, each one's loop with
          // the side split where the quarters meet, the piece over the other
          // quarter crossed by nothing. The crossed piece is trimmed to that
          // end too, and the other dropped -- kept, it lay on the other
          // quarter's own piece.
          SHOW_TOPO_SHAPE(NE, "TrimPieces");
          NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher> aJoints;
          NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>                   aRunOn;
          // Only the section of an edge between two kept faces: one beside a
          // removed face is a lip's, and the two quarters of a groove removed
          // took the lips inside out. Or of an edge beside a removed face
          // whose kept face runs on, tangent, into another kept face at the
          // edge's end: the groove's quarters with the side removed, each
          // quarter's offset the other's surface, its section with the side
          // split where the quarters meet and run on over the other's.
          auto isRunOnTangent = [&]() {
            if (!Analyse.HasAncestor(aS) || Analyse.Ancestors(aS).Extent() != 1)
            {
              return false;
            }
            for (TopoDS_Iterator aV(aS); aV.More(); aV.Next())
            {
              if (!Analyse.HasAncestor(aV.Value()))
              {
                continue;
              }
              NCollection_List<TopoDS_Shape> aLT;
              Analyse.Edges(TopoDS::Vertex(aV.Value()), ChFiDS_Tangential, aLT);
              for (NCollection_List<TopoDS_Shape>::Iterator itT(aLT); itT.More(); itT.Next())
              {
                if (!itT.Value().IsSame(aS) && Analyse.HasAncestor(itT.Value())
                    && Analyse.Ancestors(itT.Value()).Extent() == 2)
                {
                  return true;
                }
              }
            }
            return false;
          };
          const bool isKeptBoth =
            (Analyse.HasAncestor(aS) && Analyse.Ancestors(aS).Extent() > 1) || isRunOnTangent();
          for (TopExp_Explorer aP(NE, TopAbs_EDGE); isKeptBoth && aP.More(); aP.Next())
          {
            TopoDS_Vertex aP1, aP2;
            TopExp::Vertices(TopoDS::Edge(aP.Current()), aP1, aP2);
            if (aP1.IsNull() || aP2.IsNull() || aP1.IsSame(aP2) || !isCrossed(aP.Current()))
            {
              continue;
            }
            TopoDS_Shape aJoint, aBeyond;
            int          aNbJoints = 0;
            for (TopExp_Explorer aQ(NE, TopAbs_EDGE); aQ.More(); aQ.Next())
            {
              if (aQ.Current().IsSame(aP.Current()))
              {
                continue;
              }
              const bool isQCrossed = isCrossed(aQ.Current());
              for (TopoDS_Iterator aQV(aQ.Current()); aQV.More(); aQV.Next())
              {
                // The end the two share: one vertex, or with a piece run on,
                // two at one point -- the piece's own is the one trimmed to.
                TopoDS_Shape aAt;
                if (aQV.Value().IsSame(aP1) || aQV.Value().IsSame(aP2))
                {
                  aAt = aQV.Value();
                }
                else if (!isQCrossed)
                {
                  const TopoDS_Vertex& aQVx = TopoDS::Vertex(aQV.Value());
                  const gp_Pnt         aQP  = BRep_Tool::Pnt(aQVx);
                  for (const TopoDS_Vertex& aPV : {aP1, aP2})
                  {
                    if (aQP.Distance(BRep_Tool::Pnt(aPV))
                        <= BRep_Tool::Tolerance(aPV) + BRep_Tool::Tolerance(aQVx))
                    {
                      aAt = aPV;
                    }
                  }
                }
                if (!aAt.IsNull()
                    && (!isQCrossed
                        || isSeamJoint(TopoDS::Edge(aP.Current()),
                                       TopoDS::Edge(aQ.Current()),
                                       TopoDS::Vertex(aAt))))
                {
                  if (!aAt.IsSame(aJoint))
                  {
                    ++aNbJoints;
                  }
                  aJoint  = aAt;
                  aBeyond = isQCrossed ? TopoDS_Shape() : aQ.Current();
                }
              }
            }
            if (aNbJoints == 1)
            {
              aJoints.Bind(aP.Current(), aJoint);
              SHOW_TOPO_SHAPE(aP.Current(), "TrimJoint", aJoint);
              if (!aBeyond.IsNull())
              {
                aRunOn.Add(aBeyond);
              }
            }
          }
          for (ExpC.Init(NE, TopAbs_EDGE); ExpC.More(); ExpC.Next())
          {
            TopoDS_Edge NEC = TopoDS::Edge(ExpC.Current());
            if (aRunOn.Contains(NEC) && !aJoints.IsBound(NEC) && theAsDes->HasAscendant(NEC)
                && !theAsDes->HasDescendant(NEC))
            {
              SHOW_TOPO_SHAPE(NEC, "TrimRunOn");
              theAsDes->Remove(NEC);
              continue;
            }
            if (AddNew(theNewEdges, NEC))
            {
              if (!theAsDes2d->Descendant(NEC).IsEmpty())
              {
                const TopoDS_Shape*                  aJoint   = aJoints.Seek(NEC);
                const NCollection_List<TopoDS_Shape> aOrigins = anOriginsOf(NEC);
                if (!TrimEdge(NEC,
                              theAsDes2d,
                              theAsDes,
                              theETrimEInf,
                              aJoint ? TopoDS::Vertex(*aJoint) : TopoDS_Vertex(),
                              &aOrigins))
                {
                  SHOW_TOPO_SHAPE(NEC, "NoTrim1_");
                  return false;
                }
              }
              else
              {
                if (theAsDes->HasAscendant(NEC))
                {
                  SHOW_TOPO_SHAPE(NEC, "NoTrim2_");
                  theAsDes->Remove(NEC);
                }
              }
            }
          }
        }
      }
      else
      {
        if (aS.ShapeType() != TopAbs_EDGE)
        {
          SHOW_TOPO_SHAPE(aS, "NoTrim3_");
          continue;
        }
        // A wall between tangent faces takes its edges from intersections; a
        // strip closing a removed face's tangent edge is offset and takes the
        // offset edge it shares with its tangent neighbour
        // (BRepOffset_Analyse::TreatTangentCaps).
        if (aMFGenerated.Contains(FI) && aDMEF.FindFromKey(aS).Extent() == 1
            && Analyse.NewFaceOffset(FI) == 0.)
        {
          SHOW_TOPO_SHAPE(aS, "NoTrim4_");
          continue;
        }

        if (OFI)
        {
          NE = theMapSF(FI).Generated(aS);
          //// modified by jgv, 19.12.03 for OCC4455 ////
          NE.Orientation(aS.Orientation());
        }
        else
        {
          NE = aS.EmptyCopied();
          // The vertices as <aS> holds them, orientation included: NE keeps
          // aS's orientation, and Add() reverses a vertex under a reversed
          // edge, so taken as the TShape holds them a reversed aS gave NE its
          // ends swapped (FreeCAD docs/TransactionLog.md sec 27.86).
          TopoDS_Vertex V1, V2;
          TopExp::Vertices(TopoDS::Edge(aS), V1, V2, true);
          B.Add(NE, V1);
          B.Add(NE, V2);
        }

        NCollection_List<TopoDS_Shape>* pLEOr = theEdgesOrigins.ChangeSeek(NE);
        if (!pLEOr)
        {
          pLEOr = theEdgesOrigins.Bound(NE, NCollection_List<TopoDS_Shape>());
        }
        AppendToList(*pLEOr, aS);
        //
        if (theMES.IsBound(NE))
        {
          SHOW_TOPO_SHAPE(NE, "Triming1");
          NE = theMES(NE);
          SHOW_TOPO_SHAPE(NE, "TrimingMES");
          NE.Orientation(aS.Orientation());
          if (AddNew(theNewEdges, NE))
          {
            if (!TrimEdge(TopoDS::Edge(NE), theAsDes2d, theAsDes, theETrimEInf))
            {
              SHOW_TOPO_SHAPE(NE, "NoTrim5_");
              return false;
            }
          }
        }
        else
        {
          TopoDS_Edge&      anEdge = TopoDS::Edge(NE);
          BRepAdaptor_Curve aBAC(anEdge);
          if (aBAC.GetType() == GeomAbs_Line)
          {
            TopoDS_Edge aNewEdge;
            BRepOffset_Inter2d::ExtentEdge(anEdge, aNewEdge, theOffset);
            theETrimEInf.Bind(anEdge, aNewEdge);
            SHOW_TOPO_SHAPE(aNewEdge, "TrimExtent");
          }
        }
        theAsDes->Add(NF, NE);
      }
    }
  }
  return true;
}

//=======================================================================
// function : TrimEdge
// purpose  : Trim the edge of the largest of descendants in AsDes2d.
//           Order in AsDes two vertices that have trimmed the edge.
//=======================================================================
bool TrimEdge(
  TopoDS_Edge&                                                              NE,
  const occ::handle<BRepAlgo_AsDes>&                                        AsDes2d,
  occ::handle<BRepAlgo_AsDes>&                                              AsDes,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>& theETrimEInf,
  const TopoDS_Vertex&                                                      theJoint,
  const NCollection_List<TopoDS_Shape>*                                     theOrigins)
{
  TopoDS_Edge   aSourceEdge;
  TopoDS_Vertex V1, V2;
  double        aT1, aT2;
  //
  TopExp::Vertices(NE, V1, V2);
  BRep_Tool::Range(NE, aT1, aT2);
  //
  BOPTools_AlgoTools::MakeSplitEdge(NE, V1, aT1, V2, aT2, aSourceEdge);
  //
  //
  constexpr double aSameParTol = Precision::Confusion();

  double U    = 0.;
  double UMin = Precision::Infinite();
  double UMax = -UMin;

  const NCollection_List<TopoDS_Shape>& LE = AsDes2d->Descendant(NE);
  SHOW_TOPO_SHAPE(NE, "TrimingEdge", LE);
  //
  bool bTrim = false;
  //
  if (LE.Extent() > 1 || (LE.Extent() == 1 && !theJoint.IsNull()))
  {
    // the edge's own ends are skipped -- those, not the ends the vertices
    // taken so far moved V1 and V2 to, or the trim would depend on the
    // order of the list
    const TopoDS_Vertex                     aVF = V1, aVL = V2;
    NCollection_List<TopoDS_Shape>::Iterator it(LE);
    for (; it.More(); it.Next())
    {
      TopoDS_Vertex V = TopoDS::Vertex(it.Value());
      if (V.IsSame(aVF) || V.IsSame(aVL))
      {
        continue;
      }
      if (NE.Orientation() == TopAbs_REVERSED)
      {
        V.Reverse();
      }
      // V.Orientation(TopAbs_INTERNAL);
      if (!FindParameter(V, NE, U))
      {
        double                      f, l;
        occ::handle<Geom_Curve>     theCurve = BRep_Tool::Curve(NE, f, l);
        gp_Pnt                      thePoint = BRep_Tool::Pnt(V);
        GeomAPI_ProjectPointOnCurve Projector(thePoint, theCurve);
        if (Projector.NbPoints() == 0)
        {
          SHOW_TOPO_SHAPE(V, "NoTrimNoPoint");
          continue;
        }
        U = Projector.LowerDistanceParameter();
      }
      if (U < UMin)
      {
        UMin = U;
        V1   = V;
      }
      if (U > UMax)
      {
        UMax = U;
        V2   = V;
      }
    }
    // One vertex of its own: the other end is the one the piece shares with
    // the rest of its section (TrimEdges).
    if (UMin == UMax && !theJoint.IsNull())
    {
      TopoDS_Vertex aJ = theJoint;
      if (NE.Orientation() == TopAbs_REVERSED)
      {
        aJ.Reverse();
      }
      if (FindParameter(aJ, NE, U))
      {
        if (U < UMin)
        {
          UMin = U;
          V1   = aJ;
        }
        if (U > UMax)
        {
          UMax = U;
          V2   = aJ;
        }
      }
    }
    // A closed section, the image of the edges <theOrigins>: the span from
    // the least parameter to the greatest is all of it when a vertex lies at
    // its start, and the edges may lie across its start. Kept: the run of
    // the spans between its vertices that the edges lie on. #363's
    // Thickness001 offset with the Intersection join: the right bottom's
    // section with the side is the whole circle, starting on the side's seam
    // where the bottom's two arcs meet, and kept whole it ran on under the
    // groove and over the left bottom's.
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aOffSpan;
    NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> aShifted;
    double                                                             aCF0, aCL0;
    const occ::handle<Geom_Curve> aCC = BRep_Tool::Curve(NE, aCF0, aCL0);
    if (theOrigins != nullptr && !theOrigins->IsEmpty() && UMin < UMax && aVF.IsSame(aVL)
        && !aCC.IsNull() && aCC->IsPeriodic())
    {
      const double aP     = aCC->Period();
      const double aTolPC = GeomAdaptor_Curve(aCC).Resolution(BRep_Tool::Tolerance(NE) + 1.e-7);
      auto         aFrom  = [&](double theU) {
        double aU = std::fmod(theU - aT1, aP);
        aU        = aU < 0. ? aU + aP : aU;
        return aP - aU < aTolPC ? 0. : aU;
      };
      std::vector<std::pair<double, TopoDS_Vertex>> aVs, aAll;
      // When the least to the greatest is all of it; one starting inside the
      // span kept (#521's circle round the removed cylinder, from 45 degrees)
      // is trimmed right by them, and is left so unless none of the edges
      // lies on that span: the step cut off a cylinder, its side removed,
      // outward -- the bottom's section with the side starts at the seam,
      // where the bottom's two arcs meet, and its two vertices, where the
      // step's wall comes down, hold the piece under the step between them.
      const bool isAll = UMax - UMin > aP - aTolPC;
      if (std::abs(aT2 - aT1 - aP) < aTolPC)
      {
        for (NCollection_List<TopoDS_Shape>::Iterator it(LE); it.More(); it.Next())
        {
          TopoDS_Vertex V = TopoDS::Vertex(it.Value());
          if (V.IsSame(aVF) || V.IsSame(aVL))
          {
            continue;
          }
          if (NE.Orientation() == TopAbs_REVERSED)
          {
            V.Reverse();
          }
          if (!FindParameter(V, NE, U))
          {
            aVs.clear();
            break;
          }
          const double aU    = aFrom(U);
          aAll.emplace_back(aU, V);
          bool         isNew = true;
          for (const auto& aV : aVs)
          {
            isNew = isNew && std::abs(aV.first - aU) > aTolPC;
          }
          if (isNew)
          {
            aVs.emplace_back(aU, V);
          }
        }
      }
      std::sort(aVs.begin(), aVs.end(), [](const auto& a, const auto& b) {
        return a.first < b.first;
      });
      const int         aN = static_cast<int>(aVs.size());
      std::vector<bool> aOn(aN, false);
      for (NCollection_List<TopoDS_Shape>::Iterator it(*theOrigins); aN > 1 && it.More();
           it.Next())
      {
        BRepAdaptor_Curve aCE(TopoDS::Edge(it.Value()));
        for (int k = 1; k < 8; ++k)
        {
          const double aT =
            aCE.FirstParameter() + k * (aCE.LastParameter() - aCE.FirstParameter()) / 8.;
          GeomAPI_ProjectPointOnCurve aProj(aCE.Value(aT), aCC);
          if (aProj.NbPoints() == 0)
          {
            continue;
          }
          const double aU = aFrom(aProj.LowerDistanceParameter());
          int          i  = aN - 1; // the span from the last vertex round to the first
          for (int j = 0; j + 1 < aN; ++j)
          {
            if (aU > aVs[j].first && aU < aVs[j + 1].first)
            {
              i = j;
            }
          }
          aOn[i] = true;
        }
      }
      int aNbOn = 0, aStart = -1;
      for (int i = 0; i < aN; ++i)
      {
        aNbOn += aOn[i] ? 1 : 0;
        if (aOn[i] && !aOn[(i + aN - 1) % aN])
        {
          aStart = i;
        }
      }
      bool isRun = aNbOn > 0 && aNbOn < aN && aStart >= 0;
      for (int k = 0; isRun && k < aNbOn; ++k)
      {
        isRun = aOn[(aStart + k) % aN];
      }
      // Not all of it: only where the span from the least to the greatest
      // holds none of the edges.
      for (int j = 0; isRun && !isAll && j + 1 < aN; ++j)
      {
        const double aU0 = aFrom(UMin), aU1 = aFrom(UMax);
        if (aOn[j] && aVs[j].first >= aU0 - aTolPC && aVs[j + 1].first <= aU1 + aTolPC)
        {
          isRun = false;
        }
      }
      if (isRun)
      {
        const int anEnd = aStart + aNbOn; // the vertex closing the run
        UMin            = aT1 + aVs[aStart].first;
        V1              = aVs[aStart].second;
        UMax            = aT1 + aVs[anEnd % aN].first + (anEnd >= aN ? aP : 0.);
        V2              = aVs[anEnd % aN].second;
        // Each vertex (those at one point alike) inside the run or off it;
        // past the start of the curve, a period on.
        for (const auto& aV : aAll)
        {
          int i = 0;
          for (int j = 0; j < aN; ++j)
          {
            if (std::abs(aVs[j].first - aV.first) <= aTolPC)
            {
              i = j;
            }
          }
          if ((i - aStart + aN) % aN > aNbOn)
          {
            aOffSpan.Add(aV.second);
          }
          else
          {
            aShifted.Bind(aV.second, aT1 + aVs[i].first + (i < aStart ? aP : 0.));
          }
        }
        SHOW_TOPO_SHAPE(NE, "TrimClosedRun");
      }
    }
    //
    if (UMin < UMax)
    {
      NE.Free(true);
      BRep_Builder       B;
      TopAbs_Orientation Or = NE.Orientation();
      NE.Orientation(TopAbs_FORWARD);
      NCollection_List<TopoDS_Shape> LV;
      for (TopoDS_Iterator itV(NE); itV.More(); itV.Next())
      {
        LV.Append(itV.Value());
      }
      for (NCollection_List<TopoDS_Shape>::Iterator itLV(LV); itLV.More(); itLV.Next())
      {
        SHOW_TOPO_SHAPE(itLV.Value(), "TrimRemove");
        B.Remove(NE, itLV.Value());
      }
      // An end found by projection keeps the parameter it was found at, as
      // the vertices between the ends do (below): the corner of the dome
      // outward (Thickness.md sec 31), put on the edge where its neighbours
      // pass through it, and one end of the edge.
      double aTE;
      if (!BRep_Tool::Parameter(V1, NE, aTE) || aShifted.IsBound(V1))
      {
        B.UpdateVertex(V1, UMin, NE, BRep_Tool::Tolerance(V1));
      }
      if (!BRep_Tool::Parameter(V2, NE, aTE) || aShifted.IsBound(V2))
      {
        B.UpdateVertex(V2, UMax, NE, BRep_Tool::Tolerance(V2));
      }
      B.Add(NE, V1.Oriented(TopAbs_FORWARD));
      B.Add(NE, V2.Oriented(TopAbs_REVERSED));
      B.Range(NE, UMin, UMax);
      NE.Orientation(Or);
      AsDes->Add(NE, V1.Oriented(TopAbs_FORWARD));
      AsDes->Add(NE, V2.Oriented(TopAbs_REVERSED));
      BRepLib::SameParameter(NE, aSameParTol, true);
      // The edge's tolerance takes in how far its curve ends from its
      // vertices: an end where two edges that run on almost tangent to each
      // other pass a point and miss each other (the corners of the dome,
      // Thickness.md sec 31) is up to 1.4e-3 from it, on a section whose
      // tolerance said 1e-7.
      {
        double                  aCF, aCL;
        occ::handle<Geom_Curve> aC = BRep_Tool::Curve(NE, aCF, aCL);
        if (!aC.IsNull())
        {
          const gp_Pnt aPF = aC->Value(aCF), aPL = aC->Value(aCL);
          TopoDS_Vertex aVF, aVL;
          TopExp::Vertices(TopoDS::Edge(NE.Oriented(TopAbs_FORWARD)), aVF, aVL);
          double aGap = 0.;
          if (!aVF.IsNull())
          {
            aGap = std::max(aGap, aPF.Distance(BRep_Tool::Pnt(aVF)));
          }
          if (!aVL.IsNull())
          {
            aGap = std::max(aGap, aPL.Distance(BRep_Tool::Pnt(aVL)));
          }
          if (aGap > BRep_Tool::Tolerance(NE))
          {
            B.UpdateEdge(NE, aGap * 1.01);
          }
        }
      }
      if (LE.Extent() > 2)
      {
        for (it.Initialize(LE); it.More(); it.Next())
        {
          TopoDS_Vertex V = TopoDS::Vertex(it.Value());
          if (aOffSpan.Contains(V))
          {
            continue;
          }
          if (const double* aTS = aShifted.Seek(V))
          {
            if (!V.IsSame(V1) && !V.IsSame(V2))
            {
              B.UpdateVertex(V, *aTS, NE, BRep_Tool::Tolerance(V));
            }
          }
          if (!V.IsSame(V1) && !V.IsSame(V2))
          {
            // A vertex found on the edge by projection (above) has no
            // parameter on it, and the loops ask for one: the end of a
            // neighbour's offset edge, stored on this one where the two cross
            // beside it -- the corner of a filleted B-spline dome's top
            // inward, the Intersection join, two vertices 5e-4 apart, one
            // taken for this edge's end. It is given the one it was found at.
            double aTV;
            if (!BRep_Tool::Parameter(V, NE, aTV))
            {
              double                      f, l;
              occ::handle<Geom_Curve>     aC = BRep_Tool::Curve(NE, f, l);
              GeomAPI_ProjectPointOnCurve aProj(BRep_Tool::Pnt(V), aC, f, l);
              if (aProj.NbPoints() == 0
                  || aProj.LowerDistance()
                       > BRep_Tool::Tolerance(V) + BRep_Tool::Tolerance(NE))
              {
                SHOW_TOPO_SHAPE(V, "TrimOffEdge");
                continue;
              }
              B.UpdateVertex(V, aProj.LowerDistanceParameter(), NE, BRep_Tool::Tolerance(V));
            }
            AsDes->Add(NE, V);
          }
        }
      }
      //
      bTrim = true;
    }
    else
    {
      SHOW_TOPO_SHAPE(NE, "NoTrimNoPoint2_", LE);
    }
  }
  else
  {
    SHOW_TOPO_SHAPE(NE, "NoTrimRemove");
  }
  //
  if (!bTrim)
  {
    BRepAdaptor_Curve aBAC(NE);
    if (aBAC.GetType() == GeomAbs_Line)
    {
      if (AsDes->HasAscendant(NE) && !AsDes->HasDescendant(NE))
      {
        AsDes->Remove(NE);
      }
    }
  }
  else
  {
    if (!theETrimEInf.IsBound(NE))
    {
      theETrimEInf.Bind(NE, aSourceEdge);
      SHOW_TOPO_SHAPE(aSourceEdge, "TrimedSource");
      SHOW_TOPO_SHAPE(NE, "Trimed", AsDes->Descendant(NE));
    }
  }
  return true;
}

//=================================================================================================

void GetEnlargedFaces(
  const NCollection_List<TopoDS_Shape>&                                                theFaces,
  const NCollection_DataMap<TopoDS_Shape, BRepOffset_Offset, TopTools_ShapeMapHasher>& theMapSF,
  const NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>&      theMES,
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>& theFacesOrigins,
  BRepAlgo_Image&                                                           theImage,
  NCollection_List<TopoDS_Shape>&                                           theLSF)
{
  for (NCollection_List<TopoDS_Shape>::Iterator it(theFaces); it.More(); it.Next())
  {
    const TopoDS_Shape&      FI  = it.Value();
    TopoDS_Shape             OFI = FI;
    const BRepOffset_Offset* pSO = theMapSF.Seek(FI);
    if (pSO)
    {
      OFI = pSO->Face();
    }
    if (theMES.IsBound(OFI))
    {
      const TopoDS_Face& aLocalFace = TopoDS::Face(theMES(OFI));
      theLSF.Append(aLocalFace);
      theImage.SetRoot(aLocalFace);
      theFacesOrigins.Bind(aLocalFace, FI);
    }
  }
}

//=======================================================================
// function : BuildShellsCompleteInter
// purpose  : Make the shells from list of faces using MakerVolume algorithm.
//           In case there will be more than just one solid, it will be
//           rebuilt using only outer faces.
//=======================================================================
bool BuildShellsCompleteInter(const NCollection_List<TopoDS_Shape>& theLF,
                              BRepAlgo_Image&                       theImage,
                              TopoDS_Shape&                         theShells,
                              const Message_ProgressRange&          theRange)
{
  Message_ProgressScope aPS(theRange, nullptr, 5);
  // make solids
  BOPAlgo_MakerVolume aMV1;
  aMV1.SetArguments(theLF);
  // we need to intersect the faces to process the tangential faces
  aMV1.SetIntersect(true);
  aMV1.SetAvoidInternalShapes(true);
  aMV1.Perform(aPS.Next(3));
  //
  bool bDone = !aMV1.HasErrors();
  if (!bDone)
  {
    return bDone;
  }
  //
  UpdateHistory(theLF, aMV1, theImage);
  //
  const TopoDS_Shape& aResult1 = aMV1.Shape();
  if (aResult1.ShapeType() == TopAbs_SOLID)
  {
    // result is the alone solid, nothing to do
    return GetSubShapes(aResult1, TopAbs_SHELL, theShells);
  }

  // Allocators for effective memory allocations
  // Global allocator for the long-living containers
  occ::handle<NCollection_IncAllocator> anAllocGlob = new NCollection_IncAllocator;
  // Local allocator for the local containers
  occ::handle<NCollection_IncAllocator> anAllocLoc = new NCollection_IncAllocator;

  // Since the <theImage> object does not support multiple ancestors,
  // prepare local copy of the origins, which will be used to resolve
  // non-manifold solids produced by Maker Volume algorithm by comparison
  // of the normal directions of the split faces with their origins.
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
                                           anOrigins(1, anAllocGlob);
  NCollection_List<TopoDS_Shape>::Iterator aItLR(theImage.Roots());
  for (; aItLR.More(); aItLR.Next())
  {
    const TopoDS_Shape& aFR = aItLR.Value();

    // Reset the local allocator
    anAllocLoc->Reset(false);
    // Find the last splits of the root face, including the ones
    // created during MakeVolume operation
    NCollection_List<TopoDS_Shape> aLFIm(anAllocLoc);
    theImage.LastImage(aFR, aLFIm);

    NCollection_List<TopoDS_Shape>::Iterator aItLFIm(aLFIm);
    for (; aItLFIm.More(); aItLFIm.Next())
    {
      const TopoDS_Shape&             aFIm  = aItLFIm.Value();
      NCollection_List<TopoDS_Shape>* pLFOr = anOrigins.ChangeSeek(aFIm);
      if (!pLFOr)
      {
        pLFOr = anOrigins.Bound(aFIm, NCollection_List<TopoDS_Shape>(anAllocGlob));
      }
      pLFOr->Append(aFR);
    }
  }

  // Reset the local allocator
  anAllocLoc->Reset(false);
  // It is necessary to rebuild the solids, avoiding internal faces
  // Map faces to solids
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aDMFS(1, anAllocLoc);
  TopExp::MapShapesAndAncestors(aResult1, TopAbs_FACE, TopAbs_SOLID, aDMFS);
  //
  int i, aNb = aDMFS.Extent();
  bDone = (aNb > 0);
  if (!bDone)
  {
    // unable to build any solid
    return bDone;
  }
  //
  // get faces attached to only one solid
  NCollection_List<TopoDS_Shape> aLF(anAllocLoc);
  for (i = 1; i <= aNb; ++i)
  {
    const NCollection_List<TopoDS_Shape>& aLS = aDMFS(i);
    if (aLS.Extent() == 1)
    {
      const TopoDS_Shape& aF = aDMFS.FindKey(i);
      aLF.Append(aF);
    }
  }
  //
  // make solids from the new list
  BOPAlgo_MakerVolume aMV2;
  aMV2.SetArguments(aLF);
  // no need to intersect this time
  aMV2.SetIntersect(false);
  aMV2.SetAvoidInternalShapes(true);
  aMV2.Perform(aPS.Next());
  bDone = !aMV2.HasErrors();
  if (!bDone)
  {
    return bDone;
  }
  //
  const TopoDS_Shape& aResult2 = aMV2.Shape();
  if (aResult2.ShapeType() == TopAbs_SOLID)
  {
    return GetSubShapes(aResult2, TopAbs_SHELL, theShells);
  }
  //
  TopExp_Explorer aExp(aResult2, TopAbs_FACE);
  bDone = aExp.More();
  if (!bDone)
  {
    return bDone;
  }
  //
  aLF.Clear();
  aDMFS.Clear();
  anAllocLoc->Reset(true);

  // the result is non-manifold - resolve it comparing normal
  // directions of the offset faces and original faces
  for (; aExp.More(); aExp.Next())
  {
    const TopoDS_Face&                    aF    = TopoDS::Face(aExp.Current());
    const NCollection_List<TopoDS_Shape>* pLFOr = anOrigins.Seek(aF);
    if (!pLFOr)
    {
      Standard_ASSERT_INVOKE("BRepOffset_MakeOffset::BuildShellsCompleteInterSplit(): "
                             "Origins map does not contain the split face");
      continue;
    }
    // Check orientation
    NCollection_List<TopoDS_Shape>::Iterator aItLOr(*pLFOr);
    for (; aItLOr.More(); aItLOr.Next())
    {
      const TopoDS_Face& aFOr = TopoDS::Face(aItLOr.Value());
      if (BRepOffset_Tool::CheckPlanesNormals(aF, aFOr))
      {
        aLF.Append(aF);
        break;
      }
    }
  }
  //
  // make solid from most outer faces with correct normal direction
  BOPAlgo_MakerVolume aMV3;
  aMV3.SetArguments(aLF);
  aMV3.SetIntersect(false);
  aMV3.SetAvoidInternalShapes(true);
  aMV3.Perform(aPS.Next());
  bDone = !aMV3.HasErrors();
  if (!bDone)
  {
    return bDone;
  }
  //
  const TopoDS_Shape& aResult3 = aMV3.Shape();
  return GetSubShapes(aResult3, TopAbs_SHELL, theShells);
}

//=================================================================================================

const NCollection_List<TopoDS_Shape>& BRepOffset_MakeOffset::Generated(const TopoDS_Shape& theS)
{
  myGenerated.Clear();
  const TopAbs_ShapeEnum aType = theS.ShapeType();
  switch (aType)
  {
    case TopAbs_VERTEX: {
      if (myAnalyse.HasAncestor(theS))
      {
        NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aMFence;
        const NCollection_List<TopoDS_Shape>&                  aLA = myAnalyse.Ancestors(theS);
        NCollection_List<TopoDS_Shape>::Iterator               itLA(aLA);
        for (; myGenerated.IsEmpty() && itLA.More(); itLA.Next())
        {
          const TopoDS_Shape& aE = itLA.Value();
          if (!myInitOffsetEdge.HasImage(aE))
          {
            continue;
          }
          NCollection_List<TopoDS_Shape> aLEIm;
          myInitOffsetEdge.LastImage(aE, aLEIm);
          NCollection_List<TopoDS_Shape>::Iterator itLEIm(aLEIm);
          for (; myGenerated.IsEmpty() && itLEIm.More(); itLEIm.Next())
          {
            TopoDS_Iterator itV(itLEIm.Value());
            for (; itV.More(); itV.Next())
            {
              if (!aMFence.Add(itV.Value()))
              {
                myGenerated.Append(itV.Value());
                break;
              }
            }
          }
        }
      }
    }
      [[fallthrough]];
    case TopAbs_EDGE: {
      if (myInitOffsetEdge.HasImage(theS))
      {
        myInitOffsetEdge.LastImage(theS, myGenerated);
      }
    }
      [[fallthrough]];
    case TopAbs_FACE: {
      TopoDS_Shape        aS        = theS;
      const TopoDS_Shape* aPlanface = myFacePlanfaceMap.Seek(aS);
      if (aPlanface)
      {
        aS = TopoDS::Face(*aPlanface);
      }

      if (!myFaces.Contains(aS) && myInitOffsetFace.HasImage(aS))
      {
        myInitOffsetFace.LastImage(aS, myGenerated);

        if (!myFaces.IsEmpty())
        {
          // Reverse generated shapes in case of small solids.
          // Useful only for faces without influence on others.
          NCollection_List<TopoDS_Shape>::Iterator it(myGenerated);
          for (; it.More(); it.Next())
          {
            it.ChangeValue().Reverse();
          }
        }
      }
      break;
    }
    case TopAbs_SOLID: {
      if (theS.IsSame(myShape))
      {
        myGenerated.Append(myOffsetShape);
      }
      break;
    }
    default:
      break;
  }

  if (myResMap.IsEmpty())
  {
    TopExp::MapShapes(myOffsetShape, myResMap);
  }

  for (NCollection_List<TopoDS_Shape>::Iterator it(myGenerated); it.More();)
  {
    if (myResMap.Contains(it.Value()))
    {
      it.Next();
    }
    else
    {
      myGenerated.Remove(it);
    }
  }

  return myGenerated;
}

//=================================================================================================

const NCollection_List<TopoDS_Shape>& BRepOffset_MakeOffset::Modified(const TopoDS_Shape& theShape)
{
  myGenerated.Clear();

  if (theShape.ShapeType() == TopAbs_FACE)
  {
    TopoDS_Shape        aS        = theShape;
    const TopoDS_Shape* aPlanface = myFacePlanfaceMap.Seek(aS);
    if (aPlanface)
    {
      aS = TopoDS::Face(*aPlanface);
    }

    if (myFaces.Contains(aS) && myInitOffsetFace.HasImage(aS))
    {
      myInitOffsetFace.LastImage(aS, myGenerated);

      if (!myFaces.IsEmpty())
      {
        // Reverse generated shapes in case of small solids.
        // Useful only for faces without influence on others.
        NCollection_List<TopoDS_Shape>::Iterator it(myGenerated);
        for (; it.More(); it.Next())
        {
          it.ChangeValue().Reverse();
        }
      }
    }
  }

  // A face of the shape that stays in a thick solid, made again because an
  // edge it shares with a removed face was cut (MakeFaces), and that edge
  // itself, in its pieces or joined again: they are the shape's own, on its
  // own surface and curve, and the images hold what they became. Nothing
  // was said of them -- Generated answers with a face's offset, and this
  // with a removed face's rim alone -- so that 78 of the 116 walls of
  // #360's plate, 4 inward, were faces of the result no element of the
  // input answered for, and whoever names a result by its history had to
  // name them by their neighbours.
  // A face made planar (IsPlanar) was made again under its plane.
  const TopAbs_ShapeEnum aType = theShape.ShapeType();
  const TopoDS_Shape*    aPlan = aType == TopAbs_FACE ? myFacePlanfaceMap.Seek(theShape) : nullptr;
  const TopoDS_Shape&    aKey  = aPlan ? *aPlan : theShape;
  if (myGenerated.IsEmpty() && (aType == TopAbs_FACE || aType == TopAbs_EDGE)
      && !myFaces.Contains(aKey) && myImageOffset.HasImage(aKey))
  {
    if (myResMap.IsEmpty())
    {
      TopExp::MapShapes(myOffsetShape, myResMap);
    }
    if (!myResMap.Contains(theShape))
    {
      NCollection_List<TopoDS_Shape> aLIm;
      myImageOffset.LastImage(aKey, aLIm);
      for (NCollection_List<TopoDS_Shape>::Iterator it(aLIm); it.More(); it.Next())
      {
        if (it.Value().ShapeType() == aType && !it.Value().IsSame(theShape)
            && myResMap.Contains(it.Value()))
        {
          myGenerated.Append(it.Value());
        }
      }
    }
  }

  return myGenerated;
}

//=================================================================================================

bool BRepOffset_MakeOffset::IsDeleted(const TopoDS_Shape& theS)
{
  if (myResMap.IsEmpty())
  {
    TopExp::MapShapes(myOffsetShape, myResMap);
  }

  if (myResMap.Contains(theS))
  {
    return false;
  }

  return Generated(theS).IsEmpty() && Modified(theS).IsEmpty();
}

//=================================================================================================

bool GetSubShapes(const TopoDS_Shape&    theShape,
                  const TopAbs_ShapeEnum theSSType,
                  TopoDS_Shape&          theResult)
{
  TopExp_Explorer aExp(theShape, theSSType);
  if (!aExp.More())
  {
    return false;
  }
  //
  TopoDS_Compound aResult;
  BRep_Builder().MakeCompound(aResult);
  //
  for (; aExp.More(); aExp.Next())
  {
    const TopoDS_Shape& aSS = aExp.Current();
    BRep_Builder().Add(aResult, aSS);
  }
  theResult = aResult;
  return true;
}

//=================================================================================================

void BRepOffset_MakeOffset::analyzeProgress(const double                theWhole,
                                            NCollection_Array1<double>& theSteps) const
{
  theSteps.Init(0.0);

  // Set, approximately, the proportions for each operation.
  // It is not a problem that the sum of the set values will not
  // be equal to 100%, as the values will be normalized.
  // The main point is to make the proportions valid relatively each other.

  // Proportions will be different for different connection types
  bool isArc = (myJoin == GeomAbs_Arc);
  bool isPlanarIntCase =
    myInter && !isArc && myIsPlanar && !myThickening && myFaces.IsEmpty() && IsSolid(myShape);

  theSteps(PIOperation_CheckInputData) = 1.;
  theSteps(PIOperation_Analyse)        = 2.;
  theSteps(PIOperation_BuildOffsetBy)  = isPlanarIntCase ? 70. : (isArc ? 20. : 50.);
  theSteps(PIOperation_Intersection)   = isPlanarIntCase ? 0. : (isArc ? 50. : 20.);
  if (myThickening)
  {
    theSteps(PIOperation_MakeMissingWalls) = 5.;
  }
  theSteps(PIOperation_MakeShells) = isPlanarIntCase ? 25. : 5.;
  theSteps(PIOperation_MakeSolid)  = 5.;
  if (myIsPerformSewing && myThickening)
  {
    theSteps(PIOperation_Sewing) = 10.;
  }

  normalizeSteps(theWhole, theSteps);
}

//=======================================================================
// function : IsPlanar
// purpose  : Checks if all the faces of the shape are planes
//=======================================================================
bool BRepOffset_MakeOffset::IsPlanar()
{
  bool         aIsNonPlanarFound = false;
  BRep_Builder aBB;

  TopExp_Explorer aExp(myShape, TopAbs_FACE);
  for (; aExp.More(); aExp.Next())
  {
    const TopoDS_Face&  aF = *(TopoDS_Face*)&aExp.Current();
    BRepAdaptor_Surface aBAS(aF, false);
    if (aBAS.GetType() == GeomAbs_Plane)
    {
      continue;
    }

    if (myIsLinearizationAllowed)
    {
      // define the toleance
      double aTolForFace = BRep_Tool::Tolerance(aF);

      // try to linearize
      occ::handle<Geom_Surface> aSurf = BRep_Tool::Surface(aF);
      GeomLib_IsPlanarSurface   aPlanarityChecker(aSurf, Precision::Confusion());
      if (aPlanarityChecker.IsPlanar())
      {
        gp_Pln aPln = aPlanarityChecker.Plan();
        double u1, u2, v1, v2, um, vm;
        aSurf->Bounds(u1, u2, v1, v2);
        bool isInf1 = Precision::IsInfinite(u1), isInf2 = Precision::IsInfinite(u2);
        if (!isInf1 && !isInf2)
        {
          um = (u1 + u2) / 2.;
        }
        else if (isInf1 && !isInf2)
        {
          um = u2 - 1.;
        }
        else if (!isInf1 && isInf2)
        {
          um = u1 + 1.;
        }
        else // isInf1 && isInf2
        {
          um = 0.;
        }
        isInf1 = Precision::IsInfinite(v1), isInf2 = Precision::IsInfinite(v2);
        if (!isInf1 && !isInf2)
        {
          vm = (v1 + v2) / 2.;
        }
        else if (isInf1 && !isInf2)
        {
          vm = v2 - 1.;
        }
        else if (!isInf1 && isInf2)
        {
          vm = v1 + 1.;
        }
        else // isInf1 && isInf2
        {
          vm = 0.;
        }
        gp_Pnt aP;
        gp_Vec aD1, aD2;
        aBAS.D1(um, vm, aP, aD1, aD2);
        gp_Vec aNorm    = aD1.Crossed(aD2);
        gp_Dir aPlnNorm = aPln.Position().Direction();
        if (aNorm.Dot(aPlnNorm) < 0.)
        {
          aPlnNorm.Reverse();
          gp_Ax1 anAx(aPln.Position().Location(), aPlnNorm);
          aPln.SetAxis(anAx);
        }
        occ::handle<Geom_Plane> aPlane = new Geom_Plane(aPln);
        TopoDS_Face             aPlanarFace;
        aBB.MakeFace(aPlanarFace, aPlane, aTolForFace);
        TopoDS_Face aFaceForward = aF;
        aFaceForward.Orientation(TopAbs_FORWARD);
        TopoDS_Iterator anItFace(aFaceForward);
        for (; anItFace.More(); anItFace.Next())
        {
          const TopoDS_Shape& aWire = anItFace.Value();
          aBB.Add(aPlanarFace, aWire);
        }
        RemoveSeamAndDegeneratedEdges(aPlanarFace, aFaceForward);
        myFacePlanfaceMap.Bind(aF, aPlanarFace);
        if (myFaces.Contains(aF))
        {
          myFaces.RemoveKey(aF);
          myFaces.Add(aPlanarFace);
        }
      }
      else
      {
        aIsNonPlanarFound = true;
      }
    }
    else
    {
      aIsNonPlanarFound = true;
    }
  }

  // A removed face of a sphere that reaches a pole stands in for its wall,
  // which lies on the sphere past its outline and so round the pole: the
  // face is replaced, as a face made planar is, by its twin on the sphere
  // with the axis turned off it (BRepOffset_Tool::TurnedOffPole).
  for (int i = 1; i <= myOriginalFaces.Extent(); ++i)
  {
    const TopoDS_Face aF = TopoDS::Face(myOriginalFaces(i));
    TopoDS_Face       aTwin;
    if (myFacePlanfaceMap.IsBound(aF) || !BRepOffset_Tool::TurnedOffPole(aF, aTwin))
    {
      continue;
    }
    myFacePlanfaceMap.Bind(aF, aTwin);
    if (myFaces.Contains(aF))
    {
      myFaces.RemoveKey(aF);
      myFaces.Add(aTwin);
    }
    SHOW_TOPO_SHAPE(aTwin, "RemovedFaceTurned");
  }

  return (!aIsNonPlanarFound);
}

//=======================================================================
// function : RemoveSeamAndDegeneratedEdges
// purpose  : Removes useless seam and degenerated edges from a face that becomes planar
//=======================================================================
void RemoveSeamAndDegeneratedEdges(const TopoDS_Face& theFace, const TopoDS_Face& theOldFace)
{
  TopoDS_Face aFace = theFace;
  aFace.Orientation(TopAbs_FORWARD);

  bool                               aIsDegOrSeamFound = false;
  NCollection_Sequence<TopoDS_Shape> aEseq;
  TopExp_Explorer                    anExplo(aFace, TopAbs_EDGE);
  for (; anExplo.More(); anExplo.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExplo.Current());
    if (BRep_Tool::Degenerated(anEdge) || BRepTools::IsReallyClosed(anEdge, theOldFace))
    {
      aIsDegOrSeamFound = true;
    }
    else
    {
      aEseq.Append(anEdge);
    }
  }

  if (!aIsDegOrSeamFound)
  {
    return;
  }

  // Reconstruct wires
  BRep_Builder                   aBB;
  NCollection_List<TopoDS_Shape> aWlist;
  TopoDS_Iterator                anItFace(aFace);
  for (; anItFace.More(); anItFace.Next())
  {
    aWlist.Append(anItFace.Value());
  }

  aFace.Free(true);
  NCollection_List<TopoDS_Shape>::Iterator anItl(aWlist);
  for (; anItl.More(); anItl.Next())
  {
    aBB.Remove(aFace, anItl.Value());
  }

  while (!aEseq.IsEmpty())
  {
    TopoDS_Wire aNewWire;
    aBB.MakeWire(aNewWire);
    TopoDS_Edge aCurEdge = TopoDS::Edge(aEseq(1));
    aBB.Add(aNewWire, aCurEdge);
    aEseq.Remove(1);
    TopoDS_Vertex aFirstVertex, aCurVertex;
    TopExp::Vertices(aCurEdge, aFirstVertex, aCurVertex, true); // with orientation
    while (!aCurVertex.IsSame(aFirstVertex))
    {
      TopoDS_Vertex aV1, aV2;
      int           ind;
      for (ind = 1; ind <= aEseq.Length(); ind++)
      {
        aCurEdge = TopoDS::Edge(aEseq(ind));
        TopExp::Vertices(aCurEdge, aV1, aV2, true); // with orientation
        if (aV1.IsSame(aCurVertex))
        {
          break;
        }
      }
      if (ind > aEseq.Length())
      { // error occurred: wire is not closed
        break;
      }

      aBB.Add(aNewWire, aCurEdge);
      aEseq.Remove(ind);
      aCurVertex = aV2;
    }

    aBB.Add(aFace, aNewWire);
  }
}

//=================================================================================================

bool IsSolid(const TopoDS_Shape& theS)
{
  TopExp_Explorer aExp(theS, TopAbs_SOLID);
  return aExp.More();
}

//=======================================================================
// function : AppendToList
// purpose  : Add to a list only unique elements
//=======================================================================
void AppendToList(NCollection_List<TopoDS_Shape>& theList, const TopoDS_Shape& theShape)
{
  NCollection_List<TopoDS_Shape>::Iterator aIt(theList);
  for (; aIt.More(); aIt.Next())
  {
    const TopoDS_Shape& aS = aIt.Value();
    if (aS.IsSame(theShape))
    {
      return;
    }
  }
  theList.Append(theShape);
}
