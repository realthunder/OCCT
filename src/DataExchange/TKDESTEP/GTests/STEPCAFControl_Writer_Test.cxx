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

#include <algorithm>
#include <regex>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <DESTEP_Parameters.hxx>
#include <Interface_Check.hxx>
#include <Interface_CheckIterator.hxx>
#include <Interface_InterfaceModel.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_Sequence.hxx>
#include <STEPCAFControl_Reader.hxx>
#include <STEPCAFControl_Writer.hxx>
#include <StepBasic_ConversionBasedUnitAndLengthUnit.hxx>
#include <StepBasic_MeasureWithUnit.hxx>
#include <StepBasic_NamedUnit.hxx>
#include <StepBasic_SiUnitAndLengthUnit.hxx>
#include <StepBasic_Unit.hxx>
#include <StepDimTol_GeometricTolerance.hxx>
#include <StepRepr_CompositeShapeAspect.hxx>
#include <TCollection_HAsciiString.hxx>
#include <TDF_Label.hxx>
#include <TDF_Tool.hxx>
#include <TDocStd_Document.hxx>
#include <TopExp.hxx>
#include <TopoDS_Shape.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <Transfer_FinderProcess.hxx>
#include <XCAFDimTolObjects_DatumObject.hxx>
#include <XCAFDimTolObjects_DimensionObject.hxx>
#include <XCAFDimTolObjects_GeomToleranceObject.hxx>
#include <XCAFDoc_Datum.hxx>
#include <XCAFDoc_Dimension.hxx>
#include <XCAFDoc_DimTolTool.hxx>
#include <XCAFDoc_DocumentTool.hxx>
#include <XCAFDoc_GeomTolerance.hxx>
#include <XCAFDoc_ShapeTool.hxx>
#include <XSControl_TransferWriter.hxx>
#include <XSControl_WorkSession.hxx>
#include <gp_Pnt.hxx>

namespace
{
//! Reads the file and returns its one dimension; null when the file is not read or has not one.
occ::handle<XCAFDimTolObjects_DimensionObject> readDimension(const std::string& theFile,
                                                             int&               theNbRead)
{
  theNbRead = 0;
  STEPCAFControl_Reader aReader;
  aReader.SetGDTMode(true);
  std::istringstream            anIn(theFile);
  occ::handle<TDocStd_Document> aReadDoc = new TDocStd_Document("BinXCAF");
  if (aReader.ReadStream("dimension.step", anIn) != IFSelect_RetDone || !aReader.Transfer(aReadDoc))
  {
    return nullptr;
  }
  NCollection_Sequence<TDF_Label> aLabels;
  XCAFDoc_DocumentTool::DimTolTool(aReadDoc->Main())->GetDimensionLabels(aLabels);
  theNbRead = aLabels.Length();
  occ::handle<XCAFDoc_Dimension> aDimension;
  if (theNbRead != 1 || !aLabels(1).FindAttribute(XCAFDoc_Dimension::GetID(), aDimension))
  {
    return nullptr;
  }
  return aDimension->GetObject();
}

//! Writes a box with one dimension on it, the given one, and reads it back.
//! Null when the file is not written whole or the dimension does not come back.
occ::handle<XCAFDimTolObjects_DimensionObject> writeAndRead(
  const occ::handle<XCAFDimTolObjects_DimensionObject>& theDimension,
  const DESTEP_Parameters::WriteMode_StepSchema         theSchema,
  std::string&                                          theFile,
  int&                                                  theNbRead)
{
  theNbRead               = 0;
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(10., 20., 30.).Shape();
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(aBox, TopAbs_FACE, aFaces);

  occ::handle<TDocStd_Document>   aDoc       = new TDocStd_Document("BinXCAF");
  occ::handle<XCAFDoc_ShapeTool>  aShapeTool = XCAFDoc_DocumentTool::ShapeTool(aDoc->Main());
  occ::handle<XCAFDoc_DimTolTool> aDimTool   = XCAFDoc_DocumentTool::DimTolTool(aDoc->Main());
  const TDF_Label                 aPart      = aShapeTool->AddShape(aBox, false);
  NCollection_Sequence<TDF_Label> aFirst, aSecond;
  aFirst.Append(aShapeTool->AddSubShape(aPart, aFaces(1)));
  if (theDimension->GetType() == XCAFDimTolObjects_DimensionType_Location_Angular
      || theDimension->GetType() == XCAFDimTolObjects_DimensionType_Location_LinearDistance)
  {
    aSecond.Append(aShapeTool->AddSubShape(aPart, aFaces(3)));
  }
  const TDF_Label aDimLabel = aDimTool->AddDimension();
  aDimTool->SetDimension(aFirst, aSecond, aDimLabel);
  occ::handle<XCAFDoc_Dimension> aDimension;
  if (!aDimLabel.FindAttribute(XCAFDoc_Dimension::GetID(), aDimension))
  {
    return nullptr;
  }
  aDimension->SetObject(theDimension);

  DESTEP_Parameters aParams;
  aParams.WriteSchema = theSchema;
  STEPCAFControl_Writer aWriter;
  aWriter.SetDimTolMode(true);
  std::ostringstream anOut;
  if (!aWriter.Transfer(aDoc, aParams, STEPControl_AsIs)
      || aWriter.WriteStream(anOut) != IFSelect_RetDone)
  {
    return nullptr;
  }
  theFile = anOut.str();

  return readDimension(theFile, theNbRead);
}

occ::handle<XCAFDimTolObjects_DimensionObject> newDimension(
  const XCAFDimTolObjects_DimensionType theType,
  const double                          theValue)
{
  occ::handle<XCAFDimTolObjects_DimensionObject> aDimension =
    new XCAFDimTolObjects_DimensionObject();
  aDimension->SetType(theType);
  aDimension->SetValue(theValue);
  return aDimension;
}

const XCAFDimTolObjects_DimensionType THE_ANGLES[] = {
  XCAFDimTolObjects_DimensionType_Location_Angular,
  XCAFDimTolObjects_DimensionType_Size_Angular};
} // namespace

// An angle's value has a unit of its own, the degree. With no tolerance to bring it into the
// model the file had "$" for it, and the writer returned an error.
TEST(STEPCAFControl_WriterTest, AngleWithoutToleranceIsWrittenWhole)
{
  for (const XCAFDimTolObjects_DimensionType aType : THE_ANGLES)
  {
    for (const bool hasDecimals : {false, true})
    {
      SCOPED_TRACE(testing::Message() << "type " << aType << ", decimals " << hasDecimals);
      occ::handle<XCAFDimTolObjects_DimensionObject> aDimension = newDimension(aType, 120.);
      if (hasDecimals)
      {
        aDimension->SetNbOfDecimalPlaces(3, 2);
      }
      std::string                                          aFile;
      int                                                  aNbRead = 0;
      const occ::handle<XCAFDimTolObjects_DimensionObject> aRead =
        writeAndRead(aDimension, DESTEP_Parameters::WriteMode_StepSchema_AP242DIS, aFile, aNbRead);
      ASSERT_FALSE(aRead.IsNull());
      EXPECT_EQ(aFile.find("UNKNOWN REF"), std::string::npos);
      EXPECT_NE(aFile.find("'DEGREE'"), std::string::npos);
      EXPECT_EQ(aRead->GetType(), aType);
      EXPECT_NEAR(aRead->GetValue(), 120., 1e-9);
    }
  }
}

// AP203 and AP214 files carry no dimension; one in the document does not spoil them.
TEST(STEPCAFControl_WriterTest, AngleInSchemasWithoutDimensions)
{
  for (const DESTEP_Parameters::WriteMode_StepSchema aSchema :
       {DESTEP_Parameters::WriteMode_StepSchema_AP203,
        DESTEP_Parameters::WriteMode_StepSchema_AP214IS})
  {
    SCOPED_TRACE(testing::Message() << "schema " << aSchema);
    std::string aFile;
    int         aNbRead = 0;
    writeAndRead(newDimension(XCAFDimTolObjects_DimensionType_Location_Angular, 120.),
                 aSchema,
                 aFile,
                 aNbRead);
    EXPECT_FALSE(aFile.empty());
    EXPECT_EQ(aFile.find("UNKNOWN REF"), std::string::npos);
    EXPECT_EQ(aNbRead, 0);
  }
}

// An angle's small, large or equal is its angular qualifier, not the maximum, minimum or
// average of a dimension's value: it is written whether or not that one is set.
TEST(STEPCAFControl_WriterTest, AngularQualifierRoundTrip)
{
  const std::pair<XCAFDimTolObjects_AngularQualifier, const char*> aQualifiers[] = {
    {XCAFDimTolObjects_AngularQualifier_Small, ".SMALL."},
    {XCAFDimTolObjects_AngularQualifier_Large, ".LARGE."},
    {XCAFDimTolObjects_AngularQualifier_Equal, ".EQUAL."}};
  for (const XCAFDimTolObjects_DimensionType aType : THE_ANGLES)
  {
    for (const auto& [aQualifier, aName] : aQualifiers)
    {
      for (const bool hasMaximum : {false, true})
      {
        SCOPED_TRACE(testing::Message()
                     << "type " << aType << ", " << aName << ", maximum " << hasMaximum);
        occ::handle<XCAFDimTolObjects_DimensionObject> aDimension = newDimension(aType, 60.);
        aDimension->SetAngularQualifier(aQualifier);
        if (hasMaximum)
        {
          aDimension->SetQualifier(XCAFDimTolObjects_DimensionQualifier_Max);
        }
        std::string                                          aFile;
        int                                                  aNbRead = 0;
        const occ::handle<XCAFDimTolObjects_DimensionObject> aRead =
          writeAndRead(aDimension,
                       DESTEP_Parameters::WriteMode_StepSchema_AP242DIS,
                       aFile,
                       aNbRead);
        ASSERT_FALSE(aRead.IsNull());
        EXPECT_NE(aFile.find(aName), std::string::npos);
        EXPECT_EQ(aRead->GetAngularQualifier(), aQualifier);
        EXPECT_NEAR(aRead->GetValue(), 60., 1e-9);
      }
    }
  }
}

// A file with a parameter missing in a dimension's records is read, the dimension as far as it
// goes; each of these took the program down.
TEST(STEPCAFControl_WriterTest, DamagedDimensionRecordsAreRead)
{
  occ::handle<XCAFDimTolObjects_DimensionObject> aDimension =
    newDimension(XCAFDimTolObjects_DimensionType_Location_Angular, 120.);
  aDimension->SetNbOfDecimalPlaces(3, 2);
  std::string aFile;
  int         aNbRead = 0;
  ASSERT_FALSE(
    writeAndRead(aDimension, DESTEP_Parameters::WriteMode_StepSchema_AP242DIS, aFile, aNbRead)
      .IsNull());
  // The writer breaks long records into lines
  aFile.erase(std::remove(aFile.begin(), aFile.end(), '\n'), aFile.end());

  const std::pair<const char*, const char*> aDamages[] = {
    {"(QUALIFIED_REPRESENTATION_ITEM\\s*\\()\\s*\\([^)]*\\)", "the value's qualifiers"},
    {"([^_]REPRESENTATION_ITEM\\s*\\()\\s*'nominal value'", "the value's name"},
    {"(CONVERSION_BASED_UNIT\\s*\\(\\s*'DEGREE'\\s*,)\\s*#\\d+", "the unit's factor"},
    {"(ANGULAR_LOCATION\\s*\\()\\s*'angle'", "the dimension's name"}};
  for (const auto& [aPattern, aName] : aDamages)
  {
    SCOPED_TRACE(aName);
    const std::string aDamaged = std::regex_replace(aFile, std::regex(aPattern), "$1$$");
    ASSERT_NE(aDamaged, aFile);
    readDimension(aDamaged, aNbRead);
    EXPECT_EQ(aNbRead, 1);
  }
}

namespace
{
//! Writes a box with a diameter of 12 on it and theDimension beside it, on one face or two, and
//! reads the file back. Returns the dimensions read; null when the file is refused.
occ::handle<TDocStd_Document> writeBesideDiameter(
  const occ::handle<XCAFDimTolObjects_DimensionObject>& theDimension,
  const bool                                            isOnTwo,
  std::string&                                          theFile,
  int&                                                  theNbWarnings,
  NCollection_Sequence<TDF_Label>&                      theRead)
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(10., 20., 30.).Shape();
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(aBox, TopAbs_FACE, aFaces);
  occ::handle<TDocStd_Document>   aDoc       = new TDocStd_Document("BinXCAF");
  occ::handle<XCAFDoc_ShapeTool>  aShapeTool = XCAFDoc_DocumentTool::ShapeTool(aDoc->Main());
  occ::handle<XCAFDoc_DimTolTool> aDimTool   = XCAFDoc_DocumentTool::DimTolTool(aDoc->Main());
  const TDF_Label                 aPart      = aShapeTool->AddShape(aBox, false);
  const occ::handle<XCAFDimTolObjects_DimensionObject> aDiameter =
    newDimension(XCAFDimTolObjects_DimensionType_Size_Diameter, 12.);
  for (const occ::handle<XCAFDimTolObjects_DimensionObject>& anObject : {theDimension, aDiameter})
  {
    NCollection_Sequence<TDF_Label> aFirst, aSecond;
    aFirst.Append(aShapeTool->AddSubShape(aPart, aFaces(1)));
    if (isOnTwo && anObject == theDimension)
    {
      aSecond.Append(aShapeTool->AddSubShape(aPart, aFaces(3)));
    }
    const TDF_Label aLabel = aDimTool->AddDimension();
    aDimTool->SetDimension(aFirst, aSecond, aLabel);
    occ::handle<XCAFDoc_Dimension> aDimension;
    aLabel.FindAttribute(XCAFDoc_Dimension::GetID(), aDimension);
    aDimension->SetObject(anObject);
  }

  DESTEP_Parameters aParams;
  aParams.WriteSchema = DESTEP_Parameters::WriteMode_StepSchema_AP242DIS;
  STEPCAFControl_Writer aWriter;
  aWriter.SetDimTolMode(true);
  std::ostringstream anOut;
  if (!aWriter.Transfer(aDoc, aParams, STEPControl_AsIs))
  {
    return nullptr;
  }
  theNbWarnings = 0;
  Interface_CheckIterator aChecks =
    aWriter.ChangeWriter().WS()->TransferWriter()->FinderProcess()->CheckList(false);
  for (aChecks.Start(); aChecks.More(); aChecks.Next())
  {
    for (int i = 1; i <= aChecks.Value()->NbWarnings(); ++i)
    {
      theNbWarnings +=
        std::string(aChecks.Value()->CWarning(i)).find("is not written") != std::string::npos;
    }
  }
  if (aWriter.WriteStream(anOut) != IFSelect_RetDone)
  {
    return nullptr;
  }
  theFile = anOut.str();
  STEPCAFControl_Reader aReader;
  aReader.SetGDTMode(true);
  std::istringstream            anIn(theFile);
  occ::handle<TDocStd_Document> aReadDoc = new TDocStd_Document("BinXCAF");
  if (aReader.ReadStream("dimensions.step", anIn) != IFSelect_RetDone
      || !aReader.Transfer(aReadDoc))
  {
    return nullptr;
  }
  XCAFDoc_DocumentTool::DimTolTool(aReadDoc->Main())->GetDimensionLabels(theRead);
  return aReadDoc;
}

occ::handle<XCAFDimTolObjects_DimensionObject> dimensionOf(const TDF_Label& theLabel)
{
  occ::handle<XCAFDoc_Dimension> aDimension;
  return theLabel.FindAttribute(XCAFDoc_Dimension::GetID(), aDimension) ? aDimension->GetObject()
                                                                        : nullptr;
}
} // namespace

// A dimension that can not be written as one -- of no type and no value, as the reader keeps one
// its file gives no value for, or a location with one shape -- is left out with a warning, and
// the others are written: it cost the whole file, or came out as a location of 0.
TEST(STEPCAFControl_WriterTest, DimensionThatCanNotBeWrittenIsLeftOut)
{
  const std::tuple<const char*, occ::handle<XCAFDimTolObjects_DimensionObject>, bool> aCases[] = {
    {"no type, no value, one shape", new XCAFDimTolObjects_DimensionObject(), false},
    {"no type, no value, two shapes", new XCAFDimTolObjects_DimensionObject(), true},
    {"distance, one shape",
     newDimension(XCAFDimTolObjects_DimensionType_Location_LinearDistance, 20.),
     false},
    {"angle, one shape",
     newDimension(XCAFDimTolObjects_DimensionType_Location_Angular, 60.),
     false}};
  for (const auto& [aName, aDimension, isOnTwo] : aCases)
  {
    SCOPED_TRACE(aName);
    std::string                         aFile;
    int                                 aNbWarnings = 0;
    NCollection_Sequence<TDF_Label>     aRead;
    const occ::handle<TDocStd_Document> aDoc =
      writeBesideDiameter(aDimension, isOnTwo, aFile, aNbWarnings, aRead);
    EXPECT_EQ(aNbWarnings, 1);
    ASSERT_FALSE(aDoc.IsNull());
    ASSERT_EQ(aRead.Length(), 1);
    EXPECT_EQ(dimensionOf(aRead(1))->GetType(), XCAFDimTolObjects_DimensionType_Size_Diameter);
    EXPECT_NEAR(dimensionOf(aRead(1))->GetValue(), 12., 1e-9);
  }
}

// The graphic of a dimension left out is written, as one of no dimension
TEST(STEPCAFControl_WriterTest, GraphicOfDimensionLeftOutIsKept)
{
  occ::handle<XCAFDimTolObjects_DimensionObject> aDimension =
    new XCAFDimTolObjects_DimensionObject();
  aDimension->SetPresentation(
    BRepBuilderAPI_MakeEdge(gp_Pnt(0., 0., 40.), gp_Pnt(9., 0., 40.)).Edge(),
    new TCollection_HAsciiString("Linear Size.1"));
  std::string                         aFile;
  int                                 aNbWarnings = 0;
  NCollection_Sequence<TDF_Label>     aRead;
  const occ::handle<TDocStd_Document> aDoc =
    writeBesideDiameter(aDimension, false, aFile, aNbWarnings, aRead);
  EXPECT_EQ(aNbWarnings, 1);
  ASSERT_FALSE(aDoc.IsNull());
  int aNbGraphics = 0, aNbDiameters = 0;
  for (NCollection_Sequence<TDF_Label>::Iterator anIter(aRead); anIter.More(); anIter.Next())
  {
    const occ::handle<XCAFDimTolObjects_DimensionObject> anObject = dimensionOf(anIter.Value());
    aNbGraphics += anObject->GetType() == XCAFDimTolObjects_DimensionType_DimensionPresentation
                   && !anObject->GetPresentation().IsNull();
    aNbDiameters += anObject->GetType() == XCAFDimTolObjects_DimensionType_Size_Diameter;
  }
  EXPECT_EQ(aRead.Length(), 2);
  EXPECT_EQ(aNbGraphics, 1);
  EXPECT_EQ(aNbDiameters, 1);
}

namespace
{
//! A document of one box, its length theLength: a diameter on two of its faces, one composite
//! shape aspect of them, and a flatness on a third face, the feature of datum A itself -- both as
//! STEPCAFControl_Reader keeps them. Two such documents have the same label entries.
occ::handle<TDocStd_Document> documentOfBox(const double theLength)
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(theLength, 20., 30.).Shape();
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(aBox, TopAbs_FACE, aFaces);

  occ::handle<TDocStd_Document>   aDoc       = new TDocStd_Document("BinXCAF");
  occ::handle<XCAFDoc_ShapeTool>  aShapeTool = XCAFDoc_DocumentTool::ShapeTool(aDoc->Main());
  occ::handle<XCAFDoc_DimTolTool> aDimTool   = XCAFDoc_DocumentTool::DimTolTool(aDoc->Main());
  const TDF_Label                 aPart      = aShapeTool->AddShape(aBox, false);
  TDF_Label                       aFaceL[3];
  TCollection_AsciiString         anEntry[3];
  for (int i = 0; i < 3; ++i)
  {
    aFaceL[i] = aShapeTool->AddSubShape(aPart, aFaces(i + 1));
    TDF_Tool::Entry(aFaceL[i], anEntry[i]);
  }
  NCollection_Sequence<TDF_Label> aPair, aThird, aNone;
  aPair.Append(aFaceL[0]);
  aPair.Append(aFaceL[1]);
  aThird.Append(aFaceL[2]);

  const TDF_Label aDimLabel = aDimTool->AddDimension();
  aDimTool->SetDimension(aPair, aNone, aDimLabel);
  occ::handle<XCAFDoc_Dimension> aDimension;
  aDimLabel.FindAttribute(XCAFDoc_Dimension::GetID(), aDimension);
  aDimension->SetObject(newDimension(XCAFDimTolObjects_DimensionType_Size_Diameter, theLength));
  XCAFDoc_DimTolTool::SetAspectStructure(aDimLabel,
                                         false,
                                         TCollection_AsciiString("@7C{|}(") + anEntry[0] + ","
                                           + anEntry[1] + ")");

  const TCollection_AsciiString aFeature    = TCollection_AsciiString("@8D{|}(") + anEntry[2] + ")";
  const TDF_Label               aDatumLabel = aDimTool->AddDatum();
  aDimTool->SetDatum(aThird, aDatumLabel);
  occ::handle<XCAFDoc_Datum> aDatum;
  aDatumLabel.FindAttribute(XCAFDoc_Datum::GetID(), aDatum);
  occ::handle<XCAFDimTolObjects_DatumObject> aDatumObject = new XCAFDimTolObjects_DatumObject();
  aDatumObject->SetName(new TCollection_HAsciiString("A"));
  aDatum->SetObject(aDatumObject);
  XCAFDoc_DimTolTool::SetAspectStructure(aDatumLabel, false, aFeature);

  const TDF_Label aTolLabel = aDimTool->AddGeomTolerance();
  aDimTool->SetGeomTolerance(aThird, aTolLabel);
  occ::handle<XCAFDoc_GeomTolerance> aTolerance;
  aTolLabel.FindAttribute(XCAFDoc_GeomTolerance::GetID(), aTolerance);
  occ::handle<XCAFDimTolObjects_GeomToleranceObject> aTolObject =
    new XCAFDimTolObjects_GeomToleranceObject();
  aTolObject->SetType(XCAFDimTolObjects_GeomToleranceType_Flatness);
  aTolObject->SetValue(0.1);
  aTolerance->SetObject(aTolObject);
  XCAFDoc_DimTolTool::SetAspectStructure(aTolLabel, false, aFeature);
  return aDoc;
}

//! How many of theGDTs are on faces of the part thePart
int gdtsOfPart(const NCollection_Sequence<TDF_Label>& theGDTs, const TDF_Label& thePart)
{
  int aNb = 0;
  for (NCollection_Sequence<TDF_Label>::Iterator anIter(theGDTs); anIter.More(); anIter.Next())
  {
    NCollection_Sequence<TDF_Label> aFirst, aSecond;
    XCAFDoc_DimTolTool::GetRefShapeLabel(anIter.Value(), aFirst, aSecond);
    aNb += !aFirst.IsEmpty() && aFirst.First().Father() == thePart;
  }
  return aNb;
}
} // namespace

// Two documents given to one writer, one Transfer() each: the GD&T of each on its own part. The
// shape aspects written were kept by the entries of the shapes' labels from one document to the
// next, which has the same entries: the second's GD&T came out on the first's part.
TEST(STEPCAFControl_WriterTest, GDTOfSecondDocumentIsOnItsOwnPart)
{
  DESTEP_Parameters aParams;
  aParams.WriteSchema = DESTEP_Parameters::WriteMode_StepSchema_AP242DIS;
  STEPCAFControl_Writer aWriter;
  aWriter.SetDimTolMode(true);
  const occ::handle<TDocStd_Document> aFirst = documentOfBox(10.), aSecond = documentOfBox(50.);
  ASSERT_TRUE(aWriter.Transfer(aFirst, aParams, STEPControl_AsIs));
  ASSERT_TRUE(aWriter.Transfer(aSecond, aParams, STEPControl_AsIs));
  std::ostringstream anOut;
  ASSERT_EQ(aWriter.WriteStream(anOut), IFSelect_RetDone);

  STEPCAFControl_Reader aReader;
  aReader.SetGDTMode(true);
  std::istringstream            anIn(anOut.str());
  occ::handle<TDocStd_Document> aRead = new TDocStd_Document("BinXCAF");
  ASSERT_EQ(aReader.ReadStream("two.step", anIn), IFSelect_RetDone);
  ASSERT_TRUE(aReader.Transfer(aRead));
  NCollection_Sequence<TDF_Label> aParts, aDimensions, aTolerances;
  XCAFDoc_DocumentTool::ShapeTool(aRead->Main())->GetFreeShapes(aParts);
  XCAFDoc_DocumentTool::DimTolTool(aRead->Main())->GetDimensionLabels(aDimensions);
  XCAFDoc_DocumentTool::DimTolTool(aRead->Main())->GetGeomToleranceLabels(aTolerances);
  ASSERT_EQ(aParts.Length(), 2);
  EXPECT_EQ(aDimensions.Length(), 2);
  EXPECT_EQ(aTolerances.Length(), 2);
  for (NCollection_Sequence<TDF_Label>::Iterator aPart(aParts); aPart.More(); aPart.Next())
  {
    EXPECT_EQ(gdtsOfPart(aDimensions, aPart.Value()), 1);
    EXPECT_EQ(gdtsOfPart(aTolerances, aPart.Value()), 1);
  }
}

// One document given to one writer twice: what its GD&T share is written once, as before
TEST(STEPCAFControl_WriterTest, AspectsOfOneDocumentAreSharedBetweenTransfers)
{
  DESTEP_Parameters aParams;
  aParams.WriteSchema = DESTEP_Parameters::WriteMode_StepSchema_AP242DIS;
  STEPCAFControl_Writer aWriter;
  aWriter.SetDimTolMode(true);
  const occ::handle<TDocStd_Document> aDoc = documentOfBox(10.);
  ASSERT_TRUE(aWriter.Transfer(aDoc, aParams, STEPControl_AsIs));
  ASSERT_TRUE(aWriter.Transfer(aDoc, aParams, STEPControl_AsIs));
  const occ::handle<Interface_InterfaceModel> aModel        = aWriter.Writer().WS()->Model();
  int                                         aNbComposites = 0;
  for (int i = 1; i <= aModel->NbEntities(); ++i)
  {
    aNbComposites += aModel->Value(i)->IsInstance(STANDARD_TYPE(StepRepr_CompositeShapeAspect));
  }
  EXPECT_EQ(aNbComposites, 1);
}

// A dimension's connection point is written on the feature of a datum too
TEST(STEPCAFControl_WriterTest, ConnectionPointOfDimensionOnDatumFeature)
{
  const occ::handle<TDocStd_Document> aDoc     = documentOfBox(10.);
  occ::handle<XCAFDoc_DimTolTool>     aDimTool = XCAFDoc_DocumentTool::DimTolTool(aDoc->Main());
  NCollection_Sequence<TDF_Label>     aDimensions, aTolerances, aThird, aSecond;
  aDimTool->GetDimensionLabels(aDimensions);
  aDimTool->GetGeomToleranceLabels(aTolerances);
  XCAFDoc_DimTolTool::GetRefShapeLabel(aTolerances(1), aThird, aSecond);
  TCollection_AsciiString aFeature;
  ASSERT_TRUE(XCAFDoc_DimTolTool::GetAspectStructure(aTolerances(1), false, aFeature));
  aDimTool->SetDimension(aThird, aSecond, aDimensions(1));
  XCAFDoc_DimTolTool::SetAspectStructure(aDimensions(1), false, aFeature);
  occ::handle<XCAFDoc_Dimension> aDimension;
  ASSERT_TRUE(aDimensions(1).FindAttribute(XCAFDoc_Dimension::GetID(), aDimension));
  occ::handle<XCAFDimTolObjects_DimensionObject> anObject = aDimension->GetObject();
  anObject->SetPoint(gp_Pnt(1., 2., 3.));
  aDimension->SetObject(anObject);

  DESTEP_Parameters aParams;
  aParams.WriteSchema = DESTEP_Parameters::WriteMode_StepSchema_AP242DIS;
  STEPCAFControl_Writer aWriter;
  aWriter.SetDimTolMode(true);
  ASSERT_TRUE(aWriter.Transfer(aDoc, aParams, STEPControl_AsIs));
  std::ostringstream anOut;
  ASSERT_EQ(aWriter.WriteStream(anOut), IFSelect_RetDone);
  int aNbRead = 0;
  EXPECT_FALSE(readDimension(anOut.str(), aNbRead).IsNull());
  EXPECT_EQ(aNbRead, 1);
}

// A dimension of one side with a second connection point: there is nothing to derive it from
TEST(STEPCAFControl_WriterTest, SecondConnectionPointOfDimensionOfOneSide)
{
  const occ::handle<TDocStd_Document> aDoc = documentOfBox(10.);
  NCollection_Sequence<TDF_Label>     aDimensions;
  XCAFDoc_DocumentTool::DimTolTool(aDoc->Main())->GetDimensionLabels(aDimensions);
  occ::handle<XCAFDoc_Dimension> aDimension;
  ASSERT_TRUE(aDimensions(1).FindAttribute(XCAFDoc_Dimension::GetID(), aDimension));
  occ::handle<XCAFDimTolObjects_DimensionObject> anObject = aDimension->GetObject();
  anObject->SetPoint2(gp_Pnt(1., 2., 3.));
  aDimension->SetObject(anObject);

  DESTEP_Parameters aParams;
  aParams.WriteSchema = DESTEP_Parameters::WriteMode_StepSchema_AP242DIS;
  STEPCAFControl_Writer aWriter;
  aWriter.SetDimTolMode(true);
  ASSERT_TRUE(aWriter.Transfer(aDoc, aParams, STEPControl_AsIs));
  std::ostringstream anOut;
  ASSERT_EQ(aWriter.WriteStream(anOut), IFSelect_RetDone);
  EXPECT_EQ(anOut.str().find("SHAPE_ASPECT_DERIVING_RELATIONSHIP"), std::string::npos)
    << anOut.str().substr(anOut.str().find("SHAPE_ASPECT_DERIVING_RELATIONSHIP"), 60);
  int aNbRead = 0;
  EXPECT_FALSE(readDimension(anOut.str(), aNbRead).IsNull());
  EXPECT_EQ(aNbRead, 1);
}

// A tolerance in a document without a dimension is in the unit of the file, not in metres: the
// context the unit is taken from was looked for after the tolerances were written
TEST(STEPCAFControl_WriterTest, ToleranceWithoutDimensionIsInUnitOfFile)
{
  for (const bool isInch : {false, true})
  {
    const occ::handle<TDocStd_Document> aDoc = documentOfBox(10.);
    NCollection_Sequence<TDF_Label>     aDimensions;
    XCAFDoc_DocumentTool::DimTolTool(aDoc->Main())->GetDimensionLabels(aDimensions);
    ASSERT_EQ(aDimensions.Length(), 1);
    aDimensions(1).ForgetAllAttributes();

    DESTEP_Parameters aParams;
    aParams.WriteSchema = DESTEP_Parameters::WriteMode_StepSchema_AP242DIS;
    aParams.WriteUnit   = isInch ? UnitsMethods_LengthUnit_Inch : UnitsMethods_LengthUnit_Millimeter;
    STEPCAFControl_Writer aWriter;
    aWriter.SetDimTolMode(true);
    ASSERT_TRUE(aWriter.Transfer(aDoc, aParams, STEPControl_AsIs));
    std::ostringstream anOut;
    ASSERT_EQ(aWriter.WriteStream(anOut), IFSelect_RetDone);

    const occ::handle<Interface_InterfaceModel> aModel       = aWriter.Writer().WS()->Model();
    int                                         aNbTolerance = 0;
    for (int i = 1; i <= aModel->NbEntities(); ++i)
    {
      const occ::handle<StepDimTol_GeometricTolerance> aTolerance =
        occ::down_cast<StepDimTol_GeometricTolerance>(aModel->Value(i));
      if (aTolerance.IsNull())
      {
        continue;
      }
      ++aNbTolerance;
      const occ::handle<StepBasic_MeasureWithUnit> aMagnitude =
        occ::down_cast<StepBasic_MeasureWithUnit>(aTolerance->Magnitude());
      ASSERT_FALSE(aMagnitude.IsNull());
      const occ::handle<StepBasic_NamedUnit>       aUnit = aMagnitude->UnitComponent().NamedUnit();
      if (isInch)
      {
        EXPECT_NEAR(aMagnitude->ValueComponent(), 0.1 / 25.4, 1.e-9);
        EXPECT_FALSE(occ::down_cast<StepBasic_ConversionBasedUnitAndLengthUnit>(aUnit).IsNull());
      }
      else
      {
        EXPECT_NEAR(aMagnitude->ValueComponent(), 0.1, 1.e-9);
        const occ::handle<StepBasic_SiUnitAndLengthUnit> anSi =
          occ::down_cast<StepBasic_SiUnitAndLengthUnit>(aUnit);
        ASSERT_FALSE(anSi.IsNull());
        EXPECT_TRUE(anSi->HasPrefix() && anSi->Prefix() == StepBasic_spMilli);
      }
    }
    EXPECT_EQ(aNbTolerance, 1);
  }
}
