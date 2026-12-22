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
#include <utility>

#include <BRepPrimAPI_MakeBox.hxx>
#include <DESTEP_Parameters.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_Sequence.hxx>
#include <STEPCAFControl_Reader.hxx>
#include <STEPCAFControl_Writer.hxx>
#include <TDF_Label.hxx>
#include <TDocStd_Document.hxx>
#include <TopExp.hxx>
#include <TopoDS_Shape.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <XCAFDimTolObjects_DimensionObject.hxx>
#include <XCAFDoc_Dimension.hxx>
#include <XCAFDoc_DimTolTool.hxx>
#include <XCAFDoc_DocumentTool.hxx>
#include <XCAFDoc_ShapeTool.hxx>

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
