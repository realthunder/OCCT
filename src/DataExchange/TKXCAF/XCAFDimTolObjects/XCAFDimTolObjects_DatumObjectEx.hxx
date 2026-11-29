// Copyright (c) 2026 the Thundereal fork of OCCT
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _XCAFDimTolObjects_DatumObjectEx_HeaderFile
#define _XCAFDimTolObjects_DatumObjectEx_HeaderFile

#include <XCAFDimTolObjects_DatumObject.hxx>
#include <TCollection_HAsciiString.hxx>

//! Fork-only. What the fork reads and writes of a datum beyond upstream's
//! XCAFDimTolObjects_DatumObject: kept in this derived class, not in the base, whose layout is
//! upstream's (a binary built against upstream OCCT loads against the fork:
//! tests/fork/abi). XCAFDoc_Datum::GetObject() makes one of these;
//! SetObject() takes the extra fields of one. An object of the plain base class
//! -- made by code built against upstream -- has them at their defaults: Of()
//! reads them so, and Ensure() makes an object one of these before they are
//! set.
class XCAFDimTolObjects_DatumObjectEx : public XCAFDimTolObjects_DatumObject
{
public:
  Standard_EXPORT XCAFDimTolObjects_DatumObjectEx();

  //! A copy of theObj: its base fields, and its own when it is one of these
  Standard_EXPORT XCAFDimTolObjects_DatumObjectEx(const occ::handle<XCAFDimTolObjects_DatumObject>& theObj);

  //! theObj as one of these: itself when it is one, else a copy put in its place
  Standard_EXPORT static occ::handle<XCAFDimTolObjects_DatumObjectEx> Ensure(occ::handle<XCAFDimTolObjects_DatumObject>& theObj);

  //! theObj as one of these to read: itself when it is one, else one with the
  //! extra fields at their defaults (never null)
  Standard_EXPORT static occ::handle<XCAFDimTolObjects_DatumObjectEx> Of(const occ::handle<XCAFDimTolObjects_DatumObject>& theObj);

  //! The kind of graphic presenting it, as a file named it ('note', 'label', ...)
  void SetPresentationType(const occ::handle<TCollection_HAsciiString>& theType)
  {
    myPresentationType = theType;
  }

  occ::handle<TCollection_HAsciiString> GetPresentationType() const
  {
    return myPresentationType;
  }

  DEFINE_STANDARD_RTTIEXT(XCAFDimTolObjects_DatumObjectEx, XCAFDimTolObjects_DatumObject)

private:
  occ::handle<TCollection_HAsciiString> myPresentationType;
};

#endif // _XCAFDimTolObjects_DatumObjectEx_HeaderFile
