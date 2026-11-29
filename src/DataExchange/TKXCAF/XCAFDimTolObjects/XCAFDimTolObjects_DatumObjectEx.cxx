// Copyright (c) 2026 the Thundereal fork of OCCT
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <XCAFDimTolObjects_DatumObjectEx.hxx>

IMPLEMENT_STANDARD_RTTIEXT(XCAFDimTolObjects_DatumObjectEx, XCAFDimTolObjects_DatumObject)

//=================================================================================================

XCAFDimTolObjects_DatumObjectEx::XCAFDimTolObjects_DatumObjectEx() = default;

//=================================================================================================

XCAFDimTolObjects_DatumObjectEx::XCAFDimTolObjects_DatumObjectEx(const occ::handle<XCAFDimTolObjects_DatumObject>& theObj)
    : XCAFDimTolObjects_DatumObject(theObj)
{
  occ::handle<XCAFDimTolObjects_DatumObjectEx> anEx = occ::down_cast<XCAFDimTolObjects_DatumObjectEx>(theObj);
  if (!anEx.IsNull())
  {
    myPresentationType = anEx->myPresentationType;
  }
}

//=================================================================================================

occ::handle<XCAFDimTolObjects_DatumObjectEx> XCAFDimTolObjects_DatumObjectEx::Ensure(occ::handle<XCAFDimTolObjects_DatumObject>& theObj)
{
  occ::handle<XCAFDimTolObjects_DatumObjectEx> anEx = occ::down_cast<XCAFDimTolObjects_DatumObjectEx>(theObj);
  if (anEx.IsNull())
  {
    anEx   = theObj.IsNull() ? new XCAFDimTolObjects_DatumObjectEx() : new XCAFDimTolObjects_DatumObjectEx(theObj);
    theObj = anEx;
  }
  return anEx;
}

//=================================================================================================

occ::handle<XCAFDimTolObjects_DatumObjectEx> XCAFDimTolObjects_DatumObjectEx::Of(const occ::handle<XCAFDimTolObjects_DatumObject>& theObj)
{
  occ::handle<XCAFDimTolObjects_DatumObjectEx> anEx = occ::down_cast<XCAFDimTolObjects_DatumObjectEx>(theObj);
  if (anEx.IsNull())
  {
    static const occ::handle<XCAFDimTolObjects_DatumObjectEx> aDefaults = new XCAFDimTolObjects_DatumObjectEx();
    anEx = aDefaults;
  }
  return anEx;
}
