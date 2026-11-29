// Copyright (c) 2026 the Thundereal fork of OCCT
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <XCAFDimTolObjects_DimensionObjectEx.hxx>

IMPLEMENT_STANDARD_RTTIEXT(XCAFDimTolObjects_DimensionObjectEx, XCAFDimTolObjects_DimensionObject)

//=================================================================================================

XCAFDimTolObjects_DimensionObjectEx::XCAFDimTolObjects_DimensionObjectEx() = default;

//=================================================================================================

XCAFDimTolObjects_DimensionObjectEx::XCAFDimTolObjects_DimensionObjectEx(const occ::handle<XCAFDimTolObjects_DimensionObject>& theObj)
    : XCAFDimTolObjects_DimensionObject(theObj)
{
  occ::handle<XCAFDimTolObjects_DimensionObjectEx> anEx = occ::down_cast<XCAFDimTolObjects_DimensionObjectEx>(theObj);
  if (!anEx.IsNull())
  {
    myPresentationType = anEx->myPresentationType;
  }
}

//=================================================================================================

occ::handle<XCAFDimTolObjects_DimensionObjectEx> XCAFDimTolObjects_DimensionObjectEx::Ensure(occ::handle<XCAFDimTolObjects_DimensionObject>& theObj)
{
  occ::handle<XCAFDimTolObjects_DimensionObjectEx> anEx = occ::down_cast<XCAFDimTolObjects_DimensionObjectEx>(theObj);
  if (anEx.IsNull())
  {
    anEx   = theObj.IsNull() ? new XCAFDimTolObjects_DimensionObjectEx() : new XCAFDimTolObjects_DimensionObjectEx(theObj);
    theObj = anEx;
  }
  return anEx;
}

//=================================================================================================

occ::handle<XCAFDimTolObjects_DimensionObjectEx> XCAFDimTolObjects_DimensionObjectEx::Of(const occ::handle<XCAFDimTolObjects_DimensionObject>& theObj)
{
  occ::handle<XCAFDimTolObjects_DimensionObjectEx> anEx = occ::down_cast<XCAFDimTolObjects_DimensionObjectEx>(theObj);
  if (anEx.IsNull())
  {
    static const occ::handle<XCAFDimTolObjects_DimensionObjectEx> aDefaults = new XCAFDimTolObjects_DimensionObjectEx();
    anEx = aDefaults;
  }
  return anEx;
}
