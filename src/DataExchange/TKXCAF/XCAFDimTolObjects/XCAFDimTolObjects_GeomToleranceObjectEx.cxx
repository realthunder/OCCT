// Copyright (c) 2026 the Thundereal fork of OCCT
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <XCAFDimTolObjects_GeomToleranceObjectEx.hxx>

IMPLEMENT_STANDARD_RTTIEXT(XCAFDimTolObjects_GeomToleranceObjectEx, XCAFDimTolObjects_GeomToleranceObject)

//=================================================================================================

XCAFDimTolObjects_GeomToleranceObjectEx::XCAFDimTolObjects_GeomToleranceObjectEx() = default;

//=================================================================================================

XCAFDimTolObjects_GeomToleranceObjectEx::XCAFDimTolObjects_GeomToleranceObjectEx(const occ::handle<XCAFDimTolObjects_GeomToleranceObject>& theObj)
    : XCAFDimTolObjects_GeomToleranceObject(theObj)
{
  occ::handle<XCAFDimTolObjects_GeomToleranceObjectEx> anEx = occ::down_cast<XCAFDimTolObjects_GeomToleranceObjectEx>(theObj);
  if (!anEx.IsNull())
  {
    myPresentationType = anEx->myPresentationType;
    myUnitBasis = anEx->myUnitBasis;
    myUnitSize = anEx->myUnitSize;
    mySecondUnitSize = anEx->mySecondUnitSize;
  }
}

//=================================================================================================

occ::handle<XCAFDimTolObjects_GeomToleranceObjectEx> XCAFDimTolObjects_GeomToleranceObjectEx::Ensure(occ::handle<XCAFDimTolObjects_GeomToleranceObject>& theObj)
{
  occ::handle<XCAFDimTolObjects_GeomToleranceObjectEx> anEx = occ::down_cast<XCAFDimTolObjects_GeomToleranceObjectEx>(theObj);
  if (anEx.IsNull())
  {
    anEx   = theObj.IsNull() ? new XCAFDimTolObjects_GeomToleranceObjectEx() : new XCAFDimTolObjects_GeomToleranceObjectEx(theObj);
    theObj = anEx;
  }
  return anEx;
}

//=================================================================================================

occ::handle<XCAFDimTolObjects_GeomToleranceObjectEx> XCAFDimTolObjects_GeomToleranceObjectEx::Of(const occ::handle<XCAFDimTolObjects_GeomToleranceObject>& theObj)
{
  occ::handle<XCAFDimTolObjects_GeomToleranceObjectEx> anEx = occ::down_cast<XCAFDimTolObjects_GeomToleranceObjectEx>(theObj);
  if (anEx.IsNull())
  {
    static const occ::handle<XCAFDimTolObjects_GeomToleranceObjectEx> aDefaults = new XCAFDimTolObjects_GeomToleranceObjectEx();
    anEx = aDefaults;
  }
  return anEx;
}
