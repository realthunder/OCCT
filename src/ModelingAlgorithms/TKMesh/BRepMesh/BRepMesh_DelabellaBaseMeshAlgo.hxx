// Created on: 2019-07-05
// Copyright (c) 2019 OPEN CASCADE SAS
// Created by: Oleg AGASHIN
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

#ifndef _BRepMesh_DelabellaBaseMeshAlgo_HeaderFile
#define _BRepMesh_DelabellaBaseMeshAlgo_HeaderFile

#include <BRepMesh_CustomBaseMeshAlgo.hxx>

//! Class provides base functionality to build face triangulation using Delabella project.
//! Performs generation of mesh using raw data from model.
class BRepMesh_DelabellaBaseMeshAlgo : public BRepMesh_CustomBaseMeshAlgo
{
public:
  //! Constructor.
  Standard_EXPORT BRepMesh_DelabellaBaseMeshAlgo();

  //! Destructor.
  Standard_EXPORT ~BRepMesh_DelabellaBaseMeshAlgo() override;

  DEFINE_STANDARD_RTTIEXT(BRepMesh_DelabellaBaseMeshAlgo, BRepMesh_CustomBaseMeshAlgo)

protected:
  //! Builds base triangulation using Delabella project.
  Standard_EXPORT void buildBaseTriangulation() override;
};

//! Whether Delabella builds its hull by exact signs, so that a triangulation of
//! points evenly spaced on circles -- a plate of holes -- is one: 1, or 0 where
//! this build's floating point does not allow it (Delabella then makes none).
//! A C function, looked up by name by a caller that has to run with an OCCT
//! without it too, whose Delabella fills holes, or ends the program, where
//! long double is no more than double.
extern "C" Standard_EXPORT int BRepMesh_Delabella_ExactSigns();

#endif
