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

#include <NCollection_IncAllocator.hxx>
#include <Standard.hxx>
#include <Standard_OutOfMemory.hxx>

#include <gtest/gtest.h>

#include <cstdint>
#include <cstring>

namespace
{
// more than any system gives, and more than an unsigned int tells
const size_t THE_TOO_MUCH = SIZE_MAX / 4 + 5;
} // namespace

// Memory that is not there is told by an exception, not by a null no caller
// looks for.
TEST(NCollection_IncAllocatorTest, NoMemory_Throws)
{
  EXPECT_THROW(Standard::AllocateOptimal(THE_TOO_MUCH), Standard_OutOfMemory);

  occ::handle<NCollection_IncAllocator> anAlloc = new NCollection_IncAllocator();
  EXPECT_THROW(anAlloc->Allocate(THE_TOO_MUCH), Standard_OutOfMemory);
}

// After that the allocator goes on, and what it gave before is as it was.
TEST(NCollection_IncAllocatorTest, NoMemory_AllocatorGoesOn)
{
  for (const bool isThreadSafe : {false, true})
  {
    occ::handle<NCollection_IncAllocator> anAlloc = new NCollection_IncAllocator();
    anAlloc->SetThreadSafe(isThreadSafe);
    char* aBefore = static_cast<char*>(anAlloc->Allocate(100));
    std::memset(aBefore, 'b', 100);
    EXPECT_THROW(anAlloc->Allocate(THE_TOO_MUCH), Standard_OutOfMemory);
    for (int i = 0; i < 1000; ++i)
    {
      char* anAfter = static_cast<char*>(anAlloc->Allocate(100));
      ASSERT_NE(anAfter, nullptr);
      std::memset(anAfter, 'a', 100);
    }
    EXPECT_EQ(aBefore[0], 'b');
    EXPECT_EQ(aBefore[99], 'b');
    anAlloc->Reset(false);
    EXPECT_NE(anAlloc->Allocate(100), nullptr);
  }
}

// The exception brings its message, which it keeps in itself.
TEST(NCollection_IncAllocatorTest, NoMemory_Message)
{
  try
  {
    Standard::AllocateOptimal(THE_TOO_MUCH);
    FAIL() << "no exception";
  }
  catch (const Standard_OutOfMemory& anExc)
  {
    EXPECT_GT(std::strlen(anExc.what()), 0u);
  }
}
