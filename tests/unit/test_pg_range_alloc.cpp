/*
  Copyright 2026 The University of Texas at Austin

        Advisor: Chandrajit Bajaj <bajaj@cs.utexas.edu>

  This file is part of F2Dock.

  F2Dock is free software; you can redistribute it and/or
  modify it under the terms of the GNU Lesser General Public
  License version 2.1 as published by the Free Software Foundation.

  F2Dock is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
  Lesser General Public License for more details.

  You should have received a copy of the GNU Lesser General Public
  License along with this library; if not, write to the Free Software
  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301 USA
*/

// PG-range's allocation paths, which #46 did not reach.
//
// alloc_dict() ended the process with exit(0) when a calloc failed -- status
// zero, so a host would have exited reporting success on an allocation
// failure. It throws now, like the other 53. The dict's own calloc was
// unchecked as well, so a failure there dereferenced null three lines on.
//
// This is reached in an ordinary run, not only through the public header:
// IntegerRange's default constructor calls construct_dict(1024), which returns
// alloc_dict, and pseudoGsol builds a PG for each molecule.
//
// The failure paths themselves need a calloc that fails on demand, which this
// tree has no way to arrange; what is covered here is that the success path
// still builds a usable object after the frees and the null check went in.

#include <gtest/gtest.h>

#include "PG-range/1D-IntegerRange.h"

namespace {

TEST(PgRangeAllocation, ADefaultIntegerRangeIsUsable) {
  IntegerRange<int> range;
  EXPECT_EQ(range.getn(), 0);
}

TEST(PgRangeAllocation, KeysGoIntoTheCuckooHash) {
  IntegerRange<int> range;
  range.insert(17, 1);
  range.insert(4096, 2);
  range.insert(33, 3);
  EXPECT_EQ(range.getn(), 3);
}

// Each one allocates its own tables, so a second does not disturb the first.
TEST(PgRangeAllocation, TwoRangesDoNotShareTables) {
  IntegerRange<int> first;
  IntegerRange<int> second;
  first.insert(5, 1);
  EXPECT_EQ(first.getn(), 1);
  EXPECT_EQ(second.getn(), 0);
}

} // namespace

// fast-GB, fast-LJ and fast-hydro carry their bundled test programs' main()s
// inside those static libraries; see tests/unit/test_dock_context.cpp.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
