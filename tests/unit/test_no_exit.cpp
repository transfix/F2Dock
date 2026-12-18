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

// Bad input must not end the process.
//
// The engine and its filters used to call exit() on an unreadable file, a
// parameter file missing its keys or an allocation they could not carry on
// without -- 53 places across the library. For a command line that is merely
// blunt; for a library it means one bad job kills its host, which is why F3's
// in-process service and any embedding app could not use it. They throw now.
//
// A test can only show this by surviving it: if any of these cases still
// called exit(), the binary would leave without reporting, and the cases
// after it would never run.

#include <gtest/gtest.h>

#include "f2dock/Error.h"
#include "pseudoGsol.h"

#include <exception>
#include <string>

namespace {

// Not a path anything will create, so reading the parameters fails.
char kMissingParamFile[] = "f2dock-no-such-parameter-file-7e3a1c.txt";

TEST(NoExitInTheLibrary, AnUnreadableParameterFileThrows) {
  EXPECT_THROW({ pseudoGsol g(kMissingParamFile, 1); }, f2dock::error);
}

TEST(NoExitInTheLibrary, TheMessageTheCodeUsedToPrintTravelsWithTheThrow) {
  try {
    pseudoGsol g(kMissingParamFile, 1);
    FAIL() << "a missing parameter file should have thrown";
  } catch (const f2dock::error &e) {
    const std::string what = e.what();
    EXPECT_NE(what.find("pseudoGsol"), std::string::npos) << what;
    EXPECT_FALSE(what.empty());
  }
}

// A host that has never heard of F2Dock still catches it, because the
// exception derives from std::runtime_error.
TEST(NoExitInTheLibrary, ItIsAStdException) {
  EXPECT_THROW({ pseudoGsol g(kMissingParamFile, 1); }, std::exception);
}

// The whole point: the process is still here afterwards, repeatedly, so a bad
// job can be reported and the next one attempted.
TEST(NoExitInTheLibrary, TheProcessSurvivesOneBadJobAfterAnother) {
  for (int attempt = 0; attempt < 3; ++attempt) {
    EXPECT_THROW(
        { pseudoGsol g(kMissingParamFile, 1); }, f2dock::error)
        << "attempt " << attempt;
  }
  SUCCEED() << "three bad jobs, and the process is still running";
}

} // namespace

// fast-GB, fast-LJ and fast-hydro are globbed from *.cpp, so their bundled
// test programs' main()s sit inside those static libraries and resolve main
// ahead of GTest::gtest_main. Defining main here keeps the test's own entry
// point; see tests/unit/test_dock_context.cpp.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
