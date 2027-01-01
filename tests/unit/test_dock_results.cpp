/*
  Copyright 2026 The University of Texas at Austin

  This file is part of F2Dock.

  F2Dock is free software; you can redistribute it and/or
  modify it under the terms of the GNU Lesser General Public
  License version 2.1 as published by the Free Software Foundation.
*/

// The pose table as a function over cvc::mol::dock_pose (ROADMAP §3.2 F1,
// "results by value").
//
// These tests pin the bytes. The row used to be two hand-written fprintf calls
// buried in a 400-line function, and the integration goldens cover only one of
// its two layouts -- every golden in tests/integration/expected says
// "OUTPUT FORMAT: 32", so nothing end to end exercises the 29-column one.

#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

#include <cvc/mol/dock.h>
#include <gtest/gtest.h>

#include "f2dock/Results.h"

namespace {

// write_pose_row's output, as a string. It writes to a FILE *, so a temporary
// file is the only way to see its bytes -- which is also what the engine does.
std::string rowOf(const cvc::mol::dock_pose &pose, bool breakDownScores) {
  // Not std::tmpfile(): on Windows it wants to create its file in the drive's
  // root directory, which an unprivileged process cannot do, so it returns
  // null and every assertion below would fail for no reason of its own.
  //
  // The name carries the test's own, because gtest_discover_tests registers
  // each TEST as its own ctest entry and CI runs the unit lane with
  // --parallel 4 (.github/workflows/ci.yml): six of these TESTs write a row,
  // and one fixed name in the working directory means one of them reading the
  // bytes another just truncated. TempDir() for the same reason the sink's
  // test uses it -- the working directory is the source tree.
  const std::string path =
      std::string(testing::TempDir()) + "f2dock_row_" +
      testing::UnitTest::GetInstance()->current_test_info()->name() + ".tmp";
  std::FILE *fp = std::fopen(path.c_str(), "w+b");
  EXPECT_NE(fp, nullptr) << "cannot write " << path;
  if (fp == nullptr)
    return std::string();
  f2dock::write_pose_row(fp, pose, breakDownScores);
  std::fflush(fp);
  std::rewind(fp);
  std::string out;
  char buf[512];
  std::size_t got = 0;
  while ((got = std::fread(buf, 1, sizeof buf, fp)) > 0)
    out.append(buf, got);
  std::fclose(fp);
  std::remove(path.c_str());
  return out;
}

// The pose behind the first data row of tests/integration/expected/
// 1A2K_smoke_out.txt, field by field, as that file prints them. A value the
// table shows as -0.00000 was negative and rounded away, so it is -0.0 here.
cvc::mol::dock_pose goldenPose() {
  cvc::mol::dock_pose p;
  p.rank = 108;
  p.score = 1.00000;
  p.shape = 1.08846;
  p.ssr = 2.19812;
  p.ccr = 0.00000;
  p.scr = -0.0;
  p.ssi = 0.00000;
  p.cci = -0.0;
  p.sci = 0.71507;
  p.elec = -31.22886;
  p.hbond = 0.00000;
  p.hydrophobicity = 24.97139;
  p.simple_complementarity = 0.32742;
  p.vdw = -0.0;
  p.clashes = 0;
  p.pgsol = 1.20527;
  p.pgsolh = 71.03319;
  p.del_disp_e = 0.00000;
  p.transform = {-0.559, -0.347, -0.753, 152.599, 0.454,  0.632,
                 -0.628, 11.101, 0.693,  -0.693,  -0.196, 86.553};
  p.conformation = 0;
  p.rmsd = 34.30;
  return p;
}

// The row split on whitespace: one entry per column, in the file's order.
std::vector<std::string> fieldsOf(const cvc::mol::dock_pose &pose,
                                  bool breakDownScores) {
  const std::string row = rowOf(pose, breakDownScores);
  std::vector<std::string> out;
  for (std::size_t i = 0; i < row.size();) {
    while (i < row.size() && std::isspace(static_cast<unsigned char>(row[i])))
      i++;
    const std::size_t start = i;
    while (i < row.size() && !std::isspace(static_cast<unsigned char>(row[i])))
      i++;
    if (i > start)
      out.push_back(row.substr(start, i - start));
  }
  return out;
}

// The golden pose's twelve transform values, as the row prints them, in index
// order.
std::vector<std::string> transformFields() {
  return {"-0.559", "-0.347", "-0.753", "152.599", "0.454",  "0.632",
          "-0.628", "11.101", "0.693",  "-0.693",  "-0.196", "86.553"};
}

// That row, byte for byte, as the engine wrote it before the poses became
// data: the first non-comment line of 1A2K_smoke_out.txt.
const char *kGoldenRow =
    "   108          1.00000          1.08846          2.19812          0.0"
    "0000         -0.00000          0.00000         -0.00000          0.715"
    "07            -31.22886              0.00000             24.97139     "
    "         0.32742         -0.00000          0              1.20527     "
    "        71.03319              0.00000    -0.559    -0.347    -0.753   "
    "152.599     0.454     0.632    -0.628    11.101     0.693    -0.693   "
    " -0.196    86.553  0     34.30";

} // namespace

// The 32-column layout against bytes the engine itself produced.
TEST(DockResults, TheBreakdownRowMatchesTheGolden) {
  const std::string row = rowOf(goldenPose(), true);
  ASSERT_FALSE(row.empty());
  // The row opens with the newline that separates it from the one before.
  ASSERT_EQ(row[0], '\n');
  EXPECT_EQ(row.substr(1), std::string(kGoldenRow));
}

// Every column of the 32-column layout, by position and by value. A field
// count alone passes with two columns swapped.
TEST(DockResults, TheBreakdownRowIsEveryColumnInOrder) {
  const std::vector<std::string> f = fieldsOf(goldenPose(), true);
  std::vector<std::string> want = {
      "108",     "1.00000",  "1.08846", "2.19812",   "0.00000",  "-0.00000",
      "0.00000", "-0.00000", "0.71507", "-31.22886", "0.00000",  "24.97139",
      "0.32742", "-0.00000", "0",       "1.20527",   "71.03319", "0.00000"};
  const std::vector<std::string> xf = transformFields();
  want.insert(want.end(), xf.begin(), xf.end());
  want.push_back("0");
  want.push_back("34.30");
  ASSERT_EQ(want.size(), 32u);
  ASSERT_EQ(f.size(), 32u);
  for (std::size_t i = 0; i < want.size(); i++)
    EXPECT_EQ(f[i], want[i]) << "column " << (i + 1);
}

// And every column of the 29-column layout, which no golden covers: three
// component columns, then elec, with no imaginary column between them.
TEST(DockResults, ThePlainRowIsEveryColumnInOrder) {
  const std::vector<std::string> f = fieldsOf(goldenPose(), false);
  std::vector<std::string> want = {
      "108",      "1.00000",   "1.08846", "2.19812",  "0.00000",
      "-0.00000", "-31.22886", "0.00000", "24.97139", "0.32742",
      "-0.00000", "0",         "1.20527", "71.03319", "0.00000"};
  const std::vector<std::string> xf = transformFields();
  want.insert(want.end(), xf.begin(), xf.end());
  want.push_back("0");
  want.push_back("34.30");
  ASSERT_EQ(want.size(), 29u);
  ASSERT_EQ(f.size(), 29u);
  for (std::size_t i = 0; i < want.size(); i++)
    EXPECT_EQ(f[i], want[i]) << "column " << (i + 1);
}

// The 29-column row's widths, whole: the format is written out here a second
// time, away from the implementation, so an edit to either shows up. The
// 32-column row's widths are pinned by the golden above; this layout has no
// golden to pin it.
TEST(DockResults, ThePlainRowKeepsTheLegacyWidths) {
  const cvc::mol::dock_pose p = goldenPose();
  std::string expected(1024, '\0');
  int used =
      std::snprintf(expected.data(), expected.size(),
                    "\n%6d %16.5lf %16.5lf %16.5lf %16.5lf %16.5lf %20.5lf "
                    "%20.5lf %20.5lf %20.5lf %16.5lf %10d %20.5lf %20.5lf "
                    "%20.5lf ",
                    p.rank, p.score, p.shape, p.ssr, p.ccr, p.scr, p.elec,
                    p.hbond, p.hydrophobicity, p.simple_complementarity, p.vdw,
                    p.clashes, p.pgsol, p.pgsolh, p.del_disp_e);
  ASSERT_GT(used, 0);
  expected.resize(static_cast<std::size_t>(used));
  for (std::size_t i = 0; i < 12; i++) {
    char one[32];
    std::snprintf(one, sizeof one, "%9.3f ", p.transform[i]);
    expected += one;
  }
  char tail[32];
  std::snprintf(tail, sizeof tail, "%2d %9.2f", p.conformation, p.rmsd);
  expected += tail;

  EXPECT_EQ(rowOf(p, false), expected);
}

// Which dock_pose member each of the plain layout's score columns carries.
// Values that cannot be confused with one another, so a swap shows up.
//
// Worth knowing when reading a 29-column run: the engine puts the TOTAL
// imaginary value in `scr`, which cvc::mol::dock_pose documents as "skin-core,
// real". The struct is faithful to the file, which has always printed it that
// way (src/f2dock/Docking.cpp, printIntermediateStats), and cvc/mol/dock_io.h
// maps columns by their COLNAME lines, which name this one scr -- so reading
// the file back gives that same member. Correcting libcvc's side belongs with
// the rest of the cvc::dock work, not here.
TEST(DockResults, ThePlainRowsScoreColumnsAreScoreShapeSsrCcrScr) {
  cvc::mol::dock_pose p = goldenPose();
  p.score = 11.0;
  p.shape = 22.0;
  p.ssr = 33.0;
  p.ccr = 44.0;
  p.scr = 55.0;
  p.ssi = 66.0;
  p.cci = 77.0;
  p.sci = 88.0;
  p.elec = 99.0;

  const std::vector<std::string> f = fieldsOf(p, false);
  ASSERT_EQ(f.size(), 29u);
  EXPECT_EQ(f[1], "11.00000") << "score";
  EXPECT_EQ(f[2], "22.00000") << "shape";
  EXPECT_EQ(f[3], "33.00000") << "ssr";
  EXPECT_EQ(f[4], "44.00000") << "ccr";
  EXPECT_EQ(f[5], "55.00000") << "scr";
  // elec comes straight after, so no imaginary component is in this layout.
  EXPECT_EQ(f[6], "99.00000") << "elec";

  // The breakdown layout carries all eight, each in its own column.
  const std::vector<std::string> b = fieldsOf(p, true);
  ASSERT_EQ(b.size(), 32u);
  EXPECT_EQ(b[5], "55.00000") << "scr";
  EXPECT_EQ(b[6], "66.00000") << "ssi";
  EXPECT_EQ(b[7], "77.00000") << "cci";
  EXPECT_EQ(b[8], "88.00000") << "sci";
  EXPECT_EQ(b[9], "99.00000") << "elec";
}

// mat1 .. mat12, row major: each row of the rotation followed by that row's
// translation. A transposed writer prints the same twelve numbers, so it is
// the order that has to be pinned, in both layouts.
TEST(DockResults, TheTransformIsWrittenRowMajor) {
  cvc::mol::dock_pose p = goldenPose();
  for (std::size_t i = 0; i < 12; i++)
    p.transform[i] = static_cast<double>(i) + 0.5;

  for (bool breakDown : {false, true}) {
    const std::vector<std::string> f = fieldsOf(p, breakDown);
    ASSERT_EQ(f.size(), breakDown ? 32u : 29u);
    const std::size_t first = breakDown ? 18u : 15u;
    for (std::size_t i = 0; i < 12; i++) {
      char want[32];
      std::snprintf(want, sizeof want, "%.3f", static_cast<double>(i) + 0.5);
      EXPECT_EQ(f[first + i], std::string(want))
          << "transform[" << i << "] in the " << (breakDown ? 32 : 29)
          << "-column layout";
    }
  }
}

// libcvc's own defaults, which this code leans on: a pose nobody filled says
// so rather than reading as a run that scored zero. This exercises no F2Dock
// code -- it pins the contract the engine relies on wherever it fills only
// part of a pose, as it does on the 29-column path.
TEST(DockResults, LibcvcLeavesAnUntouchedPoseNotZero) {
  const cvc::mol::dock_pose p;
  EXPECT_TRUE(std::isnan(p.score));
  EXPECT_TRUE(std::isnan(p.rmsd));
  EXPECT_EQ(p.clashes, -1);
  EXPECT_EQ(p.new_rank, -1);
  // The transform defaults to the identity with no translation.
  EXPECT_EQ(p.transform[0], 1.0);
  EXPECT_EQ(p.transform[3], 0.0);
  EXPECT_EQ(p.rotation(1, 1), 1.0);
  EXPECT_EQ(p.translation()[2], 0.0);
}

// The run's own numbers have the same habit: a count the file does not carry
// is -1, a number NaN, so "not measured" is never read as zero.
TEST(DockResults, LibcvcLeavesUntouchedStatisticsNotZero) {
  const cvc::mol::dock_statistics s;
  EXPECT_EQ(s.peaks, -1);
  EXPECT_EQ(s.rotations, -1);
  EXPECT_TRUE(std::isnan(s.score_scale));
  EXPECT_TRUE(std::isnan(s.best_rmsd));
  EXPECT_EQ(s.hits_in_range[0], -1);
  EXPECT_TRUE(s.centers.empty());
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
