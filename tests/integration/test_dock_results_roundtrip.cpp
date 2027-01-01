/*
  Copyright 2026 The University of Texas at Austin

  This file is part of F2Dock.

  F2Dock is free software; you can redistribute it and/or
  modify it under the terms of the GNU Lesser General Public
  License version 2.1 as published by the Free Software Foundation.
*/

// The collecting path, run (ROADMAP §3.2 F1, "results by value").
//
// tests/unit/test_dock_results.cpp pins the bytes of a row; this runs a real
// docking case in process with DOCK_CONTEXT::collectResults set and checks
// that what the engine collected says the same thing as the .out file it wrote
// beside it, read back with cvc::mol::read_dock_results.
//
// One docking run per process. dock() allocates FFTW plans and the engine
// keeps file-scope state, so running it twice in one executable is not
// something this tree has ever done; each TEST below is its own ctest entry,
// which gtest_discover_tests runs as its own process, so the question does not
// arise. That is why these are separate TESTs rather than one with a loop.
//
// This lives with the integration cases, not the unit tests, because it docks
// two real molecules: it takes minutes, and it is built only with
// -DF2DOCK_BUILD_INTEGRATION_TESTS=ON, as the four CI lanes that run the
// golden cases do.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <regex>
#include <string>
#include <vector>

#include <cvc/mol/dock.h>
#include <cvc/mol/dock_io.h>
#include <gtest/gtest.h>

#include "f2dock/Docking.h"

// Defined in src/f2dock/F2Dock.cpp with external linkage and declared in no
// header: the parameter-file path the command line takes, which a host has to
// reproduce to build a PARAMS_IN from an .inp. Declared here rather than
// included, so that this test exercises the same entry points the CLI does.
bool getComplexType(PARAMS_IN *p, char *paramFile);
bool setParamFromFile(PARAMS_IN *p, char *paramFile);

namespace {

// Where the row's printed precision puts the limit on agreement. The table
// writes the scores with %.5lf, the transform with %.3f and the RMSD with
// %.2f, so a value read back out of it can differ from the one the engine
// collected by up to half of the last printed digit.
constexpr double kScoreTol = 1e-5;
constexpr double kTransformTol = 1e-3;
constexpr double kRmsdTol = 1e-2;

// A value the file does not carry: cvc::mol::dock_results says NaN for a
// number and -1 for a count.
bool absent(double v) { return std::isnan(v); }
bool absent(int v) { return v == -1; }

void expectNear(const char *what, int rank, double collected, double fromFile,
                double tol) {
  if (absent(fromFile))
    return; // the file does not carry it; nothing to compare
  EXPECT_NEAR(collected, fromFile, tol)
      << what << " of the pose at rank " << rank;
}

// The case's own .inp with two lines rewritten, as the golden cases' runner
// does it (tests/integration/RunAndCompareF2Dock.cmake): the table goes beside
// the build rather than over the baseline, and numThreads is whatever this run
// wants.
//
// Rewriting the file rather than setting the fields afterwards is not
// fussiness. The engine is not the only thing that reads numThreads: every
// filter re-parses the parameter file itself and sizes its per-thread arrays
// from what it finds there. fastLJ is built as new fastLJ(pr->paramFile) with
// no thread count at all (src/f2dock/Docking.cpp), reads numThreads out of
// that file (src/fast-LJ/fastLJ.cpp) and allocates numThreads * nMovingAtoms
// atoms from it, so setting pr->numThreads afterwards starts four workers
// against arrays built for one and the run dies after they join.
//
// The scratch .inp is named after the output it points at, because each TEST
// here is its own ctest entry: two of them sharing one scratch file would have
// one run docking with the other's outFile.
std::string inpFor(const std::string &tmpl, const std::string &out,
                   int threads) {
  std::ifstream in(tmpl, std::ios::binary);
  EXPECT_TRUE(in.good()) << "cannot read " << tmpl;
  std::string text((std::istreambuf_iterator<char>(in)),
                   std::istreambuf_iterator<char>());
  // icase because the engine matches the key with strcasecmp
  // (src/f2dock/F2Dock.cpp): a template spelling it outfile parses there and
  // would not be rewritten by a case-sensitive pattern here.
  text = std::regex_replace(
      text, std::regex("outFile[ \t]+[^\r\n]+", std::regex::icase),
      "outFile " + out);
  text = std::regex_replace(text, std::regex("numThreads[ \t]+[0-9]+"),
                            "numThreads " + std::to_string(threads));

  // The template's outFile points AT the committed baseline, so a substitution
  // that silently matched nothing would have this run write over the very file
  // it then compares itself against -- and pass. Returning empty here stops
  // runCase before it docks: an EXPECT would report the miss and let the run
  // destroy the baseline anyway.
  if (text.find("outFile " + out) == std::string::npos) {
    ADD_FAILURE() << "the outFile line was not rewritten in " << tmpl
                  << "; refusing to run, since the template points at the "
                     "committed baseline";
    return std::string();
  }

  std::string path = out;
  const std::size_t tail = path.rfind("_out.txt");
  if (tail != std::string::npos)
    path.erase(tail);
  path += ".inp";
  std::ofstream o(path, std::ios::binary);
  o << text;
  o.close();
  EXPECT_TRUE(o.good()) << "could not write the scratch parameter file "
                        << path;
  return path;
}

// Build the job the command line would build from that .inp, and run it.
cvc::mol::dock_results *runCase(PARAMS_IN *pr, const std::string &tmpl,
                                const std::string &out, int threads,
                                bool collect) {
  const std::string inp = inpFor(tmpl, out, threads);
  if (inp.empty())
    return nullptr; // inpFor said why, and nothing here may run the docking
  std::vector<char> inpBuf(inp.begin(), inp.end());
  inpBuf.push_back('\0');

  // The CLI's own order: the complex type, then the defaults, then the
  // complex-type presets, then the parameter file over the top of them
  // (src/f2dock/F2Dock.cpp, f2dockMain).
  getComplexType(pr, inpBuf.data());
  f2dock::set_default_params(pr);
  f2dock::apply_complex_type_presets(pr);
  if (!setParamFromFile(pr, inpBuf.data())) {
    ADD_FAILURE() << "could not read the parameter file " << inp;
    return nullptr;
  }
  EXPECT_EQ(pr->numThreads, threads) << "the .inp's numThreads did not take";

  pr->ctx.collectResults = collect;

  // Remove last run's table, so a run that writes nothing fails instead of
  // passing on a stale file left in a reused build tree. The sibling runner
  // does the same, for the same reason (RunAndCompareF2Dock.cmake:58-60).
  std::remove(out.c_str());

  const int rc = dock(pr);
  EXPECT_EQ(rc, 0) << "dock() failed";
  return pr->ctx.results.get();
}

// The run's own table, read back as data.
cvc::mol::dock_results readBack(const std::string &path) {
  std::ifstream in(path, std::ios::binary);
  EXPECT_TRUE(in.good()) << "the run wrote no " << path
                         << "; runCase removed any earlier copy, so this is "
                            "the run writing nothing, not a stale file";
  return cvc::mol::read_dock_results(in, path);
}

// Two readings of the same pose, field by field. absTol + relTol * |value| is
// the bound for the score columns; rmsdFloor and kTransformTol are floors
// under that bound for rmsd and the transform, whose printed precision is
// coarser than the scores'. Every caller has a file in the chain, so none can
// ask for more than the text carries.
void expectSamePose(const cvc::mol::dock_pose &c, const cvc::mol::dock_pose &f,
                    double absTol, double relTol, double rmsdFloor) {
  const auto close = [&](const char *what, double a, double b) {
    expectNear(what, c.rank, a, b, absTol + relTol * std::fabs(b));
  };
  close("score", c.score, f.score);
  close("shape", c.shape, f.shape);
  close("ssr", c.ssr, f.ssr);
  close("ccr", c.ccr, f.ccr);
  close("scr", c.scr, f.scr);
  close("ssi", c.ssi, f.ssi);
  close("cci", c.cci, f.cci);
  close("sci", c.sci, f.sci);
  close("elec", c.elec, f.elec);
  close("hbond", c.hbond, f.hbond);
  close("hydrophobicity", c.hydrophobicity, f.hydrophobicity);
  close("simple_complementarity", c.simple_complementarity,
        f.simple_complementarity);
  close("vdw", c.vdw, f.vdw);
  close("pgsol", c.pgsol, f.pgsol);
  close("pgsolh", c.pgsolh, f.pgsolh);
  close("del_disp_e", c.del_disp_e, f.del_disp_e);
  expectNear("rmsd", c.rank, c.rmsd, f.rmsd,
             std::max(rmsdFloor, absTol + relTol * std::fabs(f.rmsd)));
  if (!absent(f.clashes))
    EXPECT_EQ(c.clashes, f.clashes) << "clashes at rank " << c.rank;
  EXPECT_EQ(c.conformation, f.conformation)
      << "conformation at rank " << c.rank;
  for (std::size_t k = 0; k < 12; k++)
    expectNear(
        "a transform entry", c.rank, c.transform[k], f.transform[k],
        std::max(kTransformTol, absTol + relTol * std::fabs(f.transform[k])));
}

// What the engine collected and what its file says, pose for pose.
void expectSameResults(const cvc::mol::dock_results &collected,
                       const cvc::mol::dock_results &fromFile) {
  ASSERT_FALSE(fromFile.poses.empty())
      << "the file carries no poses, so there is nothing to compare";
  ASSERT_EQ(collected.poses.size(), fromFile.poses.size());

  for (std::size_t i = 0; i < collected.poses.size(); i++) {
    const cvc::mol::dock_pose &c = collected.poses[i];
    const cvc::mol::dock_pose &f = fromFile.poses[i];
    // Best first, in both: the file writes the table worst first, so this is
    // also the check that the collected poses were reversed.
    ASSERT_EQ(c.rank, f.rank) << "the pose at index " << i;
    if (i > 0)
      EXPECT_GT(c.rank, collected.poses[i - 1].rank) << "ranks ascend";

    expectSamePose(c, f, kScoreTol, 0.0, kRmsdTol);
  }

  // What is NOT compared, and why: the file's header and footer carry the
  // input parameter block, the second protein's centers, and the computation
  // and total times, which this writer never sees and the collecting path
  // leaves empty (inc/f2dock/Results.h). The reader fills them from the text,
  // so comparing them would fail on a difference that is the caller's to
  // close, not a defect in what was collected. rotation_share is left out for
  // a different reason: the file prints inf where the struct keeps NaN when
  // numberOfRotations is zero, which is the file's own mangling.
  const cvc::mol::dock_statistics &cs = collected.statistics;
  const cvc::mol::dock_statistics &fs = fromFile.statistics;
  EXPECT_EQ(cs.columns, fs.columns);
  EXPECT_EQ(collected.reranked, fromFile.reranked);
  if (!absent(fs.peaks))
    EXPECT_EQ(cs.peaks, fs.peaks);
  if (!absent(fs.rotations))
    EXPECT_EQ(cs.rotations, fs.rotations);
  if (!absent(fs.good_peaks))
    EXPECT_EQ(cs.good_peaks, fs.good_peaks);
  if (!absent(fs.highest_good_rank))
    EXPECT_EQ(cs.highest_good_rank, fs.highest_good_rank);
  if (!absent(fs.best_rank))
    EXPECT_EQ(cs.best_rank, fs.best_rank);
  // 6 fixed decimals in the file, on a value of magnitude 1e8, so the text
  // itself cannot place it closer than 5e-7 -- and one double ulp up there is
  // already ~1.5e-8. 1e-9 passed only because this case's factor happens to
  // round-trip exactly.
  expectNear("score_scale", 0, cs.score_scale, fs.score_scale, 5e-7);
  expectNear("grid_spacing", 0, cs.grid_spacing, fs.grid_spacing, 1e-6);
  expectNear("best_rmsd", 0, cs.best_rmsd, fs.best_rmsd, kRmsdTol);
  expectNear("best_score", 0, cs.best_score, fs.best_score, kScoreTol);
  // An integer in the text (printIntermediateStats takes int rmsdGood and the
  // footer prints it with {}), so it round-trips exactly.
  expectNear("good_rmsd_cutoff", 0, cs.good_rmsd_cutoff, fs.good_rmsd_cutoff,
             1e-9);
  for (std::size_t k = 0; k < 6; k++)
    if (!absent(fs.hits_in_range[k]))
      EXPECT_EQ(cs.hits_in_range[k], fs.hits_in_range[k])
          << "hits_in_range[" << k << "]";
}

// The table this run wrote against the baseline the golden case compares,
// every column of every row, to the tolerance that case uses
// (tests/integration/CMakeLists.txt: ABS_TOL 1e-3, REL_TOL 1e-5) -- the same
// columns compare_f2dock_outputs.py compares. Collecting must not move the
// table, and comparing only the score would not notice if it had: the file is
// written from the very struct this test collects, so a wrong pose-to-column
// mapping corrupts both identically and only the baseline can catch it.
void expectRowsMatchTheGolden(const std::string &produced,
                              const std::string &golden) {
  const cvc::mol::dock_results mine = readBack(produced);
  const cvc::mol::dock_results base = readBack(golden);
  ASSERT_FALSE(base.poses.empty()) << "could not read the baseline " << golden;
  ASSERT_EQ(mine.poses.size(), base.poses.size())
      << "the run wrote a different number of poses than the baseline";
  for (std::size_t i = 0; i < base.poses.size(); i++) {
    ASSERT_EQ(mine.poses[i].rank, base.poses[i].rank) << "at index " << i;
    expectSamePose(mine.poses[i], base.poses[i], 1e-3, 1e-5, 0.0);
  }
}

std::string outPath(const char *tag) {
  return std::string(F2DOCK_TEST_BINARY_DIR) + "/roundtrip_" + tag + "_out.txt";
}

} // namespace

// One thread, which is what every baseline was recorded on.
TEST(DockResultsRoundTrip, WhatWasCollectedIsWhatTheFileSaysOnOneThread) {
  PARAMS_IN pr;
  const std::string out = outPath("t1");
  const cvc::mol::dock_results *collected =
      runCase(&pr, F2DOCK_TEST_INPUT, out, 1, true);
  ASSERT_NE(collected, nullptr) << "the job asked for results and got none";
  expectSameResults(*collected, readBack(out));
  expectRowsMatchTheGolden(out, F2DOCK_TEST_GOLDEN);
}

// Four threads: every worker keeps its own top values and they are merged
// before the table is written, so the collected poses have to survive that.
TEST(DockResultsRoundTrip, WhatWasCollectedIsWhatTheFileSaysOnFourThreads) {
  PARAMS_IN pr;
  const std::string out = outPath("t4");
  const cvc::mol::dock_results *collected =
      runCase(&pr, F2DOCK_TEST_INPUT, out, 4, true);
  ASSERT_NE(collected, nullptr) << "the job asked for results and got none";
  expectSameResults(*collected, readBack(out));
  expectRowsMatchTheGolden(out, F2DOCK_TEST_GOLDEN);
}

// The same four-thread run with collecting off. Paired with the test above it
// says whether a four-thread failure is the collecting or the engine: this one
// runs the identical code path except for the flag.
// And a job that did not ask pays for nothing: the table is written as always
// and no pose is kept. One thread is enough for this one. The four-thread
// collected case above already writes the baseline's table from the library on
// four threads, and integration_1ACB_threads already runs the command line
// there, so a fourth docking for the uncollected four-thread table would cost
// about two minutes on the longest lane to re-test the crossing of two things
// each already covered.
TEST(DockResultsRoundTrip, NothingIsCollectedWhenTheJobDoesNotAskForIt) {
  PARAMS_IN pr;
  const std::string out = outPath("off");
  const cvc::mol::dock_results *collected =
      runCase(&pr, F2DOCK_TEST_INPUT, out, 1, false);
  EXPECT_EQ(collected, nullptr) << "results were collected unasked";
  EXPECT_EQ(pr.ctx.results, nullptr);
  // The run still wrote its table, and it is still the baseline's.
  expectRowsMatchTheGolden(out, F2DOCK_TEST_GOLDEN);
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
