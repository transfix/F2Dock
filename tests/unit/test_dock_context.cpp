// Two docking jobs in one process must not share state.
//
// Everything exercised here was a file-scope global or a function-local
// static in Docking.cpp, so a second job in the same process inherited the
// first one's rotation cursor and the first one's cutoff adaptation. The
// executable runs one job per process and never noticed; F1 runs the engine
// as a library, where it would.

#include <vector>

#include <gtest/gtest.h>

#include "f2dock/Docking.h"

// Docking.cpp defines these without declaring them in the header. They have
// external linkage, so the test declares what it calls.
int nextRotation(PARAMS *pr);
void initRotationServer(PARAMS_IN *pri, int numRot, int numThreads);
bool updatePseudoGsolCutoff(PARAMS_IN *pr, double pseudoGsol);

namespace {

// The cutoff state initPseudoGsolFilter() sets up, without the grids and
// allocations the rest of that function does.
void initCutoff(PARAMS_IN *job) {
  pthread_mutex_init(&(job->ctx.pseudoGsolLock), NULL);
  job->ctx.cutoffAttempts = 0;
  job->ctx.cutoffSum = 0;
  job->ctx.cutoffMaxAttempts = 0;
  job->pseudoGsolCutoff = 1.0;
  job->hydroRatioTolerance = 1000.0;
}

// Feed one job a sequence and record the cutoff after each value.
std::vector<double> cutoffTrace(PARAMS_IN *job,
                                const std::vector<double> &feed) {
  std::vector<double> trace;
  for (double v : feed) {
    updatePseudoGsolCutoff(job, v);
    trace.push_back(job->pseudoGsolCutoff);
  }
  return trace;
}

} // namespace

// The rotation cursor belongs to the job, so two jobs hand out their own
// rotations and stop at their own ends.
TEST(DockContext, RotationCursorIsPerJob) {
  PARAMS_IN a{}, b{};
  a.pruneAngle = 0;
  b.pruneAngle = 0;
  initRotationServer(&a, 3, 1);
  initRotationServer(&b, 2, 1);

  PARAMS pa{}, pb{};
  pa.pri = &a;
  pb.pri = &b;

  EXPECT_EQ(nextRotation(&pa), 0);
  EXPECT_EQ(nextRotation(&pb), 0);
  EXPECT_EQ(nextRotation(&pa), 1);
  EXPECT_EQ(nextRotation(&pb), 1);
  EXPECT_EQ(nextRotation(&pa), 2);

  // b asked for two rotations and has handed out two.
  EXPECT_EQ(nextRotation(&pb), -1);
  EXPECT_EQ(nextRotation(&pa), -1);

  EXPECT_EQ(a.ctx.processedRotations, 3);
  EXPECT_EQ(b.ctx.processedRotations, 2);
  EXPECT_EQ(a.ctx.maxRotation, 3);
  EXPECT_EQ(b.ctx.maxRotation, 2);
}

// The adaptive cutoff starts from scratch for every job. cutoffMaxAttempts
// used to be static and only ever grew, so the same input gave a different
// cutoff depending on how much docking the process had already done.
TEST(DockContext, CutoffAdaptationDoesNotCarryBetweenJobs) {
  const std::vector<double> feed = {10.0, 20.0, 30.0, 40.0, 50.0,
                                    60.0, 70.0, 80.0, 90.0, 100.0};

  PARAMS_IN first{};
  initCutoff(&first);
  const std::vector<double> firstTrace = cutoffTrace(&first, feed);

  // It did adapt, or the test proves nothing.
  EXPECT_NE(firstTrace.front(), firstTrace.back());

  PARAMS_IN second{};
  initCutoff(&second);
  EXPECT_EQ(cutoffTrace(&second, feed), firstTrace);

  // And still after a long run in the same process: a job that had pushed
  // cutoffMaxAttempts far up used to leave the next one adapting at its rate.
  PARAMS_IN long_run{};
  initCutoff(&long_run);
  std::vector<double> many;
  for (int i = 0; i < 200; i++)
    many.push_back(10.0 + i);
  cutoffTrace(&long_run, many);

  PARAMS_IN third{};
  initCutoff(&third);
  EXPECT_EQ(cutoffTrace(&third, feed), firstTrace);

  // The test is sensitive to what was fixed: carry the accumulators over, as
  // the statics did, and the same feed gives a different cutoff. Without this
  // the EXPECT_EQs above would pass even if nothing had moved per-job.
  PARAMS_IN carried{};
  initCutoff(&carried);
  cutoffTrace(&carried, many);
  pthread_mutex_init(&(carried.ctx.pseudoGsolLock), NULL);
  carried.pseudoGsolCutoff = 1.0;
  carried.hydroRatioTolerance = 1000.0;
  EXPECT_NE(cutoffTrace(&carried, feed), firstTrace);
}
// fast-GB and fast-LJ are globbed from *.cpp, so GpolTest.obj and LJTest.obj
// -- bundled test programs, each with its own main() -- sit inside those
// static libraries. They come before GTest::gtest_main on the link line, so
// the linker resolves main() from one of them and the test binary runs
// F2Dock's argument parser instead of the tests. Defining main() here means
// no library main is ever pulled in. F1 should keep stray mains out of
// libf2dock when it extracts the engine.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
