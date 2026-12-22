// A filter's messages reach the host that asked for them.
//
// Before this, every filter wrote its errors straight to std::cerr through a
// printError of its own or the free one in utils, so a host embedding the
// engine could not collect them: it had to capture the process's stderr, and
// could not tell one job's output from another's. Each filter now carries a
// message_sink, handed to it by the job that built it.
//
// The progress cases below cover the second half of that: the filters' own
// printf calls, which were the bulk of what they wrote and went to stdout
// with no way to collect them either.
//
// This file has its own main(). fast-clash and fast-resCont are globbed from
// *.cpp, so a bundled test program's main() would otherwise resolve ahead of
// GTest::gtest_main and the cases would never run.

#include <gtest/gtest.h>

#include "f2dock/Messages.h"
#include "fast-clash/clashFilter.h"
#include "fast-resCont/resContFilter.h"

#include <string>
#include <vector>

namespace {

// x, y, z, q, r per atom, which is the layout the filters unpack.
std::vector<double> twoAtoms() {
  return {0.0, 0.0, 0.0, 0.0, 1.0, 3.0, 0.0, 0.0, 0.0, 1.0};
}

class recording_sink : public f2dock::message_sink {
public:
  void message(f2dock::severity level, std::string_view text) override {
    levels.push_back(level);
    texts.emplace_back(text);
  }

  std::vector<f2dock::severity> levels;
  std::vector<std::string> texts;
};

} // namespace

TEST(FilterSink, AClashFilterErrorReachesTheHost) {
  auto atoms = twoAtoms();
  clashFilter f(2, atoms.data(), 2, atoms.data(), false);
  recording_sink sink;
  f.setSink(&sink);

  // A negative clash factor is refused, and says so.
  EXPECT_FALSE(f.setProximityFactors(-1.0, 0.0, 0.0));

  ASSERT_EQ(sink.texts.size(), 1u);
  EXPECT_EQ(sink.texts[0], "clashFactor must be a non-negative real number!");
}

TEST(FilterSink, TheSeverityIsError) {
  auto atoms = twoAtoms();
  clashFilter f(2, atoms.data(), 2, atoms.data(), false);
  recording_sink sink;
  f.setSink(&sink);

  EXPECT_FALSE(f.setProximityFactors(-1.0, 0.0, 0.0));

  ASSERT_EQ(sink.levels.size(), 1u);
  EXPECT_EQ(sink.levels[0], f2dock::severity::error);
}

TEST(FilterSink, AResidueContactFilterRoutesToo) {
  auto atoms = twoAtoms();
  resContFilter f(2, atoms.data(), 2, atoms.data(), nullptr, false);
  recording_sink sink;
  f.setSink(&sink);

  EXPECT_FALSE(f.setMinRadius(-1.0));

  ASSERT_EQ(sink.texts.size(), 1u);
  EXPECT_EQ(sink.texts[0], "minRadius must be a non-negative real number!");
}

TEST(FilterSink, TwoFiltersDoNotShareASink) {
  auto atoms = twoAtoms();
  clashFilter a(2, atoms.data(), 2, atoms.data(), false);
  clashFilter b(2, atoms.data(), 2, atoms.data(), false);
  recording_sink sinkA, sinkB;
  a.setSink(&sinkA);
  b.setSink(&sinkB);

  EXPECT_FALSE(a.setProximityFactors(-1.0, 0.0, 0.0));

  EXPECT_EQ(sinkA.texts.size(), 1u);
  EXPECT_TRUE(sinkB.texts.empty()) << "b's sink heard a's message";
}

TEST(FilterSink, AFilterWithoutASinkStillPrints) {
  auto atoms = twoAtoms();
  clashFilter f(2, atoms.data(), 2, atoms.data(), false);

  // No sink installed: the text still goes to the console, as it always did,
  // so a command-line run reads the same.
  testing::internal::CaptureStderr();
  EXPECT_FALSE(f.setProximityFactors(-1.0, 0.0, 0.0));
  const std::string err = testing::internal::GetCapturedStderr();

  EXPECT_NE(err.find("clashFactor must be a non-negative real number!"),
            std::string::npos)
      << "stderr held: " << err;
}

// -- Progress, not just errors --

TEST(FilterSink, ProgressReachesTheHost) {
  auto atoms = twoAtoms();
  clashFilter f(2, atoms.data(), 2, atoms.data(), false);
  recording_sink sink;
  f.setSink(&sink);

  f.printCurrentSettings();

  // Three calls, three messages: the parameter echo is written in pieces and
  // stays in pieces, because a host that reassembles it needs the same breaks
  // the console got.
  EXPECT_EQ(sink.texts.size(), 3u);
}

TEST(FilterSink, ProgressCarriesTheInfoSeverity) {
  auto atoms = twoAtoms();
  clashFilter f(2, atoms.data(), 2, atoms.data(), false);
  recording_sink sink;
  f.setSink(&sink);

  f.printCurrentSettings();

  ASSERT_FALSE(sink.levels.empty());
  for (const f2dock::severity level : sink.levels)
    EXPECT_EQ(level, f2dock::severity::info)
        << "the parameter echo is progress, not a problem";
}

TEST(FilterSink, TheProgressTextIsUnchanged) {
  auto atoms = twoAtoms();
  clashFilter f(2, atoms.data(), 2, atoms.data(), false);
  recording_sink sink;
  f.setSink(&sink);

  f.printCurrentSettings();

  // Byte for byte what printf was given: the leading newline is part of the
  // message and nothing has been appended to it.
  ASSERT_FALSE(sink.texts.empty());
  EXPECT_EQ(sink.texts[0], "\nCurrent Parameter Settings:\n");
}

TEST(FilterSink, TheConsoleSeesExactlyWhatTheHostSees) {
  auto atoms = twoAtoms();
  recording_sink sink;

  clashFilter collected(2, atoms.data(), 2, atoms.data(), false);
  collected.setSink(&sink);
  collected.printCurrentSettings();

  std::string joined;
  for (const std::string &text : sink.texts)
    joined += text;

  clashFilter printed(2, atoms.data(), 2, atoms.data(), false);
  testing::internal::CaptureStdout();
  printed.printCurrentSettings();
  const std::string out = testing::internal::GetCapturedStdout();

  // The sink path and the console path must not differ by so much as a
  // newline: a sink that added one per message would break the engine's
  // part-line progress ("reading atoms from x... " then "done").
  EXPECT_EQ(out, joined);
}

TEST(FilterSink, ProgressGoesToStdoutAndErrorsToStderr) {
  auto atoms = twoAtoms();
  clashFilter f(2, atoms.data(), 2, atoms.data(), false);

  testing::internal::CaptureStdout();
  testing::internal::CaptureStderr();
  f.printCurrentSettings();
  const std::string out1 = testing::internal::GetCapturedStdout();
  const std::string err1 = testing::internal::GetCapturedStderr();

  EXPECT_NE(out1.find("Current Parameter Settings:"), std::string::npos)
      << "stdout held: " << out1;
  EXPECT_TRUE(err1.empty()) << "progress reached stderr: " << err1;

  testing::internal::CaptureStdout();
  testing::internal::CaptureStderr();
  EXPECT_FALSE(f.setProximityFactors(-1.0, 0.0, 0.0));
  const std::string out2 = testing::internal::GetCapturedStdout();
  const std::string err2 = testing::internal::GetCapturedStderr();

  EXPECT_NE(err2.find("clashFactor must be a non-negative real number!"),
            std::string::npos)
      << "stderr held: " << err2;
  EXPECT_TRUE(out2.empty()) << "the error reached stdout: " << out2;
}

int main(int argc, char **argv) {
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
