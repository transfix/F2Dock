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

// A host can take the engine's messages.
//
// The engine wrote its progress and errors straight to the console, so a host
// embedding it could not capture, suppress or redirect them -- the destination
// was fixed at each of 149 call sites. They go to the sink the job's
// DOCK_CONTEXT carries now, and these cases cover what a host depends on: that
// its sink receives the text, that the severity arrives with it, that nothing
// is truncated, and that a context which was never given a sink reads as
// "no sink" rather than as a stray pointer.

#include <gtest/gtest.h>

#include "f2dock/Docking.h"
#include "f2dock/Messages.h"
#include "utils/utils.h"

#include <cstdio>
#include <mutex>
#include <ostream>
#include <string>
#include <thread>
#include <vector>

// createValidOutputMap is internal to Docking.cpp -- it is in no header, so the
// declaration is repeated here. It has external linkage, so it must sit
// outside the anonymous namespace below; a signature that drifts from the
// definition fails to link rather than binding to something else.
void createValidOutputMap(FFTW_complex *staticMol, int n, int minRadMovingMol,
                          int maxRadMovingMol, bool narrowBand,
                          int *validOutputMap, f2dock::message_sink *sink);

namespace {

// What a host would write: keep every message, in order, with its severity.
class recording_sink final : public f2dock::message_sink {
public:
  struct entry {
    f2dock::severity level;
    std::string text;
  };

  void message(f2dock::severity level, std::string_view text) override {
    entries.push_back({level, std::string(text)});
  }

  std::vector<entry> entries;
};

TEST(MessageSink, AHostReceivesTheText) {
  recording_sink sink;
  f2dock::say(&sink, f2dock::severity::info, "two molecules\n");

  ASSERT_EQ(sink.entries.size(), 1u);
  EXPECT_EQ(sink.entries[0].text, "two molecules\n");
}

TEST(MessageSink, TheSeverityArrivesWithIt) {
  recording_sink sink;
  f2dock::say(&sink, f2dock::severity::info, "progress");
  f2dock::say(&sink, f2dock::severity::warning, "odd but survivable");
  f2dock::say(&sink, f2dock::severity::error, "the job is failing");

  ASSERT_EQ(sink.entries.size(), 3u);
  EXPECT_EQ(sink.entries[0].level, f2dock::severity::info);
  EXPECT_EQ(sink.entries[1].level, f2dock::severity::warning);
  EXPECT_EQ(sink.entries[2].level, f2dock::severity::error);
}

// The call sites kept their printf format strings, so the formatting has to
// produce what printf produced.
TEST(MessageSink, PrintfFormattingIsUnchanged) {
  recording_sink sink;
  f2dock::sayf(&sink, "numStaticAtoms = %d ( numCentersA = %d )\n", 1234, 56);
  f2dock::sayf(&sink, f2dock::severity::error,
               "\nError: interpFuncExtentInAngstroms = %lf!\n", 1.5);

  ASSERT_EQ(sink.entries.size(), 2u);
  EXPECT_EQ(sink.entries[0].text,
            "numStaticAtoms = 1234 ( numCentersA = 56 )\n");
  EXPECT_EQ(sink.entries[1].level, f2dock::severity::error);
  EXPECT_EQ(sink.entries[1].text,
            "\nError: interpFuncExtentInAngstroms = 1.500000!\n");
}

// The engine prints file paths and parameter echoes. A fixed buffer would cut
// a long path in half, which is worse than not printing it, so the formatter
// measures first and allocates.
TEST(MessageSink, ALongMessageIsNotTruncated) {
  recording_sink sink;
  const std::string path(8000, 'p');
  f2dock::sayf(&sink, "could not read %s!\n", path.c_str());

  const std::string expected = "could not read " + path + "!\n";
  ASSERT_EQ(sink.entries.size(), 1u);
  EXPECT_EQ(sink.entries[0].text, expected);
  // Past any buffer a formatter would be tempted to put on the stack.
  EXPECT_GT(sink.entries[0].text.size(), 8000u);
}

// PARAMS_IN is declared bare on the stack and its fields are left
// indeterminate, so a sink pointer without an initialiser would be read as a
// live sink and dereferenced on the first message. It has one; this is the
// case that would fail if someone took it away.
TEST(MessageSink, AContextWithoutASinkReadsAsNoSink) {
  DOCK_CONTEXT ctx;
  EXPECT_EQ(ctx.sink, nullptr);

  PARAMS_IN pr;
  EXPECT_EQ(pr.ctx.sink, nullptr);
}

// A null sink writes to the console rather than doing nothing, which is what
// keeps the command line's output as it was.
TEST(MessageSink, ANullSinkIsNotADroppedMessage) {
  testing::internal::CaptureStdout();
  f2dock::say(nullptr, f2dock::severity::info, "to stdout\n");
  EXPECT_EQ(testing::internal::GetCapturedStdout(), "to stdout\n");

  testing::internal::CaptureStderr();
  f2dock::say(nullptr, f2dock::severity::error, "to stderr\n");
  EXPECT_EQ(testing::internal::GetCapturedStderr(), "to stderr\n");
}

// -- The engine's remaining writes (F1 increment 7) --
//
// What the engine still wrote to the console sat almost entirely in functions
// that already carry the job: both build_fks overloads take PARAMS_IN,
// printIntermediateStats and applyRotations take PARAMS, applyFilters takes
// FILTER_PARAMS, and TopValues' two printing methods take PARAMS as well. Those
// needed no new plumbing, so what shows their text is unchanged is that only
// the call prefix moved -- checked by walking the bytes of each file -- and
// that the integration goldens still match, a null sink writing what printf
// wrote.
//
// createValidOutputMap was the exception: it took no job at all, so it gained a
// sink parameter and its two callers in dockingMain pass pr->ctx.sink. That is
// the one piece of new plumbing in this increment, so it is the piece these
// cases cover.
//
// Note that the percentage in the second message is not asserted exactly. The
// function plans its FFTs with FFTW_MEASURE after filling the input arrays, and
// FFTW_MEASURE overwrites its input while planning, so the figure it reports is
// not reproducible. That is a defect in the function, older than this change
// and left alone by it.
TEST(MessageSink, CreateValidOutputMapReportsThroughTheSink) {
  const int n = 8;
  const int n3 = n * n * n;

  FFTW_complex *mol = (FFTW_complex *)FFTW_malloc(sizeof(FFTW_complex) * n3);
  ASSERT_NE(mol, nullptr);
  for (int c = 0; c < n3; c++) {
    mol[c][0] = 1.0;
    mol[c][1] = 0.0;
  }
  std::vector<int> map(n3, 0);

  recording_sink sink;
  createValidOutputMap(mol, n, 1, 2, true, map.data(), &sink);
  FFTW_free(mol);

  ASSERT_EQ(sink.entries.size(), 2u);
  EXPECT_EQ(sink.entries[0].text, "\nmaxRadMovingMol = 2");
  EXPECT_EQ(sink.entries[0].level, f2dock::severity::info);
  EXPECT_EQ(sink.entries[1].text.rfind("\nExcluded ( outer band ): ", 0), 0u);
  EXPECT_NE(sink.entries[1].text.find(" %\n"), std::string::npos);
  EXPECT_EQ(sink.entries[1].level, f2dock::severity::info);
}

// Both writes are inside the narrow-band branch, so a run that does not ask for
// it says nothing at all. Without this case the one above would pass just as
// well if the writes had been hoisted out of their branch.
TEST(MessageSink, CreateValidOutputMapSaysNothingWithoutTheNarrowBand) {
  const int n = 8;
  const int n3 = n * n * n;

  FFTW_complex *mol = (FFTW_complex *)FFTW_malloc(sizeof(FFTW_complex) * n3);
  ASSERT_NE(mol, nullptr);
  for (int c = 0; c < n3; c++)
    mol[c][0] = mol[c][1] = 0.0;
  std::vector<int> map(n3, 0);

  recording_sink sink;
  createValidOutputMap(mol, n, 1, 2, false, map.data(), &sink);
  FFTW_free(mol);

  EXPECT_TRUE(sink.entries.empty());
  // and it still did its own job
  EXPECT_EQ(map[0], 1);
  EXPECT_EQ(map[n3 - 1], 1);
}

// A host that installs no sink gets the console, here as everywhere else: the
// command line's output does not change because these two calls moved.
TEST(MessageSink, CreateValidOutputMapWithoutASinkStillWritesToTheConsole) {
  const int n = 8;
  const int n3 = n * n * n;

  FFTW_complex *mol = (FFTW_complex *)FFTW_malloc(sizeof(FFTW_complex) * n3);
  ASSERT_NE(mol, nullptr);
  for (int c = 0; c < n3; c++) {
    mol[c][0] = 1.0;
    mol[c][1] = 0.0;
  }
  std::vector<int> map(n3, 0);

  testing::internal::CaptureStdout();
  createValidOutputMap(mol, n, 1, 2, true, map.data(), nullptr);
  const std::string out = testing::internal::GetCapturedStdout();
  FFTW_free(mol);

  EXPECT_NE(out.find("\nmaxRadMovingMol = 2"), std::string::npos);
  EXPECT_NE(out.find("\nExcluded ( outer band ): "), std::string::npos);
}

// --- message_stream: the engine's std::cout chains ---------------------------

TEST(MessageSink, AStreamedMessageReachesTheHost) {
  recording_sink sink;

  f2dock::saying(&sink) << "x = " << 3 << " y = " << 4 << "\n";

  ASSERT_EQ(sink.entries.size(), 1u);
  EXPECT_EQ(sink.entries[0].text, "x = 3 y = 4\n");
  EXPECT_EQ(sink.entries[0].level, f2dock::severity::info);
}

// The reason this adapter exists rather than a sayf with hand-written
// specifiers: operator<< and printf format a double differently, and the
// specifier that looks right is the wrong one. If someone replaces a chain
// with sayf("%lf", ...), this fails.
TEST(MessageSink, ADoubleKeepsOperatorInsertionFormatting) {
  recording_sink sink;

  f2dock::saying(&sink) << 1.5 << " " << 0.000001234 << " " << 100.0;

  ASSERT_EQ(sink.entries.size(), 1u);
  EXPECT_EQ(sink.entries[0].text, "1.5 1.234e-06 100");

  // What the obvious conversion would have produced instead.
  char printed[64];
  std::snprintf(printed, sizeof printed, "%lf", 1.5);
  EXPECT_STRNE(printed, "1.5");
}

TEST(MessageSink, EndlIsKeptAsItWasWritten) {
  recording_sink sink;

  f2dock::saying(&sink) << "A " << std::endl;

  ASSERT_EQ(sink.entries.size(), 1u);
  EXPECT_EQ(sink.entries[0].text, "A \n");
}

TEST(MessageSink, AStreamCarriesTheSeverityItWasGiven) {
  recording_sink sink;

  f2dock::saying(&sink, f2dock::severity::warning) << "filter skipped\n";

  ASSERT_EQ(sink.entries.size(), 1u);
  EXPECT_EQ(sink.entries[0].level, f2dock::severity::warning);
}

// A guard around a write stays a guard around the write: nothing streamed
// means nothing sent, so a host does not collect empty messages.
TEST(MessageSink, AnEmptyStreamSendsNothing) {
  recording_sink sink;

  { f2dock::saying(&sink); }

  EXPECT_TRUE(sink.entries.empty());
}

TEST(MessageSink, AStreamWithoutASinkWritesToTheConsole) {
  testing::internal::CaptureStdout();
  f2dock::saying(nullptr) << "to the console " << 42 << "\n";
  const std::string out = testing::internal::GetCapturedStdout();

  EXPECT_EQ(out, "to the console 42\n");
}

TEST(MessageSink, AStreamedWarningWithoutASinkGoesToStderr) {
  testing::internal::CaptureStdout();
  testing::internal::CaptureStderr();
  f2dock::saying(nullptr, f2dock::severity::warning) << "skipped\n";
  const std::string out = testing::internal::GetCapturedStdout();
  const std::string err = testing::internal::GetCapturedStderr();

  EXPECT_EQ(out, "");
  EXPECT_EQ(err, "skipped\n");
}

// The engine streams from the worker threads a job spawns. Each message is
// built in its own buffer, so two threads interleave whole messages rather
// than characters -- which is what writing to std::cout did not guarantee.
TEST(MessageSink, MessagesFromTwoThreadsArriveWhole) {
  class locking_sink final : public f2dock::message_sink {
  public:
    void message(f2dock::severity, std::string_view text) override {
      std::lock_guard<std::mutex> held(mutex);
      texts.push_back(std::string(text));
    }
    std::mutex mutex;
    std::vector<std::string> texts;
  };

  locking_sink sink;
  const int perThread = 200;
  std::thread a([&] {
    for (int i = 0; i < perThread; i++)
      f2dock::saying(&sink) << "aaaa" << i << "\n";
  });
  std::thread b([&] {
    for (int i = 0; i < perThread; i++)
      f2dock::saying(&sink) << "bbbb" << i << "\n";
  });
  a.join();
  b.join();

  ASSERT_EQ(sink.texts.size(), static_cast<std::size_t>(2 * perThread));
  for (const std::string &text : sink.texts) {
    const bool whole =
        text.compare(0, 4, "aaaa") == 0 || text.compare(0, 4, "bbbb") == 0;
    EXPECT_TRUE(whole) << "a message was torn: " << text;
    EXPECT_EQ(text.back(), '\n');
  }
}

// --- f_printf: the results file's console echo ------------------------------

// f_printf writes a line to the results file and reports it, which is how a
// host sees that file being written. It used to echo to std::cout, so the echo
// could not be captured -- the hole #47 left in the engine's own output, in a
// function one library down.
TEST(MessageSink, TheResultsEchoReachesTheHostAndTheFile) {
  recording_sink sink;
  const std::string path =
      std::string(testing::TempDir()) + "f2dock_f_printf_test.txt";

  std::FILE *fp = std::fopen(path.c_str(), "w");
  ASSERT_NE(fp, nullptr) << "could not open " << path;
  f_printf(&sink, fp, "# peaks = 7\n");
  f_printf(&sink, fp, "# score = 1.5\n");
  std::fclose(fp);

  ASSERT_EQ(sink.entries.size(), 2u);
  EXPECT_EQ(sink.entries[0].text, "# peaks = 7\n");
  EXPECT_EQ(sink.entries[1].text, "# score = 1.5\n");
  EXPECT_EQ(sink.entries[0].level, f2dock::severity::info);

  // The file still gets every byte: routing the echo must not take the file's
  // copy with it.
  std::FILE *back = std::fopen(path.c_str(), "r");
  ASSERT_NE(back, nullptr);
  char buffer[128] = {0};
  const std::size_t read = std::fread(buffer, 1, sizeof buffer - 1, back);
  std::fclose(back);
  std::remove(path.c_str());
  EXPECT_EQ(std::string(buffer, read), "# peaks = 7\n# score = 1.5\n");
}

TEST(MessageSink, TheResultsEchoWithoutASinkStillGoesToTheConsole) {
  const std::string path =
      std::string(testing::TempDir()) + "f2dock_f_printf_null.txt";
  std::FILE *fp = std::fopen(path.c_str(), "w");
  ASSERT_NE(fp, nullptr) << "could not open " << path;

  testing::internal::CaptureStdout();
  f_printf(nullptr, fp, "# peaks = 7\n");
  const std::string out = testing::internal::GetCapturedStdout();

  std::fclose(fp);
  std::remove(path.c_str());
  EXPECT_EQ(out, "# peaks = 7\n");
}

} // namespace

// fast-GB, fast-LJ and fast-hydro carry their bundled test programs' main()s
// inside those static libraries, so a test linking the engine defines its own;
// see tests/unit/test_dock_context.cpp.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
