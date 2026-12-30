// The parameter table's lookup: the one branch that replaced a hundred and six
// of setParamFromFile's own.
//
// What is pinned here is the contract the parameter file relies on -- which
// keys the lookup claims, how it matches them, and the exact complaint it
// prints -- because the file's own format is the only thing a user sees and
// nothing else in the suite reads these messages.

#include "f2dock/Docking.h"

#include <gtest/gtest.h>

#include <string>

namespace {

// PARAMS_IN has no default member initialisers, so a declared one holds
// whatever the stack held: start every case from the defaults, as the CLI does.
PARAMS_IN defaults() {
  PARAMS_IN p;
  f2dock::set_default_params(&p);
  return p;
}

struct Outcome {
  bool ok = false;
  bool known = false;
  std::string problem;
};

Outcome set(PARAMS_IN *p, const char *key, const char *val) {
  Outcome o;
  o.ok = f2dock::set_table_param(p, key, val, &o.known, &o.problem);
  return o;
}

} // namespace

TEST(ParamLookup, AKeyIsMatchedIgnoringCase) {
  // The parameter file has always matched with strcasecmp, while the table's
  // own lookup matches exactly; a file spelling a key in any case keeps
  // working.
  for (const char *spelling : {"distCutoff", "DISTCUTOFF", "distcutoff"}) {
    PARAMS_IN p = defaults();
    const Outcome o = set(&p, spelling, "2.5");
    EXPECT_TRUE(o.known) << spelling;
    EXPECT_TRUE(o.ok) << spelling;
    EXPECT_DOUBLE_EQ(p.distanceCutoff, 2.5) << spelling;
  }
}

TEST(ParamLookup, AKeyTheTableDoesNotHoldIsLeftToTheChain) {
  // These need more than a field set -- a file to read, a second field, a mode
  // name -- so setParamFromFile still has a branch each for them.
  for (const char *key : {"staticMolecule", "numFreq", "gridSize", "outFile"}) {
    PARAMS_IN p = defaults();
    const Outcome o = set(&p, key, "whatever");
    EXPECT_FALSE(o.known) << key;
    EXPECT_TRUE(o.ok) << key;
  }
}

TEST(ParamLookup, AValueBelowTheMinimumIsRejected) {
  PARAMS_IN p = defaults();
  const Outcome o = set(&p, "distCutoff", "0");
  EXPECT_TRUE(o.known);
  EXPECT_FALSE(o.ok);
  EXPECT_EQ(o.problem, "Error: distCutoff must be a positive real value!\n");
}

TEST(ParamLookup, TheComplaintNamesTheSpellingTheFileUsed) {
  // The handlers that passed `key` to printf showed what was typed; this keeps
  // that, which is what a user can find in their own file.
  PARAMS_IN p = defaults();
  const Outcome o = set(&p, "DISTCUTOFF", "0");
  EXPECT_EQ(o.problem, "Error: DISTCUTOFF must be a positive real value!\n");
}

TEST(ParamLookup, TheWordingComesFromTheTypeAndTheMinimum) {
  struct Case {
    const char *key;
    const char *val;
    const char *problem;
  };
  const Case cases[] = {
      {"pseudoAtomRadius", "-1",
       "Error: pseudoAtomRadius must be a non-negative real value!\n"},
      {"numThreads", "0", "Error: numThreads must be a positive integer!\n"},
      {"filterDepth", "0", "Error: filterDepth must be a positive integer!\n"},
      {"icpRefineNumNeighbors", "2",
       "Error: icpRefineNumNeighbors must be at least 3!\n"},
      {"alpha", "0.5", "Error: alpha must be at least 1!\n"},
      {"applyVdWFilter", "maybe",
       "Error: applyVdWFilter must be a Boolean value!\n"},
  };
  for (const Case &c : cases) {
    PARAMS_IN p = defaults();
    const Outcome o = set(&p, c.key, c.val);
    EXPECT_TRUE(o.known) << c.key;
    EXPECT_FALSE(o.ok) << c.key;
    EXPECT_EQ(o.problem, c.problem) << c.key;
  }
}

TEST(ParamLookup, TextThatIsNotANumberIsRejected) {
  // atoi and atof folded anything unparseable to 0 and the handler assigned it,
  // so a misspelt value silently became zero wherever the guard allowed zero.
  PARAMS_IN p = defaults();
  const int before = p.numberOfPositions;
  const Outcome o = set(&p, "numSolutions", "abc");
  EXPECT_TRUE(o.known);
  EXPECT_FALSE(o.ok);
  EXPECT_EQ(o.problem, "Error: numSolutions must be an integer!\n");
  EXPECT_EQ(p.numberOfPositions, before);
}

TEST(ParamLookup, MoreBooleanSpellingsAreAccepted) {
  // The hand-written branches took only true and false; the table's parser also
  // takes 1/0, yes/no and on/off, so every file that worked still works.
  for (const char *yes : {"true", "TRUE", "yes", "on", "1"}) {
    PARAMS_IN p = defaults();
    p.applyVdWFilter = false;
    const Outcome o = set(&p, "applyVdWFilter", yes);
    EXPECT_TRUE(o.ok) << yes;
    EXPECT_TRUE(p.applyVdWFilter) << yes;
  }
  for (const char *no : {"false", "FALSE", "no", "off", "0"}) {
    PARAMS_IN p = defaults();
    p.applyVdWFilter = true;
    const Outcome o = set(&p, "applyVdWFilter", no);
    EXPECT_TRUE(o.ok) << no;
    EXPECT_FALSE(p.applyVdWFilter) << no;
  }
}

// The filter libraries bundle a main() of their own, which wins over
// GTest::gtest_main when this links the engine.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
