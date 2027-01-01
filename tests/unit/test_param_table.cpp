// What the parameter table has to get right, checked without going through
// setParamFromFile: the keys it claims to cover, the bound each one carries,
// and that a value survives a round trip through text.
//
// Every range() in the table is the bound the matching strcasecmp branch in
// setParamFromFile enforced by hand. Fifty-three of the 111 had one and every
// one was a lower bound, so a default that sits below its own minimum is a
// real inconsistency rather than a missing feature -- hence the two tests
// that run the shipped defaults and presets past cvc::params_validate.

#include "f2dock/Docking.h"
#include "f2dock/ParamTable.h"

#include <gtest/gtest.h>

#include <cmath>
#include <set>
#include <string>
#include <vector>

namespace {

int fieldCount() {
  int n = 0;
  cvc::for_each_param<PARAMS_IN>([&](const auto &) { ++n; });
  return n;
}

TEST(ParamTable, ItCoversTheKeysItSaysItCovers) {
#ifdef LIBMOL_FOUND
  EXPECT_EQ(fieldCount(), 111);
#else
  // applyHbondFilter and hBondFilterWeight are #ifdef LIBMOL_FOUND in
  // Docking.h, so the table leaves them out of a build without libmol too.
  EXPECT_EQ(fieldCount(), 109);
#endif
}

TEST(ParamTable, NoKeyIsSpelledTwice) {
  std::set<std::string> seen;
  std::vector<std::string> repeats;
  cvc::for_each_param<PARAMS_IN>([&](const auto &f) {
    if (!seen.insert(f.name).second)
      repeats.push_back(f.name);
  });
  EXPECT_TRUE(repeats.empty()) << "repeated: " << repeats.size();
}

TEST(ParamTable, EveryBoundIsALowerBound) {
  // setParamFromFile had no upper bound on any of these keys. If one grows a
  // maximum later, the handler it came from should grow one as well.
  std::vector<std::string> withMax;
  cvc::for_each_param<PARAMS_IN>([&](const auto &f) {
    if (!std::isnan(f.hi))
      withMax.push_back(f.name);
  });
  EXPECT_TRUE(withMax.empty());
}

TEST(ParamTable, TheBoundsAreTheOnesTheHandlersChecked) {
  double filterDepth = 0, distCutoff = 0, pseudoAtomRadius = 0, nThreads = 0;
  cvc::for_each_param<PARAMS_IN>([&](const auto &f) {
    const std::string n = f.name;
    if (n == "filterDepth")
      filterDepth = f.lo;
    else if (n == "distCutoff")
      distCutoff = f.lo;
    else if (n == "pseudoAtomRadius")
      pseudoAtomRadius = f.lo;
    else if (n == "numThreads")
      nThreads = f.lo;
  });
  EXPECT_EQ(filterDepth, 1);      // `if (ival <= 0)` on an int
  EXPECT_EQ(nThreads, 1);         // likewise
  EXPECT_EQ(pseudoAtomRadius, 0); // `if (dval < 0)`: zero was fine
  EXPECT_EQ(distCutoff, f2dock::kPositiveReal); // `if (dval <= 0)` on a real
  EXPECT_GT(distCutoff, 0.0);
}

// The two defaults that do not satisfy the bound their own key is held to.
//
// minEffGridSize and maxEffGridSize both default to 0, and setParamFromFile
// rejects a file that says 0 for either: `if (ival <= 0)` with "must be a
// positive integer". So the built-in default is a value a parameter file is
// forbidden to express. Their only reader is computeEffGrid, reached from
// `-effGridFile` alone, which passes them straight to rankFFTWSizesByTime --
// nothing anywhere treats 0 as "unset", so running that mode without setting
// both in the file ranks FFTW sizes between 0 and 0.
//
// Whether that is the default's fault or the handler's is a change to F2Dock's
// behaviour either way, so this records it instead: the set has to be exactly
// these two. A new inconsistency fails the test, and so does fixing one of
// these without taking it off the list.
const std::set<std::string> kKnownUnboundedDefaults = {"minEffGridSize",
                                                       "maxEffGridSize"};

std::set<std::string>
offendingFields(const std::vector<std::string> &problems) {
  std::set<std::string> names;
  for (const std::string &p : problems)
    names.insert(p.substr(0, p.find(' ')));
  return names;
}

TEST(ParamTable, OnlyTheKnownTwoDefaultsMissTheirOwnBound) {
  PARAMS_IN pr;
  f2dock::set_default_params(&pr);
  const std::vector<std::string> problems = cvc::params_validate(pr);
  EXPECT_EQ(offendingFields(problems), kKnownUnboundedDefaults)
      << "problems: " << problems.size();
}

TEST(ParamTable, ThePresetsAddNoOthers) {
  for (const char type : {'A', 'E'}) {
    PARAMS_IN pr;
    f2dock::set_default_params(&pr);
    pr.complexType = type;
    f2dock::apply_complex_type_presets(&pr);
    const std::vector<std::string> problems = cvc::params_validate(pr);
    EXPECT_EQ(offendingFields(problems), kKnownUnboundedDefaults)
        << "complexType " << type;
  }
}

TEST(ParamTable, AValueSurvivesARoundTripThroughText) {
  // param_get_text and param_set_text are the pair a host uses to read and
  // write one parameter by name; value_text and value_from_text under them
  // are param_detail's. Anything the table can print it must be able to read
  // back, or a generated panel would lose the value it was just shown.
  PARAMS_IN pr;
  f2dock::set_default_params(&pr);

  const std::vector<std::string> names = cvc::param_names<PARAMS_IN>();
  ASSERT_EQ(static_cast<int>(names.size()), fieldCount());

  for (const std::string &name : names) {
    std::string before;
    ASSERT_TRUE(cvc::param_get_text(pr, name, before)) << name;

    std::string why;
    EXPECT_TRUE(cvc::param_set_text(pr, name, before, why))
        << name << ": " << why;

    std::string after;
    ASSERT_TRUE(cvc::param_get_text(pr, name, after)) << name;
    EXPECT_EQ(after, before) << name;
  }
}

TEST(ParamTable, TheTwoFieldsNothingReadsStillGetADefault) {
  // Nothing in the engine reads either of these -- rerankerMinF2DockRank's one
  // use is commented out at Docking.cpp:5154 and hBondFilterWeight has none at
  // all -- but both are in the table, so a host can ask for them, and neither
  // was set by set_default_params until transfix/F2Dock#57. param_get_text
  // therefore returned whatever the stack held, which the round trip above
  // caught only when those bytes happened not to parse: on a macOS lane they
  // were the denormal 1.7292297604443629e-322. This pins the defaults, so
  // dropping one fails here every time instead of by luck there.
  PARAMS_IN pr;
  f2dock::set_default_params(&pr);

  EXPECT_EQ(pr.rerankerMinF2DockRank, 0.0);
#ifdef LIBMOL_FOUND
  EXPECT_EQ(pr.hBondFilterWeight, 0.0);
#endif
}

TEST(ParamTable, AKeyTheTableDoesNotHoldIsReportedAsUnknown) {
  // The 31 keys that stay in setParamFromFile's chain have to be told apart
  // from a typo, and this is how: param_set_text says so rather than
  // silently doing nothing.
  PARAMS_IN pr;
  f2dock::set_default_params(&pr);
  std::string why;
  EXPECT_FALSE(cvc::param_set_text(pr, "staticMoleculePQR", "x.pqr", why));
  EXPECT_NE(why.find("unknown parameter"), std::string::npos) << why;
}

} // namespace

// The engine links the filter libraries, and fast-GB, fast-LJ and fast-hydro
// each bundle a main() of their own; GTest::gtest_main loses to them at link
// time, so every test that links the engine brings its own.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
