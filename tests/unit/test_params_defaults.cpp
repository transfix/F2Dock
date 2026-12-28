// A host embedding libf2dock gets the command line's own parameter defaults.
//
// PARAMS_IN has no default member initialisers, so a declared one holds
// whatever the stack held -- getComplexType carries a comment about exactly
// that, because an auto-detect below it once read stack rubbish. The ~300
// lines that populated it lived inline in F2Dock.cpp's main(), so only the
// command line ever produced a usable one. set_default_params and
// apply_complex_type_presets are those two layers, now callable by anyone.
//
// The values asserted here were taken from the command line's own block, so a
// change to either layer that moves a number has to be made deliberately.

#include <gtest/gtest.h>

#include "f2dock/Docking.h"

#include <array>

namespace {

// The 22 fields the complex-type presets touch. Snapshotting them lets a test
// say which fields a preset owns and which it leaves at the defaults, rather
// than only checking the ones it expects to have changed.
std::array<double, 22> presetFields(const PARAMS_IN &p) {
  return {p.skinSkinWeight,
          p.skinCoreWeight,
          p.coreCoreWeight,
          p.simpleChargeWeight,
          static_cast<double>(p.clashTolerance),
          p.clashWeight,
          p.hydroMinRatio,
          p.hydroRatioTolerance,
          p.hydroRatioNumeratorLow,
          p.hydroRatioDenominatorLow,
          p.hydroRatioDenominatorHigh,
          p.vdWCutoffHigh,
          static_cast<double>(p.filterDepth),
          static_cast<double>(p.peaksPerRotation),
          p.curvatureWeightingRadius,
          p.elecScale,
          p.elecKernelVoidRad,
          p.elecKernelDistLow,
          p.elecKernelDistHigh,
          p.elecKernelValLow,
          p.elecKernelValHigh,
          p.hydrophobicityWeight};
}

TEST(ParamsDefaults, TheDefaultsAreTheCommandLinesOwn) {
  PARAMS_IN p;
  f2dock::set_default_params(&p);

  EXPECT_EQ(4, p.numThreads);
  EXPECT_EQ(1, p.performDocking);
  EXPECT_EQ(4, p.filterDepth);
  EXPECT_EQ(4, p.peaksPerRotation);
  EXPECT_DOUBLE_EQ(0.57, p.skinSkinWeight);
  EXPECT_DOUBLE_EQ(-0.23, p.skinCoreWeight);
  EXPECT_DOUBLE_EQ(5.0, p.coreCoreWeight);

  // The second block, which used to sit after the presets in main().
  EXPECT_FALSE(p.rerank);
  EXPECT_TRUE(p.applyAntibodyFilter);
  EXPECT_TRUE(p.applyEnzymeFilter);
  EXPECT_TRUE(p.applyResidueContactFilter);
  EXPECT_EQ(2000, p.numRerank);
  EXPECT_EQ(9876, p.control);
}

// The one default that depends on how the build was configured. It is a
// #ifdef inside the block, so moving the block to another translation unit
// would silently flip it if the define did not reach the new file.
TEST(ParamsDefaults, TheSparseFFTDefaultFollowsTheBuild) {
  PARAMS_IN p;
  f2dock::set_default_params(&p);
#ifdef F2DOCK_WITH_SPARSEFFT
  EXPECT_TRUE(p.useSparseFFT);
#else
  EXPECT_FALSE(p.useSparseFFT);
#endif
}

TEST(ParamsDefaults, AGenericComplexKeepsEveryDefault) {
  PARAMS_IN p;
  f2dock::set_default_params(&p);
  const std::array<double, 22> before = presetFields(p);

  p.complexType = 'G';
  f2dock::apply_complex_type_presets(&p);

  EXPECT_EQ(before, presetFields(p));
}

TEST(ParamsDefaults, AnUnknownComplexKeepsEveryDefault) {
  PARAMS_IN p;
  f2dock::set_default_params(&p);
  const std::array<double, 22> before = presetFields(p);

  p.complexType = 'U';
  f2dock::apply_complex_type_presets(&p);

  EXPECT_EQ(before, presetFields(p));
}

TEST(ParamsDefaults, TheAntibodyPresetSetsItsOwnFourteenFields) {
  PARAMS_IN p;
  f2dock::set_default_params(&p);
  p.complexType = 'A';
  f2dock::apply_complex_type_presets(&p);

  EXPECT_DOUBLE_EQ(0.73, p.skinSkinWeight);
  EXPECT_DOUBLE_EQ(-0.31, p.skinCoreWeight);
  EXPECT_DOUBLE_EQ(31.0, p.coreCoreWeight);
  EXPECT_DOUBLE_EQ(0.1, p.simpleChargeWeight);
  EXPECT_EQ(2, p.clashTolerance);
  EXPECT_DOUBLE_EQ(-30.0, p.clashWeight);
  EXPECT_DOUBLE_EQ(1.5, p.hydroMinRatio);
  EXPECT_DOUBLE_EQ(8.0, p.hydroRatioTolerance);
  EXPECT_DOUBLE_EQ(1.25, p.hydroRatioNumeratorLow);
  EXPECT_DOUBLE_EQ(0.45, p.hydroRatioDenominatorLow);
  EXPECT_DOUBLE_EQ(2.5, p.hydroRatioDenominatorHigh);
  EXPECT_DOUBLE_EQ(0.0, p.vdWCutoffHigh);
  EXPECT_EQ(3, p.filterDepth);
  EXPECT_EQ(3, p.peaksPerRotation);

  // The eight the antibody preset does not name keep the defaults. The enzyme
  // preset sets all eight, so this is what says the two presets are separate
  // rather than one block that runs twice.
  EXPECT_DOUBLE_EQ(4.5, p.curvatureWeightingRadius);
  EXPECT_DOUBLE_EQ(0.72, p.elecScale);
  EXPECT_DOUBLE_EQ(0.0, p.elecKernelVoidRad);
  EXPECT_DOUBLE_EQ(6.0, p.elecKernelDistLow);
  EXPECT_DOUBLE_EQ(8.0, p.elecKernelDistHigh);
  EXPECT_DOUBLE_EQ(4.0, p.elecKernelValLow);
  EXPECT_DOUBLE_EQ(80.0, p.elecKernelValHigh);
  EXPECT_DOUBLE_EQ(8.5, p.hydrophobicityWeight);
}

TEST(ParamsDefaults, TheEnzymePresetSetsItsOwnTwentyOneFields) {
  PARAMS_IN p;
  f2dock::set_default_params(&p);
  p.complexType = 'E';
  f2dock::apply_complex_type_presets(&p);

  EXPECT_DOUBLE_EQ(6.0, p.curvatureWeightingRadius);
  EXPECT_DOUBLE_EQ(0.78, p.skinSkinWeight);
  EXPECT_DOUBLE_EQ(-0.08, p.skinCoreWeight);
  EXPECT_DOUBLE_EQ(5.0, p.coreCoreWeight);
  EXPECT_DOUBLE_EQ(0.15, p.elecScale);
  EXPECT_DOUBLE_EQ(3.0, p.elecKernelVoidRad);
  EXPECT_DOUBLE_EQ(6.0, p.elecKernelDistLow);
  EXPECT_DOUBLE_EQ(8.0, p.elecKernelDistHigh);
  EXPECT_DOUBLE_EQ(1.0, p.elecKernelValLow);
  EXPECT_DOUBLE_EQ(80.0, p.elecKernelValHigh);
  EXPECT_DOUBLE_EQ(5.5, p.simpleChargeWeight);
  EXPECT_EQ(9, p.clashTolerance);
  EXPECT_DOUBLE_EQ(9.0, p.hydrophobicityWeight);
  EXPECT_DOUBLE_EQ(1.22, p.hydroMinRatio);
  EXPECT_DOUBLE_EQ(8.0, p.hydroRatioTolerance);
  EXPECT_DOUBLE_EQ(2.0, p.hydroRatioNumeratorLow);
  EXPECT_DOUBLE_EQ(1.0, p.hydroRatioDenominatorLow);
  EXPECT_DOUBLE_EQ(7.0, p.hydroRatioDenominatorHigh);
  EXPECT_DOUBLE_EQ(20.0, p.vdWCutoffHigh);
  EXPECT_EQ(2, p.filterDepth);
  EXPECT_EQ(2, p.peaksPerRotation);

  // clashWeight is the one preset field the enzyme side leaves alone.
  EXPECT_DOUBLE_EQ(-0.5, p.clashWeight);
}

// Applying the presets twice is the same as applying them once: they read
// complexType and write constants, so a host that calls them again after
// changing an unrelated field does not accumulate anything.
TEST(ParamsDefaults, ApplyingTheSamePresetTwiceChangesNothingFurther) {
  PARAMS_IN p;
  f2dock::set_default_params(&p);
  p.complexType = 'E';
  f2dock::apply_complex_type_presets(&p);
  const std::array<double, 22> once = presetFields(p);

  f2dock::apply_complex_type_presets(&p);

  EXPECT_EQ(once, presetFields(p));
}

} // namespace

// fast-GB, fast-LJ and fast-hydro each bundle a test main() into their static
// libraries, and the engine links all three, so a test that links the engine
// must define its own or it runs one of theirs.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
