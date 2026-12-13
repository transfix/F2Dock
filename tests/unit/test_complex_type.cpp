// Complex-type identification.
//
// `identifyComplexType` is the decision the CLI's getComplexType() makes
// before it fills in the defaults: whether a run uses the antibody-antigen
// ('A') presets, the enzyme-inhibitor ('E') presets, or the generic ('G')
// ones. Until this was extracted the decision was four lines of
// `p->complexType == 'A';` -- a comparison whose result was discarded, not
// an assignment -- so an auto-detected ('U') complex always fell through to
// 'G' and neither preset nor its rerank filters ever applied.
//
// The expectations below are the real heuristics run over the repository's
// own test complexes: 1AHW is an antibody-antigen pair (its receptor is the
// Fab), 1ACB an enzyme-inhibitor pair (its receptor is alpha-chymotrypsin),
// and 1A2K a generic one.

#include <gtest/gtest.h>

#include "misc-ident/miscIdent.h"

#include <string>

namespace {

// The legacy PQR readers take char*, not const char*.
std::string dataPath(const char *name) {
  return std::string(F2DOCK_TEST_DATA_DIR) + "/" + name;
}

} // namespace

// An explicitly named type is never overridden, and with nothing to detect
// from, the files are not read at all.
TEST(ComplexType, ExplicitGenericIsKept) {
  int antibody = 7, enzyme = 7;
  EXPECT_EQ('G',
            identifyComplexType('G', nullptr, nullptr, &antibody, &enzyme));
  EXPECT_EQ(0, antibody);
  EXPECT_EQ(0, enzyme);
}

// Auto-detect with no PQR files to read falls back to generic rather than
// dereferencing the missing paths.
TEST(ComplexType, AutoDetectWithoutPQRFilesIsGeneric) {
  int antibody = 7, enzyme = 7;
  EXPECT_EQ('G',
            identifyComplexType('U', nullptr, nullptr, &antibody, &enzyme));
  EXPECT_EQ(0, antibody);
  EXPECT_EQ(0, enzyme);
}

// An unknown letter is treated as a request to auto-detect, as the CLI's
// parser does: it only stores 'A', 'E', 'G' or 'U'.
TEST(ComplexType, UnknownRequestIsAutoDetected) {
  std::string receptor = dataPath("1A2K_R_U.pqr");
  std::string ligand = dataPath("1A2K_L_U.pqr");
  int antibody = 7, enzyme = 7;
  const char type = identifyComplexType('Z', receptor.data(), ligand.data(),
                                        &antibody, &enzyme);
  EXPECT_NE('Z', type);
  EXPECT_NE('U', type);
}

// The side reports are optional.
TEST(ComplexType, SideReportsMayBeNull) {
  EXPECT_EQ('G', identifyComplexType('G', nullptr, nullptr, nullptr, nullptr));
}

TEST(ComplexType, AntibodyComplexIsDetected) {
  std::string receptor = dataPath("1AHW_R_U.pqr");
  std::string ligand = dataPath("1AHW_L_U.pqr");
  int antibody = 0, enzyme = 0;
  EXPECT_EQ('A', identifyComplexType('U', receptor.data(), ligand.data(),
                                     &antibody, &enzyme));
  // 1 means the static (receptor) molecule is the antibody, -1 the moving one.
  EXPECT_EQ(1, antibody);
}

// An explicit 'A' still identifies which side the antibody is, which is what
// the antibody rerank filter needs.
TEST(ComplexType, ExplicitAntibodyStillReportsTheSide) {
  std::string receptor = dataPath("1AHW_R_U.pqr");
  std::string ligand = dataPath("1AHW_L_U.pqr");
  int antibody = 0, enzyme = 0;
  EXPECT_EQ('A', identifyComplexType('A', receptor.data(), ligand.data(),
                                     &antibody, &enzyme));
  EXPECT_EQ(1, antibody);
}

TEST(ComplexType, EnzymeComplexIsDetected) {
  std::string receptor = dataPath("1ACB_R_U.pqr");
  std::string ligand = dataPath("1ACB_L_U.pqr");
  int antibody = 0, enzyme = 0;
  EXPECT_EQ('E', identifyComplexType('U', receptor.data(), ligand.data(),
                                     &antibody, &enzyme));
  EXPECT_EQ(1, enzyme);
}
