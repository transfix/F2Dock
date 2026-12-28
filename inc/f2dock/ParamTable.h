// The engine's parameter table: every key of a parameter file that is just a
// number or a boolean going into one field of PARAMS_IN.
//
// setParamFromFile spells its 142 keys out as a 1323-line chain of
// strcasecmp(key, "...") branches, about nine lines each (143 if you count
// vdwSmoothWidth, whose branch is inside a block comment). The table says the
// same thing once, and cvc's param_cli.h, param_dsl.h and param_panel.h
// generate flags, a DSL dict and a settings panel from it.
//
// The 111 keys here are the ones that set exactly one int, double, bool or
// short. The other 31 stay in setParamFromFile: 20 name a file (PARAMS_IN
// holds those as char *, not std::string), 4 also set an XSpecified flag, and
// 7 call a reader instead of assigning -- rotations, an RMSD reference, an
// effective grid, a spectrum, and the two molecule shorthands.
//
// Each doc() is the field's own trailing comment from Docking.h, so the
// generated help is the documentation that was already written. Each range()
// is the bound the old handler enforced by hand: 53 of the 111 had one, and
// every one of them was a lower bound.

#ifndef F2DOCK_PARAM_TABLE_H
#define F2DOCK_PARAM_TABLE_H

#include "f2dock/Docking.h"

#include <cvc/core/param_table.h>

#include <limits>
#include <tuple>

namespace f2dock {

// range() takes an inclusive minimum, so "greater than zero" needs the
// smallest value above zero. For the 12 reals that setParamFromFile rejected
// with `if (dval <= 0)` that is the smallest positive double: 0 is below it
// and every positive value is not, which is what those handlers meant.
inline constexpr double kPositiveReal =
    std::numeric_limits<double>::denorm_min();

// No field in the table has an upper bound; NaN is how param_field says so.
inline constexpr double kNoMaximum = std::numeric_limits<double>::quiet_NaN();

} // namespace f2dock

namespace cvc {

template <> struct param_table<PARAMS_IN> : param_fields<PARAMS_IN> {
  static constexpr auto fields = std::make_tuple(
      field("minEffGridSize", &PARAMS_IN::minEffGridSize,
            doc("minimum grid size cubed for efficient grid size computation"),
            range(1, f2dock::kNoMaximum)),
      field("maxEffGridSize", &PARAMS_IN::maxEffGridSize,
            doc("maximum grid size cubed for efficient grid size computation"),
            range(1, f2dock::kNoMaximum)),
      field("numThreads", &PARAMS_IN::numThreads, range(1, f2dock::kNoMaximum)),
      field("numSolutions", &PARAMS_IN::numberOfPositions,
            doc("number of topranking docking to save")),
      field("distCutoff", &PARAMS_IN::distanceCutoff,
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("alpha", &PARAMS_IN::alpha, range(1, f2dock::kNoMaximum)),
      field("skinSkinWeight", &PARAMS_IN::skinSkinWeight),
      field("coreCoreWeight", &PARAMS_IN::coreCoreWeight),
      field("skinCoreWeight", &PARAMS_IN::skinCoreWeight),
      field("realSCWeight", &PARAMS_IN::realSCWeight),
      field("imaginarySCWeight", &PARAMS_IN::imaginarySCWeight),
      field("elecKernelVoidRad", &PARAMS_IN::elecKernelVoidRad,
            range(0, f2dock::kNoMaximum)),
      field("elecKernelDistLow", &PARAMS_IN::elecKernelDistLow,
            range(0, f2dock::kNoMaximum)),
      field("elecKernelDistHigh", &PARAMS_IN::elecKernelDistHigh,
            range(0, f2dock::kNoMaximum)),
      field("elecKernelValLow", &PARAMS_IN::elecKernelValLow,
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("elecKernelValHigh", &PARAMS_IN::elecKernelValHigh,
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("elecWeight", &PARAMS_IN::elecScale),
      field("elecRadiusInGrids", &PARAMS_IN::elecRadiusInGrids,
            doc("the radius of the sphere inside which a charge is diffused "
                "using a Gaussian"),
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("hbondWeight", &PARAMS_IN::hbondWeight),
      field("hbondDistanceCutoff", &PARAMS_IN::hbondDistanceCutoff,
            doc("the distance cutoff ( in angstroms ) for hydrogen bonds"),
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("hydrophobicityWeight", &PARAMS_IN::hydrophobicityWeight),
      field("hydrophobicityProductWeight",
            &PARAMS_IN::hydrophobicityProductWeight),
      field("hydroRatioTolerance", &PARAMS_IN::hydroRatioTolerance,
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("hydroMinRatio", &PARAMS_IN::hydroMinRatio,
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("hydroRatioNumeratorLow", &PARAMS_IN::hydroRatioNumeratorLow,
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("hydroRatioNumeratorHigh", &PARAMS_IN::hydroRatioNumeratorHigh,
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("hydroRatioDenominatorLow", &PARAMS_IN::hydroRatioDenominatorLow,
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("hydroRatioDenominatorHigh", &PARAMS_IN::hydroRatioDenominatorHigh,
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("twoWayHydrophobicity", &PARAMS_IN::twoWayHydrophobicity),
      field("hydroPhobicPhobicWeight", &PARAMS_IN::hydroPhobicPhobicWeight),
      field("hydroPhilicPhilicWeight", &PARAMS_IN::hydroPhilicPhilicWeight),
      field("hydroPhobicPhilicWeight", &PARAMS_IN::hydroPhobicPhilicWeight),
      field("hydroRadExt", &PARAMS_IN::hydroRadExt, doc("in Angstroms"),
            range(0, f2dock::kNoMaximum)),
      field("useInterfacePropensity", &PARAMS_IN::useInterfacePropensity,
            doc("'true' by default (instead of just hydrophobic residues)")),
      field("perResidueHydrophobicity", &PARAMS_IN::perResidueHydrophobicity,
            doc("'false' by default")),
      field("staticMolHydroDistCutoff", &PARAMS_IN::staticMolHydroDistCutoff,
            doc("distance cutoff from the skin atom centers for the atoms of "
                "the static molecule which contribute to hydrophobicity "
                "computation (this is a center-to-surface distance cutoff)"),
            range(0, f2dock::kNoMaximum)),
      field(
          "numTopHydrophobicResidues", &PARAMS_IN::numTopHydrophobicResidues,
          doc("only the residues with the topmost `numTopHydrophobicResidues' "
              "hydrophobicity values will be considered"),
          range(1, f2dock::kNoMaximum)),
      field("simpleShapeWeight", &PARAMS_IN::simpleShapeWeight,
            doc("simplified shape complementarity"),
            range(0, f2dock::kNoMaximum)),
      field("simpleChargeWeight", &PARAMS_IN::simpleChargeWeight,
            doc("simplified charge complementarity"),
            range(0, f2dock::kNoMaximum)),
      field("simpleRadExt", &PARAMS_IN::simpleRadExt, doc("in Angstroms"),
            range(0, f2dock::kNoMaximum)),
      field("clashWeight", &PARAMS_IN::clashWeight,
            doc("weight given to each clash when added to total score")),
      field("pseudoAtomRadius", &PARAMS_IN::pseudoAtomRadius,
            doc("if set to a non-negative value, this value overrides the "
                "receptor pseudo atoms radii read from the F2D file"),
            range(0, f2dock::kNoMaximum)),
      field("pseudoAtomDistance", &PARAMS_IN::pseudoAtomDistance,
            doc("distnace of the pseudo atom centers from the vdW surface of "
                "the static molecule"),
            range(0, f2dock::kNoMaximum)),
      field("pruneAngle", &PARAMS_IN::pruneAngle,
            doc("pruning angle in degrees for rotational search"),
            range(0, f2dock::kNoMaximum)),
      field("smoothSkin", &PARAMS_IN::smoothSkin,
            doc("whether to use a smoothing function or not")),
      field("singleLayerLigandSkin", &PARAMS_IN::singleLayerLigandSkin,
            doc("if set to 'true', only the surface atoms of the ligand are "
                "considered as skin atoms")),
      field("rotateVolume", &PARAMS_IN::rotateVolume,
            doc("rotate the volume instead of the atoms of molecule B")),
      field("dockVolume", &PARAMS_IN::dockVolume,
            doc("dock volumes instead of molecules with explicit atoms")),
      field("useSparseFFT", &PARAMS_IN::useSparseFFT,
            doc("speed up FFT using the sparsity of input and/or output "
                "matrices")),
      field("narrowBand", &PARAMS_IN::narrowBand,
            doc("if 'true', consider only the solutions within a narrow band "
                "in the output grid")),
      field("enforceExactGridSpacing", &PARAMS_IN::enforceExactGridSpacing,
            doc("use the exact grid spacing specified by the user")),
      field("interpFuncExtentInAngstroms",
            &PARAMS_IN::interpFuncExtentInAngstroms,
            range(0, f2dock::kNoMaximum)),
      field("scoreScaleUpFactor", &PARAMS_IN::scoreScaleUpFactor,
            range(0, f2dock::kNoMaximum)),
      field("vdWGridSize", &PARAMS_IN::vdWGridSize,
            doc("grid size for vdW potential computation"),
            range(0, f2dock::kNoMaximum)),
      field("compQuadVdW", &PARAMS_IN::compQuadVdW,
            doc("if set to true, the vdW potential is also computed using the "
                "quadratic time algorithm")),
      field("surfaceBasedVdW", &PARAMS_IN::surfaceBasedVdW,
            doc("if set to true, only the surface atoms of the moving molecule "
                "are used for vdW computation")),
      field("applyVdWFilter", &PARAMS_IN::applyVdWFilter,
            doc("if set to true, on-the-fly filtering based on vdW potential "
                "is performed")),
      field("vdWCutoffLow", &PARAMS_IN::vdWCutoffLow,
            doc("when applyVdWFilter is true and #clashes < clashTolerance / "
                "2, poses with vdW potential > vdWCutoffLow are penalized")),
      field("vdWCutoffHigh", &PARAMS_IN::vdWCutoffHigh,
            doc("when applyVdWFilter is true and #clashes >= clashTolerance / "
                "2, poses with vdW potential > vdWCutoffHigh are penalized")),
      field("vdWWellWidth", &PARAMS_IN::vdWWellWidth,
            doc("smooth vdW energy well width"), range(0, f2dock::kNoMaximum)),
      field("vdWEqmRadScale", &PARAMS_IN::vdWEqmRadScale,
            doc("all r_eqm values are multiplied by this factor"),
            range(f2dock::kPositiveReal, f2dock::kNoMaximum)),
      field("vdWTolerance", &PARAMS_IN::vdWTolerance,
            doc("when pruneAngle is positive and applyVdWFilter is set, a node "
                "is considered good it has a neighbor with vdWScore <= "
                "vdWCutoff + vdWTolerance"),
            range(0, f2dock::kNoMaximum)),
      field("applyClashFilter", &PARAMS_IN::applyClashFilter,
            doc("if set to true, on-the-fly filtering based on number of "
                "atomic clashes is performed")),
      field("applyForbiddenVolumeFilter",
            &PARAMS_IN::applyForbiddenVolumeFilter,
            doc("if set to true, on-the-fly filtering based on number of "
                "atomic clashes is performed")),
      field("forbiddenVolumeFileType", &PARAMS_IN::forbiddenVolumeFileType,
            doc("0==rawfile, 1==bbox, 2==molecule")),
      field("applyMiscFilter", &PARAMS_IN::applyMiscFilter,
            doc("when set to 'true' various minor filters are applied")),
      field("eqmDistFrac", &PARAMS_IN::eqmDistFrac,
            doc("two atoms clash if distance between atom centers < "
                "eqmDistFrac * r_eqm_XY"),
            range(0, f2dock::kNoMaximum)),
      field("clashTolerance", &PARAMS_IN::clashTolerance,
            doc("maximum number of clashes tolerated"),
            range(0, f2dock::kNoMaximum)),
      field("applyPseudoGsolFilter", &PARAMS_IN::applyPseudoGsolFilter,
            doc("if set to true, on-the-fly filtering based on pseudo "
                "solvation energy is performed")),
      field(
          "pseudoGsolCutoff", &PARAMS_IN::pseudoGsolCutoff,
          doc("when applyPseudoGsolFilter is set to true, all solutions with "
              "pseudo solvation energy above pseudoGsolCutoff are discarded")),
      field("pseudoGsolWeight", &PARAMS_IN::pseudoGsolWeight,
            doc("after cutoff surviving docking poses have their scores "
                "increased (additive) by weighted pseudoGsol value")),
      field("pseudoGsolFilterLowestRank",
            &PARAMS_IN::pseudoGsolFilterLowestRank,
            range(1, f2dock::kNoMaximum)),
      field("applyDispersionFilter", &PARAMS_IN::applyDispersionFilter,
            doc("if set to true, on-the-fly filtering based on solute-solvent "
                "dispersion energy is performed")),
      field(
          "dispersionCutoff", &PARAMS_IN::dispersionCutoff,
          doc("when applyDispersionFilter is set to true, all solutions with "
              "dispersion energy change below dispersionCutoff are discarded")),
      field("dispersionWeight", &PARAMS_IN::dispersionWeight,
            doc("after cutoff surviving docking poses have their scores "
                "increased (additive) by weighted disperions energy change")),
      field("filterDepth", &PARAMS_IN::filterDepth,
            doc("for a given rotation, all configurations that are ranked "
                "beyond filterDepth when sorted by decreasing order by score "
                "are automatically filtered"),
            range(1, f2dock::kNoMaximum)),
      field("filterScaleDownFactor", &PARAMS_IN::filterScaleDownFactor,
            doc("if a solution is filtered scale down its score by this factor "
                "instead of discarding it")),
      field("dispersionEnergyLimit", &PARAMS_IN::dispersionEnergyLimit,
            doc("dispersion energy will be trancated to remain within [ "
                "dispersionEnergyLimit, dispersionEnergyLimit ]"),
            range(0, f2dock::kNoMaximum)),
      field("dispersionMinAtomRadius", &PARAMS_IN::dispersionMinAtomRadius,
            doc("smallest atom radius for dispersion energy calculation"),
            range(0, f2dock::kNoMaximum)),
      field("clusterTransRad", &PARAMS_IN::clusterTransRad,
            doc("radius (in angstroms) of a cluster in translational space; if "
                "a solution is kept, no solution within clusterTransRad of it "
                "can be retained"),
            range(0, f2dock::kNoMaximum)),
      field("clusterTransSize", &PARAMS_IN::clusterTransSize,
            doc("maximum number of solutions retained within a cluster in "
                "translational space"),
            range(1, f2dock::kNoMaximum)),
      field("clusterRotRad", &PARAMS_IN::clusterRotRad,
            doc("radius (in degrees) of a cluster in rotational space; if a "
                "solution is kept, no solution within clusterTransRad and "
                "clusterRotRad of it can be retained"),
            range(0, f2dock::kNoMaximum)),
      field("peaksPerRotation", &PARAMS_IN::peaksPerRotation,
            doc("at most how many solutions per rotation should be retained"),
            range(1, f2dock::kNoMaximum)),
      field("breakDownScores", &PARAMS_IN::breakDownScores,
            doc("when True skin-skin core-core and skin core components get "
                "computed")),
      field("dockMode", &PARAMS_IN::dockMode),
      field("flexMaxStates", &PARAMS_IN::flexMaxStates,
            range(1, f2dock::kNoMaximum)),
      field("domainMaxStates", &PARAMS_IN::domainMaxStates,
            range(1, f2dock::kNoMaximum)),
      field("icpRefine", &PARAMS_IN::icpRefineEnabled),
      field("icpRefineTopN", &PARAMS_IN::icpRefineTopN,
            range(1, f2dock::kNoMaximum)),
      field("icpRefineInlierDist", &PARAMS_IN::icpRefineInlierDist,
            range(0, f2dock::kNoMaximum)),
      field("icpRefineNumNeighbors", &PARAMS_IN::icpRefineNumNeighbors,
            range(3, f2dock::kNoMaximum)),
      field("nfftAccelerate", &PARAMS_IN::nfftAccelerate),
      field("bandwidth", &PARAMS_IN::bandwidth,
            doc("suggested width of each band of core atoms having the same "
                "weight value"),
            range(0, f2dock::kNoMaximum)),
      field("gradFactor", &PARAMS_IN::gradFactor,
            doc("the multiplicative factor for creating the gradiant of "
                "weights across bands"),
            range(0, f2dock::kNoMaximum)),
      field("curvatureWeightedStaticMol",
            &PARAMS_IN::curvatureWeightedStaticMol,
            doc("construct curvature-weighted receptor skin")),
      field("curvatureWeightedMovingMol",
            &PARAMS_IN::curvatureWeightedMovingMol,
            doc("construct curvature-weighted ligand skin")),
      field("curvatureWeightingRadius", &PARAMS_IN::curvatureWeightingRadius,
            doc("radius (in angstroms) of the influence zone sphere for "
                "curvature weighting"),
            range(0, f2dock::kNoMaximum)),
      field("spreadReceptorSkin", &PARAMS_IN::spreadReceptorSkin,
            doc("spread the receptor skin using a VDW-type weight function")),
      field("randomRotate", &PARAMS_IN::randomRotate,
            doc("apply an initial random rotation on the ligand molecule")),
      field("numRerank", &PARAMS_IN::numRerank,
            doc("number of top positions to rerank"),
            range(0, f2dock::kNoMaximum)),
      field("rerank", &PARAMS_IN::rerank),
      field("applyAntibodyFilter", &PARAMS_IN::applyAntibodyFilter),
      field("applyEnzymeFilter", &PARAMS_IN::applyEnzymeFilter),
      field("applyResidueContactFilter", &PARAMS_IN::applyResidueContactFilter),
#ifdef LIBMOL_FOUND
      field("applyHbondFilter", &PARAMS_IN::applyHbondFilter,
            doc("if set to true, on-the-fly filtering based on hbond energy is "
                "performed")),
#endif
#ifdef LIBMOL_FOUND
      field("hBondFilterWeight", &PARAMS_IN::hBondFilterWeight,
            doc("score is updated by hBondFilterWeight*deltaHBondEnergy")),
#endif
      field("rerankerPseudoGsolWeight", &PARAMS_IN::rerankerPseudoGsolWeight),
      field("rerankerDispersionWeightHigh",
            &PARAMS_IN::rerankerDispersionWeightHigh),
      field("rerankerDispersionWeightLow",
            &PARAMS_IN::rerankerDispersionWeightLow),
      field("rerankerF2DockScoreWeight", &PARAMS_IN::rerankerF2DockScoreWeight),
      field("rerankerMinF2DockRank", &PARAMS_IN::rerankerMinF2DockRank,
            range(0, f2dock::kNoMaximum)));
};

} // namespace cvc

#endif // F2DOCK_PARAM_TABLE_H
