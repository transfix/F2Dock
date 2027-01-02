// The engine's parameter defaults and presets.
//
// These used to sit inline in F2Dock.cpp's main(), about 300 lines of
// `pr.<field> = <value>;` -- so `PARAMS_IN`, which has no default member
// initialisers, was only ever fully populated by the command line. A host
// embedding libf2dock got a struct whose 174 scalars held whatever the stack
// held, and had to copy those 300 lines to get a usable one. getComplexType
// already carries a comment about exactly that: it nulls the two PQR pointers
// itself because "PARAMS_IN is not zero-initialised" and the auto-detect below
// it "read whatever the stack held".
//
// The values are the command line's, moved verbatim rather than retyped, and
// the call order in f2dockMain is unchanged: defaults, then the complex-type
// presets, then the parameter file, then the CLI's own flags. Each layer still
// overwrites the one before it.

#include "f2dock/Docking.h"

// Docking.h pulls in f3dock's domain and flex headers but not DockMode.h,
// so `namespace f3dock` is in scope here while DockMode is not. F2Dock.cpp
// includes it for the same default; dockMode is an int on PARAMS_IN, with a
// comment there pointing at the typed enum.
#include "f3dock/DockMode.h"

// The parameter table names every key of a parameter file that is just a
// number or a boolean going into one field. It is declared here so that a
// build fails if a field is renamed out from under it, rather than only when
// something generates flags or a panel from it.
#include "f2dock/ParamTable.h"

// Case-insensitive ASCII equality, for matching a parameter-file key the way
// the file has always matched it.
#include "f3dock/util/StringUtil.h"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <type_traits>

namespace f2dock {

void set_default_params(PARAMS_IN *pr) {
  // computevdw and vdwSmoothWidth were commented out out since the vdw scores
  // computed were not believeable and did not compare to a python
  // implementation that was using the same libraries.  Actually, computevdw was
  // never defined in the struc may need to do that if vdw score is to be
  // computed in the future. initialize the structure with default parameters
  pr->id = NULL;
  pr->performDocking = 1;
  pr->numThreads = 4;
  pr->breakDownScores = 0;
  pr->dockMode = static_cast<int>(f3dock::DockMode::kF2Dock);
  pr->flexMaxStates = 4096;
  pr->activeFlexStateIndex = 0;
  pr->domainMaxStates = 4096;
  pr->activeDomainStateIndex = 0;
  pr->icpRefineEnabled = false;
  pr->icpRefineTopN = 10;
  pr->icpRefineInlierDist = 5.0;
  pr->icpRefineNumNeighbors = 10;
  pr->nfftAccelerate = false;
  pr->numberOfPositions = 20000;
  pr->gridSize = 256;
  pr->gridSizeSpecified = false;
  pr->gridSpacing = 1.2;
  pr->enforceExactGridSpacing = false;
  pr->gridSpacingSpecified = false;
  pr->interpFuncExtentInAngstroms = 0;
  pr->numFreq = 64;
  pr->numFreqSpecified = false;
  pr->smoothSkin = false;
  pr->singleLayerLigandSkin =
      false; // if set to 'true', only the surface atoms of the ligand are
             // considered as skin atoms
  pr->pseudoAtomRadius =
      1.1; // if set to a non-negative value, this value overrides the receptor
           // pseudo atoms radii read from the F2D file
  pr->pseudoAtomDistance = 1.7; // distnace of the pseudo atom centers from the
                                // vdW surface of the static molecule
  pr->rotateVolume =
      true; // by default, rotate the volume instead of the atoms of molecule B
  pr->dockVolume = false; // by default, dock molecules with explicitly
                          // specified atoms instead of volumes

  // initial rotation matrix ( default is < 1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1 >
  // unless either explicitly set or randomRotate is 'true' )
  pr->initRot.reset();

  // Speed up the FFT using the sparsity of the input and/or output matrices.
  // The sparse transform is GPL-licensed and optional (see LICENSE and
  // THIRD-PARTY.md); when it is not built the default is the dense
  // transform of the selected FFT provider, which is slower but produces
  // the same scores.
#ifdef F2DOCK_WITH_SPARSEFFT
  pr->useSparseFFT = true;
#else
  pr->useSparseFFT = false;
#endif
  pr->narrowBand = true; // if 'true', consider only the solutions within a
                         // narrow band in the output grid

  //  pr->gridFile = NULL;
  pr->numEfficientGridSizes = 0;
  pr->efficientGridSizes = NULL;
  pr->minEffGridSize = 0;
  pr->maxEffGridSize = 0;

  //  pr->interpFuncExtent = 3;
  pr->numCentersA = 0;
  pr->numCentersB = 0;
  pr->numberOfRotations = 1000000;

  pr->distanceCutoff = 5.0;
  pr->alpha = 1;
  pr->blobbiness = -2.3;
  pr->blobbinessSpecified = false;
  pr->skinSkinWeight = 0.57;
  pr->coreCoreWeight = 5.0;
  pr->skinCoreWeight = -0.23;
  pr->realSCWeight = 1.0;
  pr->imaginarySCWeight = 0.0;

  pr->elecKernelVoidRad = 0.0;
  pr->elecKernelDistLow = 6.0;
  pr->elecKernelDistHigh = 8.0;
  pr->elecKernelValLow = 4.0;
  pr->elecKernelValHigh = 80.0;

  pr->elecScale = 0.72;
  pr->elecRadiusInGrids = 2.9; // the radius of the sphere inside which a charge
                               // is diffused using a Gaussian

  pr->hbondWeight = 0.0;
  pr->hbondDistanceCutoff =
      2.0; // the distance cutoff ( in angstroms ) for hydrogen bonds

  pr->hydrophobicityWeight = 8.5;
  pr->hydrophobicityProductWeight = 0.001;
  pr->hydroRatioTolerance = 10.0;
  pr->hydroMinRatio = 0.5;
  pr->hydroRatioNumeratorLow = 2.0;
  pr->hydroRatioNumeratorHigh = 100.0;
  pr->hydroRatioDenominatorLow = 0.2;
  pr->hydroRatioDenominatorHigh = 6.0;
  pr->twoWayHydrophobicity = true;
  pr->hydroPhobicPhobicWeight = 0;
  pr->hydroPhilicPhilicWeight = 0;
  pr->hydroPhobicPhilicWeight = 0;
  pr->hydroRadExt = 1.5; // in Angstroms
  pr->useInterfacePropensity =
      true; // instead of just hydrophobic residues:
            // S. Jones & J. M. Thornton, Analysis of Protein-Protein
            // Interaction Sites using Surface Patches, JMB 272, pp. 121-132,
            // 1997
  pr->perResidueHydrophobicity = true;
  pr->numTopHydrophobicResidues =
      100; // only the residues with the topmost `numTopHydrophobicResidues'
           // hydrophobicity values will be considered
  pr->staticMolHydroDistCutoff =
      4.0; // distance cutoff from the skin atom centers for the atoms of the
           // static molecule which contribute to hydrophobicity computation
           // (this is a center-to-surface distance cutoff)

  pr->simpleShapeWeight = 0.000001; // simplified shape complementarity
  pr->simpleChargeWeight = 2.0;     // simplified charge complementarity
  pr->simpleRadExt = 1.5;           // in Angstroms

  pr->scoreScaleUpFactor = 10000;

  pr->bandwidth = 2;
  pr->gradFactor = 1.1;

  pr->curvatureWeightedStaticMol =
      true; // if 'true', construct curvature-weighted receptor skin
  pr->curvatureWeightedMovingMol =
      false; // if 'true', construct curvature-weighted ligand skin
  pr->curvatureWeightingRadius = 4.5; // radius (in angstroms) of the influence
                                      // zone sphere for curvature weighting

  pr->spreadReceptorSkin = false;
  pr->randomRotate = false;

  pr->staticMoleculePdb = NULL;
  pr->movingMoleculePdb = NULL;
  pr->staticMoleculeF2d = NULL;
  pr->movingMoleculeF2d = NULL;

  pr->staticMoleculePQR = NULL;
  pr->movingMoleculePQR = NULL;

  pr->staticMoleculeSCReRaw = NULL;
  pr->staticMoleculeSCImRaw = NULL;
  pr->staticMoleculeElecReRaw = NULL;

  pr->movingMoleculeSCReRaw = NULL;
  pr->movingMoleculeSCImRaw = NULL;
  pr->movingMoleculeElecReRaw = NULL;

  pr->outputFilename = NULL;
  pr->numCentersA = 0;
  pr->numCentersB = 0;
  pr->typeA = NULL;
  pr->typeB = NULL;
  pr->atNamesA = NULL;
  pr->atNamesB = NULL;
  pr->resTypesA = NULL;
  pr->resTypesB = NULL;

  pr->resNumsA = NULL;
  pr->resNumsB = NULL;

  pr->chargesA = NULL;
  pr->hydrophobicityA = NULL;
  pr->radiiA = NULL;
  pr->chargesB = NULL;
  pr->hydrophobicityB = NULL;
  pr->radiiB = NULL;

  pr->hbondTypeA = NULL;
  pr->hbondTypeB = NULL;

  pr->rotations = NULL;
  pr->rotGraph = NULL;
  pr->pruneAngle = 0;

  // static molecule
  pr->xkAOrig = NULL;
  pr->ykAOrig = NULL;
  pr->zkAOrig = NULL;

  // moving molecule
  pr->xkBOrig = NULL;
  pr->ykBOrig = NULL;
  pr->zkBOrig = NULL;

  // RMSD calculations
  pr->nbRMSDAtoms = 0; // # of atoms used to compute RMSD
  pr->atNums = NULL;   // indices of atoms in moving molecules
  pr->xRef = NULL;     // X-coord of atoms in reference position
  pr->yRef = NULL;     // Y-coord of atoms in reference position
  pr->zRef = NULL;     // Z-coord of atoms in reference position

  pr->transformationFilename =
      NULL; // contains 4 x 4 transformation matrices for the moving molecule
            // for postprocessing (e.g., vdW calculation)
  pr->vdWGridSize = 512;   // grid size for vdW potential computation
  pr->compQuadVdW = false; // if set to true, the vdW potential is also computed
                           // using the quadratic time algorithm
  pr->surfaceBasedVdW = false; // if set to true, only the surface atoms of the
                               // moving molecule are used for vdW computation

  pr->applyVdWFilter = true; // if set to true, on-the-fly filtering based on
                             // vdW potential is performed
  pr->vdWCutoffLow =
      0; // when applyVdWFilter is true and #clashes < clashTolerance / 2, poses
         // with vdW potential > vdWCutoffLow are penalized
  pr->vdWCutoffHigh =
      5; // when applyVdWFilter is true and #clashes >= clashTolerance / 2,
         // poses with vdW potential > vdWCutoffHigh are penalized
  pr->vdWEqmRadScale = 0.3; // all r_eqm values are multiplied by this factor

  pr->vdWWellWidth = 0; //  smooth vdW energy well width

  pr->vdWTolerance = 20; // when pruneAngle is positive and applyVdWFilter is
                         // set, a node is considered good it has a neighbor
                         // with vdWScore <= vdWCutoffLow + vdWTolerance

  pr->applyClashFilter = true; // if set to true, on-the-fly filtering based on
                               // number of atomic clashes is performed
  pr->eqmDistFrac = 0.5;   // two atoms clash if distance between atom centers <
                           // eqmDistFrac * r_eqm_XY
  pr->clashTolerance = 10; // maximum number of clashes tolerated
  pr->forbiddenVolClashTolerance = 0;
  pr->applyForbiddenVolumeFilter = false;
  pr->forbiddenVolumeFileType = -1;
  pr->clashWeight =
      -0.5; // weight given to each clash when added to total score

  pr->applyMiscFilter =
      false; // when set to 'true' various minor filters are applied

  pr->applyPseudoGsolFilter =
      true; // if set to true, on-the-fly filtering based
            // on pseudo solvation energy is performed
  pr->pseudoGsolCutoff =
      0; // when applyPseudoGsolFilter is set to true, all solutions with pseudo
         // solvation energy above pseudoGsolCutoff are discarded
  pr->pseudoGsolWeight =
      0.0; // after cutoff surviving docking poses have their scores increased
           // (additive) by weighted pseudoGsol value
  pr->pseudoGsolFilterLowestRank = 1500;

  pr->applyDispersionFilter =
      false; // if set to true, on-the-fly filtering based on solute-solvent
             // dispersion energy is performed
  pr->dispersionCutoff =
      0.0; // when applyDispersionFilter is set to true, all solutions with
           // dispersion energy change below dispersionCutoff are discarded
  pr->dispersionWeight =
      0.0; // after cutoff surviving docking poses have their scores increased
           // (additive) by weighted disperions energy change
  pr->dispersionEnergyLimit =
      1000.0; // dispersion energy will be trancated to remain within [
              // dispersionEnergyLimit, dispersionEnergyLimit ]
  pr->dispersionMinAtomRadius =
      0.1; // smallest atom radius for dispersion energy calculation

  pr->filterScaleDownFactor =
      0.2; // if a solution is filtered scale down its score by this factor
           // instead of discarding it

  pr->filterDepth = 4; // for a given rotation, all configurations that are
                       // ranked beyond filterDepth when sorted by decreasing
                       // order by score are automatically filtered ( value -1
                       // means no such automatic filtering will be done )

  pr->peaksPerRotation = 4; // at most how many solutions per rotation should be
                            // retained initially set to 0; will be set to
                            // (pr->numFreq)^3 if the user does not set it
  pr->clusterTransRad =
      1.2; // radius (in angstroms) of a cluster in translational space;
           // if a solution is kept, no solution within clusterTransRad of it
           // can be retained
  pr->clusterTransSize = 1; // maximum number of solutions retained within a
                            // cluster in translational space
  pr->clusterRotRad =
      0; // radius (in degrees) of a cluster in rotational space;
         // if a solution is kept, no solution within clusterTransRad and
         // clusterRotRad of it can be retained

  pr->rerank = false;
  pr->applyAntibodyFilter = true;
  pr->applyEnzymeFilter = true;
  pr->applyResidueContactFilter = true;

#ifdef LIBMOL_FOUND
  pr->applyHbondFilter = false;
  pr->hBondFilterWeight = 0.0;
#endif

  pr->spectrum = NULL;
  pr->numBands = 0;
  pr->bands = NULL;

  pr->numRerank = 2000; // number of top positions to rerank
  pr->rerankerPseudoGsolWeight = 1.0;
  pr->rerankerDispersionWeightLow = -1.1;
  pr->rerankerDispersionWeightHigh = -21.0;
  pr->rerankerF2DockScoreWeight = 100.0;
  // rerankerMinF2DockRank and hBondFilterWeight above are the two fields the
  // parameter table exposes that nothing here used to set, so param_get_text
  // handed a host whatever the stack happened to hold. On a macOS CI lane that
  // was the denormal 1.7292297604443629e-322, which the table's own parser then
  // refused to read back (transfix/F2Dock#57). Zero is inside the declared
  // range(0, kNoMaximum) and changes no behaviour: nothing in the engine reads
  // either field -- rerankerMinF2DockRank's one use is commented out at
  // Docking.cpp:5154 and hBondFilterWeight has no use at all. Zero is also what
  // that use would want: it reads `sol.m_origRank < rerankerMinF2DockRank` as a
  // rank floor, and ranks are 1-based (m_origRank = m + 1 at
  // Docking.cpp:4995), so a floor of zero excludes nothing.
  pr->rerankerMinF2DockRank = 0.0;

  pr->control = 9876;
}

// The antibody and enzyme presets. They run after set_default_params and
// before the parameter file, so a file still overrides them, and they touch no
// field that the defaults set afterwards -- checked field by field against the
// 21 assignments that followed them in main().
void apply_complex_type_presets(PARAMS_IN *pr) {
  if (pr->complexType == 'A') {
    pr->skinSkinWeight = 0.73;
    pr->skinCoreWeight = -0.31;
    pr->coreCoreWeight = 31.0;

    pr->simpleChargeWeight = 0.1;

    pr->clashTolerance = 2;
    pr->clashWeight = -30;

    pr->hydroMinRatio = 1.5;
    pr->hydroRatioTolerance = 8.0;
    pr->hydroRatioNumeratorLow = 1.25;
    pr->hydroRatioDenominatorLow = 0.45;
    pr->hydroRatioDenominatorHigh = 2.5;

    pr->vdWCutoffHigh = 0;

    pr->filterDepth = 3;
    pr->peaksPerRotation = 3;
  } else if (pr->complexType == 'E') {
    pr->curvatureWeightingRadius = 6.0;

    pr->skinSkinWeight = 0.78;
    pr->skinCoreWeight = -0.08;
    pr->coreCoreWeight = 5.0;

    pr->elecScale = 0.15;
    pr->elecKernelVoidRad = 3.0;
    pr->elecKernelDistLow = 6.0;
    pr->elecKernelDistHigh = 8.0;
    pr->elecKernelValLow = 1.0;
    pr->elecKernelValHigh = 80.0;

    pr->simpleChargeWeight = 5.5;

    pr->clashTolerance = 9;

    pr->hydrophobicityWeight = 9.0;
    pr->hydroMinRatio = 1.22;
    pr->hydroRatioTolerance = 8.0;
    pr->hydroRatioNumeratorLow = 2.0;
    pr->hydroRatioDenominatorLow = 1.0;
    pr->hydroRatioDenominatorHigh = 7.0;

    pr->vdWCutoffHigh = 20;

    pr->filterDepth = 2;
    pr->peaksPerRotation = 2;
  }
}

namespace {

// The complaint setParamFromFile printed by hand, rebuilt from the field's type
// and its minimum, so that one table entry carries the bound and the wording
// together instead of each of a hundred branches carrying its own copy.
//
// `key` is the file's own spelling. That is what the handlers which passed
// `key` to printf showed; the eleven that spelled the name out in the format
// string showed the canonical one, and those eleven now show what was typed.
template <class F> std::string tableComplaint(const char *key, const F &f) {
  using M = typename F::value_type;
  const std::string name(key);

  if constexpr (std::is_same_v<M, bool>)
    return "Error: " + name + " must be a Boolean value!\n";
  else if constexpr (std::is_integral_v<M>) {
    if (std::isnan(f.lo))
      return "Error: " + name + " must be an integer!\n";
    if (f.lo == 1)
      return "Error: " + name + " must be a positive integer!\n";
    if (f.lo == 0)
      return "Error: " + name + " must be a non-negative integer!\n";
    return "Error: " + name + " must be at least " +
           std::to_string(static_cast<long long>(f.lo)) + "!\n";
  } else {
    if (std::isnan(f.lo))
      return "Error: " + name + " must be a real value!\n";
    if (f.lo == kPositiveReal)
      return "Error: " + name + " must be a positive real value!\n";
    if (f.lo == 0)
      return "Error: " + name + " must be a non-negative real value!\n";
    char bound[32];
    std::snprintf(bound, sizeof bound, "%g", f.lo);
    return "Error: " + name + " must be at least " + bound + "!\n";
  }
}

} // namespace

bool set_table_param(PARAMS_IN *p, const char *key, const char *val,
                     bool *known, std::string *problem) {
  *known = false;

  // The parameter file has always matched keys with strcasecmp, while
  // cvc::param_set_text matches a name exactly, so the canonical spelling has
  // to be found first: without this step a file saying DISTCUTOFF, which works
  // today, would stop being recognised.
  std::string canonical;
  std::string complaint;
  cvc::for_each_param<PARAMS_IN>([&](const auto &f) {
    if (*known || !f3dock::util::iequals(key, f.name))
      return;
    *known = true;
    canonical = f.name;
    complaint = tableComplaint(key, f);
  });

  // Not the table's key: the caller's own chain is the one that has it.
  if (!*known)
    return true;

  std::string why;
  if (!cvc::param_set_text(*p, canonical, val, why)) {
    *problem = complaint;
    return false;
  }

  // param_set_text deliberately leaves ranges to params_validate, which checks
  // the whole struct; one key is being read here, so only its own minimum is
  // checked, and the value it rejects is already in the field. The caller
  // returns false and f2dockMain exits, so that struct is never read -- the
  // hand-written guards rejected before assigning.
  bool belowMinimum = false;
  cvc::for_each_param<PARAMS_IN>([&](const auto &f) {
    using M = typename std::decay_t<decltype(f)>::value_type;
    if (canonical != f.name)
      return;
    if constexpr (std::is_arithmetic_v<M> && !std::is_same_v<M, bool>) {
      if (!std::isnan(f.lo) && static_cast<double>(p->*(f.member)) < f.lo)
        belowMinimum = true;
    }
  });

  if (belowMinimum) {
    *problem = complaint;
    return false;
  }

  return true;
}

} // namespace f2dock

static_assert(cvc::has_param_table<PARAMS_IN>,
              "PARAMS_IN needs its cvc::param_table specialisation: see "
              "inc/f2dock/ParamTable.h");
