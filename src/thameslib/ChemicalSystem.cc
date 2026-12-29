/**
@file ChemicalSystem.cc
@brief Method definitions for the ChemicalSystem base class
*/

#include "ChemicalSystem.h"
#include "global.h"

using std::cerr;
using std::endl;
using std::map;
using std::string;
using std::vector;

namespace {

///
/// Reference values from the literature, used ONLY to express C-S-H water on
/// the basis Konigsberger et al. (2016) fitted their master curve on, which is
/// also the basis of Muller et al.'s NMR gel porosity. They are deliberately
/// private to this file: nothing here reads or writes a GEMS molar volume.
///
/// ALLEN_SOLID_CSH_VOLUME_PER_SI: molar volume of C1.7-S-H1.8 per mole of Si,
/// 72.14 cm3/mol (Konigsberger et al., CCR 88 (2016) Table 1, from the
/// 2.604 g/cm3 and 187.8 g/mol of Allen, Thomas and Jennings, Nat. Mater. 6
/// (2007) 311).
///
/// ALLEN_SOLID_CSH_WATER_PER_SI: the 1.8 H2O per Si of that solid (interlayer
/// water and hydroxyl). Water the GEMS CSHQ end-members carry above it is, on
/// the Allen basis, gel water.
///
constexpr double ALLEN_SOLID_CSH_VOLUME_PER_SI = 72.14e-6; // m3/mol
constexpr double ALLEN_SOLID_CSH_WATER_PER_SI = 1.8;

} // namespace

ChemicalSystem::ChemicalSystem(const string &GEMfilename,
                               const string &jsonFileName, const bool verbose,
                               const bool warning, bool testSimparams) {

  int i, j;
  double *amat;
  string exmsg;
  long int gemflag = 0;

  double *icmolarmass, *dcmolarmass;
  char *cc;

  convFactDbl2IntAff_ = 1e5;
  convFactDbl2IntPor_ = 1e5;

  testDCinSimparamsFile_ = testSimparams;

  nodeStatus_ = NEED_GEM_AIA;
  nodeHandle_ = 0;
  iterDone_ = 0;
  timesGEMFailed_ = timesGEMWarned_ = 0;
  maxGEMFails_ = 100000000;

  sulfateAttackTime_ = 1.0e10;
  leachTime_ = 1.0e10;
  beginAttackTime_ = 1.0e10;

  ///  The constructor initializes all the members to default values,
  ///  then launches the initial thermodynamic calculation, and sets
  ///  up the correspondences between GEM CSD phases and microstructure
  ///  phases.
  ///
  ///  All members are initialized to default values first, and all
  ///  vectors and maps are cleared.  The thermodynamic variables
  ///  are set to be consistent with neutral water at STP
  ///

  Eh_ = 0.0;
  // Default temperature [K]
  T_ = 298.0;
  // Default pressure in [Pa]
  P_ = 101325.0;
  waterG0Shift_ = 0.0;
  Vs_ = 1.0;
  Gs_ = 0.0;
  Ms_ = 0.0;
  verbose_ = verbose;
  jsonFormat_ = false;
  warning_ = warning;
  numMicroPhases_ = numGEMPhases_ = numSolutionPhases_ = 0;
  initScaledCementMass_ = scaledCementMass_ = 0;
  numMicroImpurities_ = 4;
  microPhaseName_.clear();
  stressPhaseName_.clear();
  porousPhaseName_.clear();
  microPhaseId_.clear();
  isKinetic_.clear();
  isParrotKilloh_.clear();
  isParrotKillohSize_ = 0;
  ICName_.clear();
  DCName_.clear();
  GEMPhaseName_.clear();
  numICs_ = numDCs_ = numGEMPhases_ = 0;
  microPhaseMembers_.clear();
  microPhaseMemberVolumeFraction_.clear();
  microPhaseDCMembers_.clear();
  growthTemplate_.clear();
  affinity_.clear();
  affinityInt_.clear();
  contactAngle_.clear();
  microPhaseWettingWeight_.clear();
  microPhaseWettingWeightInt_.clear();
  microPhasePoreVolumeFraction_.clear();
  microPhasePoreVolumeFractionInt_.clear();
  poreSizeDistribution_.clear();
  k2o_.clear();
  na2o_.clear();
  mgo_.clear();
  so3_.clear();
  // RdICId_.clear();
  // Rd_.clear();
  GEMPhaseStoich_.clear();
  GEMPhaseDCMembers_.clear();
  microPhaseDCPorosities_.clear();
  microPhaseIdLookup_.clear();
  ICIdLookup_.clear();
  DCIdLookup_.clear();
  GEMPhaseIdLookup_.clear();
  microPhaseToGEMPhase_.clear();
  DCStoich_.clear();
  DCCharge_.clear();
  ICClassCode_.clear();
  DCClassCode_.clear();
  GEMPhaseClassCode_.clear();

  GEMPhaseName_.clear();
  ICIdLookup_.clear();
  DCIdLookup_.clear();
  GEMPhaseIdLookup_.clear();
  microPhaseVolume_.clear();
  microPhaseMass_.clear();
  microPhaseMassDissolved_.clear();
  initialSolutionComposition_.clear();
  fixedSolutionComposition_.clear();
  gasSolidRatio_ = 0.0;
  initialGasComposition_.clear();
  fixedGasComposition_.clear();
  cementComponent_.clear();

  growingVectSA_.clear();
  shrinkingSA_.clear();
  volRatiosSA_.clear();

  color_.clear();
  // colorN_ used in initColorMap() and output files
  colorN_.clear();
  initColorMap();

  elasticModuli_.clear();
  initElasticModuliMap();

  SI_.clear();

  node_ = new TNode();

  ///
  /// Initialize the thermodynamic system for both hydrates and solution
  /// in order to initialize GEMPhaseVolume_
  ///

  char *cGEMfilename = const_cast<char *>(GEMfilename.c_str());
  std::clog << endl
            << "ChemicalSystem::Going into GEM_init (1) to read CSD file "
            << cGEMfilename << endl; // *-dat.lst

  /// Find out if the input data are in json format or in key-value format

  try {
    jsonFormat_ = isInputFormatJSON(cGEMfilename);

    ///
    /// GEM_init initializes the IPM and DCH data structures
    /// This function will read the IPM, DCH, and one or more DBRs
    /// The argument is type const char *, and is the name of the
    /// data.lst file with the names of the IPM,
    /// DCH, and root DBR file.
    ///
    /// Return values are :
    ///    0 if successful, and the node_ object will hold the data
    ///    1 if input file(s) were not found or are corrupt
    ///   -1 if internal memory allocation error occurred
    ///

    // if (jsonFormat_) {
    //     if (verbose) {
    //         std::clog << "Detected JSON input file format for "
    //              << "ChemicalSystem GEM data files" << endl;
    //         std::clog.flush();
    //     }
    //     getJSONFiles(cGEMfilename,json_dch,json_ipm,json_dbr);
    //     gemflag = node_->GEM_init(json_dch,json_ipm,json_dbr);
    // } else {
    //     if (verbose) {
    //         std::clog << "Detected key-value input file format for "
    //              << "ChemicalSystem GEM data files" << endl;
    //         std::clog.flush();
    //     }
    gemflag = node_->GEM_init(cGEMfilename);
    // }
  } catch (FileException fex) {
    throw fex;
  }

  if (gemflag == 1) {
    exmsg = "Bad return from GEM_init: " + GEMfilename + " missing or corrupt";
    throw GEMException("ChemicalSystem", "ChemicalSystem", exmsg);
  }
  if (gemflag == -1) {
    exmsg = "Bad return from GEM_init: internal memory allocation error";
    throw GEMException("ChemicalSystem", "ChemicalSystem", exmsg);
  }

  ///
  /// Determine the number of possible ICs, DCs, and phases from the
  /// GEM CSD input that was read by GEM-IPM during initialization
  ///

  numICs_ = static_cast<int>((node_->pCSD())->nIC);
  numDCs_ = static_cast<int>((node_->pCSD())->nDC);
  numGEMPhases_ = static_cast<int>((node_->pCSD())->nPH);
  numSolutionPhases_ = static_cast<int>((node_->pCSD())->nPS);

  DC_to_MPhID_.clear();
  DC_to_MPhID_.resize(numDCs_, -1);

  ///
  /// Knowing the dimensions, allocate the memory for all the arrays that
  /// must be created to store thermodynamic calculation results and communicate
  /// them to the microstructure
  ///

  try {
    exmsg = "ICMoles_";
    ICMoles_ = new double[numICs_];
    exmsg = "ICResiduals_";
    ICResiduals_ = new double[numICs_];
    exmsg = "ICChemicalPotential_";
    ICChemicalPotential_ = new double[numICs_];
    exmsg = "DCMoles_";
    DCMoles_ = new double[numDCs_];
    exmsg = "DCH0_";
    DCH0_ = new double[numDCs_];
    exmsg = "DCActivityCoeff_";
    DCActivityCoeff_ = new double[numDCs_];
    exmsg = "GEMPhaseMoles_";
    GEMPhaseMoles_ = new double[numGEMPhases_];
    exmsg = "solutPhaseMoles_";
    solutPhaseMoles_ = new double[numGEMPhases_];
    exmsg = "prevGEMPhaseMoles_";
    prevGEMPhaseMoles_ = new double[numGEMPhases_];
    exmsg = "GEMPhaseVolume_";
    GEMPhaseVolume_ = new double[numGEMPhases_];
    exmsg = "solutPhaseVolume_";
    solutPhaseVolume_ = new double[numGEMPhases_];
    exmsg = "prevGEMPhaseVolume_";
    prevGEMPhaseVolume_ = new double[numGEMPhases_];
    exmsg = "GEMPhaseMass_";
    GEMPhaseMass_ = new double[numGEMPhases_];
    exmsg = "solutPhaseMass_";
    solutPhaseMass_ = new double[numGEMPhases_];
    // exmsg = "prevGEMPhaseMass_";
    // prevGEMPhaseMass_ = new double[numGEMPhases_];
    exmsg = "specificSurfaceArea_";
    specificSurfaceArea_ = new double[numGEMPhases_];
    exmsg = "carrier_";
    carrier_ = new double[numSolutionPhases_];
    exmsg = "DCUpperLimit_";
    DCUpperLimit_ = new double[numDCs_];
    exmsg = "DCLowerLimit_";
    DCLowerLimit_ = new double[numDCs_];
    exmsg = "pGEMPhaseStoich_";
    pGEMPhaseStoich_ = new double[numGEMPhases_ * numICs_];
    exmsg = "pSolidStoich_";
    pSolidStoich_ = new double[numICs_];
    exmsg = "pSolutPhaseStoich_";
    pSolutPhaseStoich_ = new double[numGEMPhases_ * numICs_];
    exmsg = "pSolutSolidStoich_";
    pSolutSolidStoich_ = new double[numICs_];
  } catch (bad_alloc &ba) {
    std::clog << endl << "Bad_alloc Exception Thrown:" << endl;
    std::clog << "    Details:" << endl;
    std::clog << "    Offending function ChemicalSystem::ChemicalSystem"
              << endl;
    std::clog << "    Error in allocating memory for array " << exmsg << endl;
    cerr << endl << "Bad_alloc Exception Thrown:" << endl;
    cerr << "    Details:" << endl;
    cerr << "    Offending function ChemicalSystem::ChemicalSystem" << endl;
    cerr << "    Error in allocating memory for array " << exmsg << endl;
    exit(1);
  }

  ///
  /// Attempt to run GEM with auto initial approximation (AIA)
  ///
  /// This starts the thermodynamic calculation and returns the results,
  /// including the ionic strength, pH, IC chemical potentials, DC moles, phase
  /// moles, phase volumes, and other results of the calculation.  All of these
  /// parameters are loaded into the THAMES vectors that keep track of these
  /// things, since, they were passed to the GEM calculation by reference.
  ///
  /// The argument is false if we wamt to use activity coefficients and
  /// speciation from a previous GEM_run, but is true if we want to use the
  /// activity coefficients and speciation stored in a DBR memory structure read
  /// from a DBR file
  ///
  /// Possible return values for nodeStatus_:
  ///    0 (NO_GEM_SOLVER): No GEM recalculation needed for node
  ///    1 (NEED_GEM_AIA) : Need GEM calc with LPP (auto initial approx, AIA)
  ///    2 (OK_GEM_AIA)   : OK after GEM calc with LPP AIA
  ///    3 (BAD_GEM_AIA)  : Not fully trusworthy result after calc with LPP AIA
  ///    4 (ERR_GEM_AIA)  : Failure (no result) in GEM calc with LPP AIA
  ///    5 (NEED_GEM_SIA) : Need GEM calc with no-LPP (smart initial approx,
  ///    SIA) 6 (OK_GEM_SIA)   : OK after GEM calc with SIA 7 (BAD_GEM_SIA)  :
  ///    Not fully trusworthy result after calc with SIA 8 (ERR_GEM_SIA)  :
  ///    Failure (no result) in GEM calc with SIA 9 (T_ERROR_GEM ) : Terminal
  ///    error (e.g., memory corruption). Need restart
  ///

  (node_->pCNode())->NodeStatusCH = NEED_GEM_AIA;
  if (verbose_) {
    std::clog << "ChemicalSystem::Constructor: Entering GEM_run (1) with node "
                 "status = "
              << nodeStatus_ << endl;
    std::clog.flush();
  }

  /// All ICs and DCs, etc. are zeroed out right now

  nodeStatus_ = node_->GEM_run(true);
  if (verbose_) {
    std::clog << "Done! nodeStatus is " << nodeStatus_ << endl;
    std::clog.flush();
  }

  if (!(nodeStatus_ == OK_GEM_AIA || nodeStatus_ == OK_GEM_SIA)) {
    bool dothrow = false;
    cerr << "ERROR: Call to GEM_run in ChemicalSystem constructor had an "
            "issue..."
         << endl;
    cerr << "       nodeStatus_ = " << nodeStatus_;
    switch (nodeStatus_) {
    case NEED_GEM_AIA:
      exmsg = " Need GEM calc with auto initial approx (AIA)";
      std::clog << exmsg << endl;
      dothrow = true;
      break;
    case BAD_GEM_AIA:
      exmsg = " Untrustworthy result with auto initial approx (AIA)",
      std::clog << exmsg << endl;
      dothrow = true;
      break;
    case ERR_GEM_AIA:
      exmsg = " Failed result with auto initial approx (AIA)";
      std::clog << exmsg << endl;
      dothrow = true;
      break;
    case NEED_GEM_SIA:
      exmsg = " Need GEM calc with smart initial approx (SIA)";
      dothrow = true;
      break;
    case BAD_GEM_SIA:
      exmsg = " Untrustworthy result with smart initial approx (SIA)";
      std::clog << exmsg << endl;
      dothrow = true;
      break;
    case ERR_GEM_SIA:
      exmsg = " Failed result with smart initial approx (SIA)";
      std::clog << exmsg << endl;
      dothrow = true;
      break;
    case T_ERROR_GEM:
      exmsg = " Terminal GEM error; need restart";
      std::clog << exmsg << endl;
      dothrow = true;
      break;
    case NO_GEM_SOLVER:
      exmsg = " No GEM recalculation needed for node";
      std::clog << exmsg << endl;
      dothrow = false;
      break;
    }
    if (dothrow) {
      throw GEMException("ChemicalSystem", "Constructor", exmsg);
    }
  }

  if (verbose_) {
    std::clog << "ChemicalSystem::Constructor: Entering GEM_restore_MT (1) ... "
              << endl;
    std::clog.flush();
  }

  ///
  /// Next call passes (copies) the GEMS3K input data from the DBR structure.
  /// This is useful after the GEM_init and GEM_run() calls to initialize the
  /// arrays that keep the chemical data for all the nodes (one node in most
  /// cases)
  ///
  /// This function returns nothing and appears unable of throwing exceptions
  /// @todo Check carefully whether this function can throw an exception
  ///

  ///
  /// GEMS treats a temperature within Ttol of a lookup grid point as BEING
  /// that grid point, and then uses that point's G0, H0, S0, V0 and Cp
  /// directly instead of interpolating (check_grid_T; DC_LoadThermodynamicData).
  /// The DCH files ship with Ttol = 1 K on a 2 K grid, so every temperature
  /// except the exact midpoints snapped to a neighbour up to 1 K away: a run
  /// at 297.0 K got 296.15 K data. A rounding-sized tolerance keeps exact grid
  /// temperatures on the grid and interpolates everything else. Set here, not
  /// in the data file, so that every copy of the DCH (each operation folder
  /// holds its own, including older ones) behaves the same.
  ///

  node_->pCSD()->Ttol = GEMS_GRID_T_TOLERANCE;

  node_->GEM_restore_MT(nodeHandle_, nodeStatus_, T_, P_, Vs_, Ms_,
                        &ICMoles_[0], &DCUpperLimit_[0], &DCLowerLimit_[0],
                        &specificSurfaceArea_[0]);

  if (verbose_) {
    std::clog << "Done!" << endl;
    std::clog << "ChemicalSystem::Constructor: Entering GEM_to_MT (1) ... "
              << endl;
    std::clog.flush();
  }

  ///
  /// Next call retrieves the GEMIPM chemical speciation calculation
  /// results from the DBR structure instance into memory provided by
  /// the THAMES code.  The dimensions and ordering of the arrays must
  /// correspond to those in currently existing DCH memory structure
  ///

  node_->GEM_to_MT(nodeHandle_, nodeStatus_, iterDone_, Vs_, Ms_, Gs_, Hs_,
                   ionicStrength_, pH_, pe_, Eh_, &ICResiduals_[0],
                   &ICChemicalPotential_[0], &DCMoles_[0], &DCActivityCoeff_[0],
                   &GEMPhaseMoles_[0], &GEMPhaseVolume_[0], &GEMPhaseMass_[0],
                   &pGEMPhaseStoich_[0], &carrier_[0], &specificSurfaceArea_[0],
                   &pSolidStoich_[0]);

  /// At this point all the IC moles and DC moles have the values that
  /// are loaded in the <bIC> vector of the DBR file.

  /// The results of the thermodynamic calculation are now known, and
  /// the constructor can cast them into appropriate units and set up
  /// the data structure to make correspondences between GEM and microstructure
  ///
  /// Convert all IC and DC molar masses from kg/mol to g/mol
  ///

  // for (i = 0; i < numDCs_; i++) {
  //   DCMolesDBR_.push_back(DCMoles_[i]);
  // }

  ICMolarMass_.resize(numICs_, 0.0);
  icmolarmass = (node_->pCSD())->ICmm;
  for (i = 0; i < numICs_; i++) {
    // Convert to g per mole
    ICMolarMass_[i] = (1000.0 * static_cast<double>(*icmolarmass));
    icmolarmass++;
  }
  DCMolarMass_.resize(numDCs_, 0.0);
  dcmolarmass = (node_->pCSD())->DCmm;
  for (i = 0; i < numDCs_; i++) {
    // Convert to g per mole
    DCMolarMass_[i] = (1000.0 * static_cast<double>(*dcmolarmass));
    dcmolarmass++;
  }

  /// Get the molar enthalpy of each DC component

  for (i = 0; i < numDCs_; i++) {
    DCH0_[i] = node_->DC_H0(i, P_, T_);
  }

  int maxICnameLength = node_->getMaxICnameLength();
  int maxDCnameLength = node_->getMaxDCnameLength();
  int maxPHnameLength = node_->getMaxPHnameLength();

  string string1;
  for (i = 0; i < numICs_; i++) {
    string1 = node_->xCH_to_IC_name(i);
    if (static_cast<int>(string1.length()) >= maxICnameLength)
      string1.resize(maxICnameLength);
    if (verbose_) {
      std::clog << "IC number " << i << " is " << string1 << endl;
    }
    ICName_.push_back(string1);
    ICIdLookup_.insert(make_pair(string1, i));
  }
  for (i = 0; i < numDCs_; i++) {
    string1 = node_->xCH_to_DC_name(i);
    if (static_cast<int>(string1.length()) >= maxDCnameLength)
      string1.resize(maxDCnameLength);
    if (verbose_) {
      std::clog << "DC number " << i << " is " << string1 << endl;
    }
    DCName_.push_back(string1);
    DCIdLookup_.insert(make_pair(string1, i));
  }
  for (int i = 0; i < numGEMPhases_; i++) {
    string1 = node_->xCH_to_Ph_name(i);
    if (static_cast<int>(string1.length()) >= maxPHnameLength)
      string1.resize(maxPHnameLength);
    if (verbose_) {
      std::clog << "PH number " << i << " is " << string1 << endl;
    }
    GEMPhaseName_.push_back(string1);
    GEMPhaseIdLookup_.insert(make_pair(string1, i));
  }

  ///
  /// Set up the stoichiometry matrix for dependent components (DCs) in terms
  /// of independent components (ICs).  This is the GEM CSD A matrix
  ///

  vector<double> scplaceholder;
  scplaceholder.clear();
  scplaceholder.resize(numICs_, 0);
  DCStoich_.resize(numDCs_, scplaceholder);
  DCCharge_.resize(numDCs_, 0.0);
  amat = (node_->pCSD())->A;
  for (i = 0; i < numDCs_; i++) {
    for (j = 0; j < numICs_; j++) {
      DCStoich_[i][j] = static_cast<double>(*amat);
      amat++;
    }
    DCCharge_[i] = static_cast<double>(DCStoich_[i][numICs_ - 1]);
  }

  ///
  /// Set up the stoichiometry and molar masses of the GEM CSD phases
  ///

  setPGEMPhaseStoich();
  setGEMPhaseStoich();

  ///
  /// Normally we can call setGEMPhaseMass() to read in the GEM phase masses
  /// from the GEM CSD, but this first time we have to do it manually
  /// because the units are converted from kg to g and this will mess
  /// up the assignment of the prevGEMPhaseMass_ values, which would still be
  /// in kg if we called the setGEMPhaseMass() function.
  ///

  for (int i = 0; i < numGEMPhases_; i++) {
    GEMPhaseMass_[i] =
        static_cast<double>(node_->Ph_Mass(i) * 1000.0); // in g, not kg
    // prevGEMPhaseMass_[i] =
    //     static_cast<double>(node_->Ph_Mass(i) * 1000.0); // in g, not kg
  }

  setGEMPhaseVolume();
  setGEMPhaseMolarMass();

  ///
  /// Set up the class codes for ICs, DCs, and phases, based on the type of
  /// component they are.
  ///
  ///   IC class codes:
  ///       e = element
  ///       h = hydrogen
  ///       o = oxygen
  ///       a = Nit
  ///       z = Zz (charge)
  ///
  ///   DC class codes:
  ///       G = gas
  ///       I,M,J,O = solid components
  ///       W = water (solvent)
  ///       T = H^+
  ///       S = solute in electrolyte
  ///
  ///   Phase class codes:
  ///       a = aqueous solution
  ///       g = gas mixture
  ///       s = solid

  ICClassCode_.resize(numICs_, ' ');
  cc = (node_->pCSD())->ccIC;
  for (i = 0; i < numICs_; i++) {
    ICClassCode_[i] = *cc;
    cc++;
  }

  DCClassCode_.resize(numDCs_, ' ');
  cc = (node_->pCSD())->ccDC;
  for (i = 0; i < numDCs_; i++) {
    DCClassCode_[i] = *cc;
    cc++;
  }

  GEMPhaseClassCode_.resize(numGEMPhases_, ' ');
  cc = (node_->pCSD())->ccPH;
  for (int i = 0; i < numGEMPhases_; i++) {
    GEMPhaseClassCode_[i] = *cc;
    cc++;
  }

  if (verbose_) {
    std::clog << "ChemicalSystem::Constructor after GEM_run" << endl;
    std::clog << "    Number of ICs = " << getNumICs() << endl;
    for (int i = 0; i < getNumICs(); ++i) {
      std::clog << "        " << getICName(i) << ": " << getICMoles(i)
                << " moles" << endl;
    }
    // std::clog << endl;
    // std::clog << "    Number of DCs = " << chemSys_->getNumDCs() << endl;
    // for (int i = 0; i < chemSys_->getNumDCs(); ++i) {
    // std::clog << "        " << chemSys_->getDCName(i) << ": "
    // << chemSys_->getDCMoles(i) << " moles" << endl;
    // }
    std::clog << endl;
    std::clog.flush();
  }

  ///
  /// Begin parsing the chemistry input JSON file
  ///

  string msg;
  string jsonext = ".json";
  size_t foundjson = jsonFileName.find(jsonext);
  try {
    if (foundjson != string::npos) {
      parseDoc(jsonFileName);

      // Apply elastic moduli overrides from simparams.json
      // This MUST be called after parseDoc() has populated
      // elasticModuliFromJSON_
      applyElasticModuliFromJSON();

      microPhaseVolume_.resize(numMicroPhases_, 0.0);
      microPhaseMass_.resize(numMicroPhases_, 0.0);
      microPhaseWettingWeight_.resize(numMicroPhases_, 0.0);
      microPhaseWettingWeightInt_.resize(numMicroPhases_, 0);
      microPhasePoreVolumeFraction_.resize(numMicroPhases_, 0.0);
      microPhasePoreVolumeFractionInt_.resize(numMicroPhases_, 0);
      if (verbose_) {
        std::clog << " Setting microPhaseMass size to " << numMicroPhases_
                  << endl;
        std::clog.flush();
      }
      microPhaseMassDissolved_.resize(numMicroPhases_, 0.0);
    } else {
      msg = "Not a JSON file";
      throw FileException("ChemicalSystem", "ChemicalSystem", jsonFileName,
                          msg);
    }
  } catch (FileException fex) {
    throw fex;
  } catch (DataException dex) {
    throw dex;
  }

  ///
  /// Set up the porosities for VOID and ELECTROLYTE microPhases
  ///

  electrolyteWettingWeightInt_ = convFactDbl2IntPor_;
  voidWettingWeightInt_ = 0;
  microPhaseWettingWeight_[0] = 0.0; // VOID
  microPhaseWettingWeightInt_[0] = voidWettingWeightInt_;
  microPhaseWettingWeight_[1] = 1.0; // ELECTROLYTE
  microPhaseWettingWeightInt_[1] = electrolyteWettingWeightInt_;

  /// A VOID voxel wets nothing (porosity 0 above, which doubles as the wmc
  /// weight) but is entirely pore space, so its pore-volume fraction is 1.
  /// See microPhasePoreVolumeFraction_ for why the two must differ.
  microPhasePoreVolumeFraction_[0] = 1.0; // VOID
  microPhasePoreVolumeFractionInt_[0] = convFactDbl2IntPor_;
  microPhasePoreVolumeFraction_[1] = 1.0; // ELECTROLYTE
  microPhasePoreVolumeFractionInt_[1] = electrolyteWettingWeightInt_;

  ///
  /// Set up the main map that correlates microstructure phases with GEM CSD
  /// phases
  ///

  initMicroVolume_ = 0.0;
  // microPhaseBelongsToCement_.resize(numMicroPhases_,false);
  for (int i = 0; i < numMicroPhases_; i++) {
    microPhaseToGEMPhase_.insert(
        make_pair(static_cast<int>(i), microPhaseMembers_[i]));
  }

  ///
  /// Set up the vector of saturation indices for each GEM phase.
  /// This determines the driving force for growth and is also used in
  /// calculations of the crystallization pressure during external sulfate
  /// attack

  // setSI();

  isDCKinetic_.clear();
  isDCKinetic_.resize(numDCs_, false);

  microPhaseSI_.clear();
  microPhaseSI_.resize(numMicroPhases_, 0.0);

  waterDCId_ = getDCId("H2O@");
  waterMolarMass_ = getDCMolarMass(waterDCId_);
  waterMolarVol_ = getDCMolarVolume(waterDCId_);

  aliteDCId_ = getDCId(AliteDCName);
  beliteDCId_ = getDCId(BeliteDCName);
  aluminateDCId_ = getDCId(AluminateDCName);
  ferriteDCId_ = getDCId(FerriteDCName);

  // std::clog << endl << "ChemicalSystem::ChemicalSystem - affinities :" <<
  // endl; for (int i = FIRST_SOLID; i < numMicroPhases_; i++) {
  //   std::clog << endl << "    affinity for i = " << i << endl;
  //   for (int j = FIRST_SOLID; j < numMicroPhases_; j++) {
  //     std::clog << "  " << j << " / " << affinity_[i][j] << " / "
  //          << affinityInt_[i][j] << " / " << contactAngle_[i][j] << endl;
  //   }
  //   std::clog << endl;
  // }
  // std::clog << " exit chemsys" << endl; exit(0);

  // checkChemSys();

  writeSatElectrolyteGasConditions();

  if (testDCinSimparamsFile_) { // for test of simparams.json
    DCBelongsToSystem_.clear();
    DCBelongsToSystem_.resize(numDCs_, false);
    unknownDC_.clear();
    int size;
    for (int i = ELECTROLYTEID; i < numMicroPhases_; i++) {
      size = microPhaseDCMembers_[i].size();
      // std::clog << endl << " i = " << i << "   size = " << size << endl;
      for (int j = 0; j < size; j++) {
        // std::clog << "     j = " << j << "   microPhaseDCMembers_[" << i <<
        // "]["
        // << j << "] = "
        //      << std::setw(3) << std::right << microPhaseDCMembers_[i][j] << "
        //      DCName_ = "
        //      << DCName_[microPhaseDCMembers_[i][j]] << endl;
        DCBelongsToSystem_[microPhaseDCMembers_[i][j]] = true;
      }
    }

    std::clog
        << endl
        << endl
        << "ChemicalSystem::ChemicalSystem - these DCs belong to the system: "
        << endl;
    int ii = -1;
    for (int i = 0; i < numDCs_; i++) {
      // std::clog << "*** i = " << i << "   DCBelongsToSystem_[" << i << "] = "
      // << DCBelongsToSystem_[i] << endl;
      if (DCBelongsToSystem_[i]) {
        ii++;
        std::clog << "   ii = " << ii << "   DCId = " << i << "   DCMoles_["
                  << i << "] = " << DCMoles_[i] << "   DCName_[" << i
                  << "] = " << DCName_[i] << endl;
      }
    }
  }

  totVolPors_ = 0.0;

  keepDCLowerLimit_.clear();
  keepDCLowerLimit_.resize(numDCs_, 0);
}

bool ChemicalSystem::isInputFormatJSON(const char *masterFileName) {
  ifstream in(masterFileName);
  if (!in) {
    throw FileException("ChemicalSystem", "isInputFormatJSON", masterFileName,
                        "Could not open");
  }

  string filetypeflag;
  if (in.peek() != EOF) {
    in >> filetypeflag;
  } else {
    throw FileException("ChemicalSystem", "isInputFormatJSON", masterFileName,
                        "Bad or corrupt format");
  }
  in.close();
  if (filetypeflag == "-j") {
    return true;
  }
  return false;
}

void ChemicalSystem::getJSONFiles(const char *masterFileName, string &dchName,
                                  string &ipmName, string &dbrName) {
  ifstream in(masterFileName);
  if (!in) {
    throw FileException("ChemicalSystem", "getJSONFiles", masterFileName,
                        "Could not open");
  }

  string filetypeflag;
  if (in.peek() != EOF) {
    in >> filetypeflag;
  } else {
    throw FileException("ChemicalSystem", "getJSONFiles", masterFileName,
                        "Bad or corrupt format");
  }
  if (in.peek() != EOF) {
    in >> dchName;
  } else {
    throw FileException("ChemicalSystem", "getJSONFiles", masterFileName,
                        "Bad or corrupt format");
  }
  if (in.peek() != EOF) {
    in >> ipmName;
  } else {
    throw FileException("ChemicalSystem", "getJSONFiles", masterFileName,
                        "Bad or corrupt format");
  }
  if (in.peek() != EOF) {
    in >> dbrName;
  } else {
    throw FileException("ChemicalSystem", "getJSONFiles", masterFileName,
                        "Bad or corrupt format");
  }

  /// Assuming that all the file names were read correctly, strip their quote
  /// marks

  dchName.erase(remove(dchName.begin(), dchName.end(), '"'), dchName.end());
  ipmName.erase(remove(ipmName.begin(), ipmName.end(), '"'), ipmName.end());
  dbrName.erase(remove(dbrName.begin(), dbrName.end(), '"'), dbrName.end());
}

vector<double> ChemicalSystem::getSolution(void) {
  ///
  /// Get IC moles for solution, which fully characterizes the
  /// composition of the aqueous solution
  ///

  double waterMass = DCMoles_[getDCId("H2O@")] * DCMolarMass_[getDCId("H2O@")];

  if (verbose_) {
    std::clog << "water mass is: " << waterMass << endl;
  }
  vector<double> tempICMoles;
  tempICMoles.clear();
  tempICMoles.resize(numICs_, 0.0);
  // std::clog << endl;
  for (int i = 0; i < numDCs_; i++) {
    char cc = getDCClassCode(i);
    if (cc == 'S' || cc == 'T' || cc == 'W') {
      // std::clog << "tempICMoles " << i <<  "    DCName_: " << DCName_[i] <<
      // endl;
      for (int j = 0; j < (numICs_ - 1); j++) {
        tempICMoles[j] += DCMoles_[i] * DCStoich_[i][j];
      }
    }
  }
  // std::clog << endl;

  /*
  for (int i = 0; i < numDCs_; i++) {
    char cc = getDCClassCode(i);
    if (cc == 'S' || cc == 'T') {
      double moles = node_->Get_cDC(i) * waterMass * 1.0e-3;
      for (int j = 0; j < (numICs_ - 1); j++) {
        tempICMoles[j] += moles * DCStoich_[i][j];
      }
    }
  }

  // Treat H2O separately

  double waterMoles = DCMoles_[getDCId("H2O@")];
  for (int j = 0; j < numICs_; j++) {
    if (ICName_[j] == "H")
      tempICMoles[j] += waterMoles * 2;
    if (ICName_[j] == "O")
      tempICMoles[j] += waterMoles;
  }
  */

  return tempICMoles;
}

void ChemicalSystem::parseDoc(const string &docName) {
  // Need to open the docName and scan it somehow for
  // phase names and id numbers

  PhaseData phaseData;

  /// Test for JSON existence and non-emptiness
  /// @todo Add a better JSON validity check.

  ifstream f(docName.c_str());
  if (!f.is_open()) {
    std::clog << "JSON parameter file not found" << endl;
    throw FileException("Controller", "parseDoc", docName, "File not found");
  }

  json data = json::parse(f);
  f.close();

  // Get an iterator to the root node of the JSON file
  json::iterator it = data.find("microstructure");

  // Determine whether there is an aggregate phase defined (special case)
  json::iterator aggit = it.value().find("aggregate_phase_id");
  AggregateId = -1;
  if (aggit != it.value().end()) {
    AggregateId = aggit.value();
    std::clog << "BINGO! Found aggregate id = " << AggregateId << endl;
  } else {
    std::clog << "AWW! No aggregate id found (value is " << AggregateId << ")"
              << endl;
  }
  std::clog.flush();
  // Done determining whether there is an aggregate phase defined

  json::iterator cdi = it.value().find("phases");

  map<string, int> phaseids;
  phaseids.clear();

  parseMicroPhaseNames(cdi, phaseids);

  ///
  /// Now start the iterator at the beginning and scan properly
  ///
  /// The file contains information about each microstructure
  /// phase that is defined, including the list of GEM CSD phases that
  /// are to be associated with that phase, the phase's internal porosity,
  /// dissolved impurities, and visualization properties.
  ///

  if (verbose_) {
    std::clog << "Back to the beginning to mine data from JSON file" << endl;
    std::clog.flush();
  }

  // Make "it" a json interator over the environment data object
  // to mine out the environmental (curing) input data
  it = data.find("environment");

  // Find saturation state
  cdi = it.value().find("saturated");
  int satstate = cdi.value();
  isSaturated_ = (satstate != 0) ? true : false;
  waterImbibedCommitted_ = 0.0;
  waterImbibedTrial_ = 0.0;

  ///
  /// Run temperature. GEM_restore_MT has already set T_ from the DBR file's
  /// <TK>, which every operation gets as one fixed copy at 298.15 K, so until
  /// now GEMS, the lattice and the report ran at 298.15 K whatever the
  /// simulation asked for, while the kinetic models (which read this same
  /// field themselves) used the requested temperature. The DBR value stands
  /// only if the field is absent.
  ///

  cdi = it.value().find("temperature");
  if (cdi != it.value().end()) {
    const double requestedT = cdi.value();
    const DATACH *dch = node_->pCSD();
    const double lowT = dch->TKval[0];
    const double highT = dch->TKval[dch->nTp - 1];
    if (requestedT < lowT || requestedT > highT) {
      std::ostringstream msg;
      msg << "environment.temperature = " << requestedT
          << " K is outside the thermodynamic database's range, " << lowT
          << " to " << highT << " K";
      throw DataException("ChemicalSystem", "parseDoc", msg.str());
    }
    T_ = requestedT;

    // DCH0_ was cached at the DBR temperature before this file was read.
    for (int i = 0; i < numDCs_; i++) {
      DCH0_[i] = node_->DC_H0(i, P_, T_);
    }
  }

  // See if electrolyte composition is specified
  cdi = it.value().find("electrolyte_conditions");
  if (cdi != it.value().end()) {
    try {
      parseSolutionComp(cdi);
    } catch (DataException dex) {
      throw dex;
    }
  }

  // See if gas composition is specified
  cdi = it.value().find("gas_conditions");

  if (cdi != it.value().end()) {
    try {
      parseGasComp(cdi);
    } catch (DataException dex) {
      throw dex;
    }
  }

  // Now make "it" a json interator over the "microstructure" object
  // to mine out the microstructure phase input data
  it = data.find("microstructure");

  // Find number of phase entries
  cdi = it.value().find("numentries");
  int testnumEntries = cdi.value();

  cdi = it.value().find("phases");

  try {
    parseMicroPhases(cdi, testnumEntries, phaseids, phaseData);
  } catch (FileException fex) {
    // fex.printException();
    throw fex;
    std::clog << endl;
  } catch (GEMException gex) {
    gex.printException();
    std::clog << endl;
  }

  return;
}

void ChemicalSystem::parseSolutionComp(const json::iterator cdi) {

  // Clear the associative map to initialize it
  fixedSolutionComposition_.clear();
  initialSolutionComposition_.clear();
  attackSolutionComposition_.clear();

  string testName, testCondition;
  double testConc;
  int testDCId;

  json::iterator p = cdi.value()[0].find("DCName");
  for (int i = 0; i < static_cast<int>(cdi.value().size()); ++i) {
    p = cdi.value()[i].find("DCname");
    // testName = p.value();
    testName = p.value().get<string>();
    testDCId = getDCId(testName);
    // Only add the data if this is a solution component
    if (DCClassCode_[testDCId] == 'S' || DCClassCode_[testDCId] == 'T') {
      p = cdi.value()[i].find("condition");
      // testCondition = p.value();
      testCondition = p.value().get<string>();
      p = cdi.value()[i].find("concentration");
      testConc = p.value();
      if (testCondition == "initial") {
        initialSolutionComposition_.insert(make_pair(testDCId, testConc));
      } else if (testCondition == "fixed") {
        fixedSolutionComposition_.insert(make_pair(testDCId, testConc));
      } else if (testCondition == "attack") {
        attackSolutionComposition_.insert(make_pair(testDCId, testConc));
      }
    }
  }

  // At this point all the composition constraints have been read
  // Make sure they have charge balance
  // Initial composositions apply only to time = 0, but fixed compositions
  // apply to time = 0 and all subsequent times.

  double totcharge, ioncharge, speciescharge;
  totcharge = 0.0;
  for (const auto &dc : initialSolutionComposition_) {
    ioncharge = (DCCharge_[dc.first]);
    speciescharge = (dc.second) * ioncharge;
    totcharge += speciescharge;
  }

  for (const auto &dc : fixedSolutionComposition_) {
    ioncharge = (DCCharge_[dc.first]);
    speciescharge = (dc.second) * ioncharge;
    totcharge += speciescharge;
  }
  if (abs(totcharge) > 1.0e-9) {
    throw DataException("ChemicalSystem", "parseSolutionComp",
                        "Electrolyte charge imbalance");
  }

  totcharge = 0.0;
  for (const auto &dc : attackSolutionComposition_) {
    totcharge += ((dc.second) * (DCCharge_[dc.first]));
    // std::clog << DCName_[dc.first]
    //      << ": Total initial charge so far = " << totcharge << endl;
  }
  if (abs(totcharge) > 1.0e-9) {
    throw DataException("ChemicalSystem", "parseSolutionComp",
                        "Attack electrolyte charge imbalance");
  }

  return;
}

void ChemicalSystem::parseGasComp(const json::iterator cdi) {
  // Clear the associative map to initialize it

  fixedGasComposition_.clear();
  initialGasComposition_.clear();
  attackGasComposition_.clear();

  string DCName, testCondition;
  double DCMoles;
  int DCId;

  json::iterator p = cdi.value().begin();
  for (int i = 0; i < static_cast<int>(cdi.value().size()); ++i) {
    p = cdi.value()[i].find("name");
    DCName = p.value();
    DCId = getDCId(DCName);
    // Only add the data if this is a gas component
    if (DCClassCode_[DCId] == 'G' || DCClassCode_[DCId] == 'V' ||
        DCClassCode_[DCId] == 'H' || DCClassCode_[DCId] == 'N') {
      p = cdi.value()[i].find("condition");
      testCondition = p.value();
      p = cdi.value()[i].find("moles");
      DCMoles = p.value();
      if (testCondition == "initial") {
        initialGasComposition_.insert(make_pair(DCId, DCMoles));
      } else if (testCondition == "fixed") {
        fixedGasComposition_.insert(make_pair(DCId, DCMoles));
      } else if (testCondition == "attack") {
        attackGasComposition_.insert(make_pair(DCId, DCMoles));
      }
    }
  }

  // At this point all the composition constraints have been read
  // Make sure they have charge balance

  double totcharge = 0.0;
  for (const auto &dc : initialGasComposition_) {
    totcharge += ((dc.second) * (DCCharge_[dc.first]));
    // std::clog << DCName_[dc.first]
    //      << ": Total initial charge so far = " << totcharge << endl;
  }
  if (abs(totcharge) > 1.0e-9) {
    throw DataException("ChemicalSystem", "parseGasComp",
                        "Initial gas charge imbalance");
  }

  totcharge = 0.0;
  for (const auto &dc : fixedGasComposition_) {
    totcharge += ((dc.second) * (DCCharge_[dc.first]));
    // std::clog << DCName_[dc.first] << ": Total fixed charge so far = " <<
    // totcharge
    //      << endl;
  }
  if (abs(totcharge) > 1.0e-9) {
    throw DataException("ChemicalSystem", "parseGasComp",
                        "Fixed gas charge imbalance");
  }

  totcharge = 0.0;
  for (const auto &dc : attackGasComposition_) {
    totcharge += ((dc.second) * (DCCharge_[dc.first]));
    // std::clog << DCName_[dc.first] << ": Total fixed charge so far = " <<
    // totcharge
    //      << endl;
  }
  if (abs(totcharge) > 1.0e-9) {
    throw DataException("ChemicalSystem", "parseGasComp",
                        "Attack gas charge imbalance");
  }

  return;
}

void ChemicalSystem::parseMicroPhaseNames(const json::iterator cdi,
                                          map<string, int> &phaseids) {

  json::iterator cii = cdi.value()[0].find("thamesname");
  string pname;
  int pid, cemcompval;
  bool cemComp;

  for (int pnum = 0; pnum < static_cast<int>(cdi.value().size()); ++pnum) {
    cii = cdi.value()[pnum].find("thamesname");
    pname = cii.value();
    cii = cdi.value()[pnum].find("id");
    pid = cii.value();
    if (verbose_) {
      std::clog << "    Phase name = " << pname << " with id " << pid << endl;
      std::clog.flush();
    }
    cii = cdi.value()[pnum].find("cement_component");
    cemcompval = cii.value();
    cemComp = (cemcompval == 1) ? true : false;
    phaseids.insert(make_pair(pname, pid));
    cementComponent_.push_back(cemComp);
  }
  return;
}

void ChemicalSystem::parseMicroPhases(const json::iterator cdi, int numEntries,
                                      map<string, int> phaseids,
                                      PhaseData &phaseData) {

  json::iterator p;
  for (int i = 0; i < static_cast<int>(cdi.value().size()); ++i) {

    phaseData.growthTemplate.clear();
    phaseData.affinity.clear();
    phaseData.affinityInt.clear();
    phaseData.contactAngle.clear();

    /// @note The affinity vector is always the same length, one entry for every
    /// microstructure phase, and the default value is zero (contactanglevalue =
    /// 180); for self-affinity (the growing phase and the template are the
    /// same) the default value is 1 (contactanglevalue = 0). Both, affinity and
    /// self-affinity can be modified supplying, in the simparams.json file, the
    /// desired values for the contact angle

    // f(th) = (2 - 3 cos(th) + (cos(th))^3)/4
    // f(th) : [0, 1]
    // f(th) = 0 when th = 0 (perfect wetting)
    // f(th) = 1 when th = 180° (dewetting)
    // affinity(th) = 1 - f(th)
    // affinity(th) = 1 when th = 0 (perfect wetting)
    // affinity(th) = 0 when th = 180° (dewetting)
    //
    phaseData.contactAngle.resize(numEntries, 180);
    phaseData.affinity.resize(numEntries, 0.0);
    phaseData.affinityInt.resize(numEntries, 0);
    phaseData.k2o = 0.0;
    phaseData.na2o = 0.0;
    phaseData.mgo = 0.0;
    phaseData.so3 = 0.0;
    phaseData.red = 0;
    phaseData.green = 0;
    phaseData.blue = 0;
    phaseData.gray = 0;

    phaseData.DCId.clear();
    phaseData.DCName.clear();
    phaseData.GEMPhaseId.clear();
    phaseData.GEMPhaseName.clear();
    phaseData.microPhaseDCPorosities.clear();

    phaseData.growingSA = -1;
    phaseData.shrinkingSA.clear();
    phaseData.volRatiosSA.clear();

    //  phaseData.RdId.clear();
    //  phaseData.RdVal.clear();
    phaseData.stressCalc = 0;
    phaseData.weak = 0;
    /// Solids carry load once bonded; VOID and ELECTROLYTE never do. A phase
    /// is excluded only by an explicit `rigidity.participates: false`.
    phaseData.rigidityParticipates =
        (phaseData.id == VOIDID || phaseData.id == ELECTROLYTEID) ? 0 : 1;

    // Initialize elastic moduli (will be loaded from JSON if available)
    phaseData.hasElasticData = false;
    phaseData.elastic_K = -1.0;
    phaseData.elastic_G = -1.0;

    /// @note This parsing ignores the kinetic data portion for each
    /// phase.  The kinetic data parsing is handled by the KineticModel class

    p = cdi.value()[i].find("id");
    phaseData.id = p.value();
    p = cdi.value()[i].find("thamesname");
    if (p != cdi.value()[i].end()) {
      phaseData.thamesName = p.value();
    } else {
      p = cdi.value()[i].find("microphasename");
      if (p != cdi.value()[i].end()) {
        phaseData.thamesName = p.value();
      } else {
        throw DataException("ChemicalSystem", "parseMicroPhases",
                            "Microstructure phase name not found");
      }
    }
    p = cdi.value()[i].find("gemphase_data");
    if (p != cdi.value()[i].end()) {
      try {
        parseGEMPhaseData(p, phaseData);
      } catch (DataException dex) {
        throw dex;
      }
    } else if (phaseData.id != VOIDID) {
      std::clog << "Microstructure phase " << phaseData.thamesName
                << " is not Void but has no GEM pahse data?" << endl;
      throw DataException("ChemicalSystem", "parseMicroPhases",
                          "No GEM phase data for a microstructure phase");
    } else {
      // This is a void phase, which hase porosity 1
      phaseData.microPhaseDCPorosities.push_back(1.0);
    }

    p = cdi.value()[i].find("poresize_distribution");
    if (p != cdi.value()[i].end()) {
      parsePoreSizeDistribution(p, phaseData);
    } else {
      double porositySum = 0.0;
      for (int i = 0;
           i < static_cast<int>(phaseData.microPhaseDCPorosities.size()); ++i) {
        porositySum += phaseData.microPhaseDCPorosities[i];
      }
      // If the porosity of this phase is greater than zero but we have NOT
      // been given a pore size distribution, we will assume that the phase
      // is either ELECTROLYTE or VOID voxel phase

      if (porositySum > 0.0) {
        struct PoreSizeData datarow;
        phaseData.poreSizeDist.clear();
        datarow.diam = 1000.0; // in nanometers assuming default voxel of 1
                               // micrometer
        datarow.volfrac = 1.0;
        datarow.volfracsat = 1.0;
        phaseData.poreSizeDist.push_back(datarow);
      }
    }
    if (phaseData.thamesName == CSHGEMName) {
      p = cdi.value()[i].find("gel_densification");
      if (p != cdi.value()[i].end())
        parseGelDensificationBlock(p);
    }
    p = cdi.value()[i].find("stresscalc");
    if (p != cdi.value()[i].end()) {
      phaseData.stressCalc = p.value();
    }
    p = cdi.value()[i].find("weak");
    if (p != cdi.value()[i].end()) {
      // Weak means the phase can be damaged by stress
      phaseData.weak = p.value();
    }
    p = cdi.value()[i].find("rigidity");
    if (p != cdi.value()[i].end()) {
      json::iterator pp = p.value().find("participates");
      if (pp != p.value().end()) {
        phaseData.rigidityParticipates = (pp.value() == true) ? 1 : 0;
      }
    }
    p = cdi.value()[i].find("display_data");
    if (p != cdi.value()[i].end()) {
      try {
        parseDisplayData(p, phaseData);
      } catch (DataException dex) {
        throw dex;
      }
    }
    p = cdi.value()[i].find("impurity_data");
    if (p != cdi.value()[i].end()) {
      try {
        parseImpurityData(p, phaseData);
      } catch (DataException dex) {
        throw dex;
      }
    }
    p = cdi.value()[i].find("interface_data");
    if (p != cdi.value()[i].end()) {
      try {
        parseInterfaceData(p, phaseids, phaseData);
      } catch (DataException dex) {
        throw dex;
      }
    }
    p = cdi.value()[i].find("sulfateAttack_data");
    if (p != cdi.value()[i].end()) {
      try {
        phaseData.growingSA = phaseData.id;
        parseSulfateAttackData(p, phaseids, phaseData);
      } catch (DataException dex) {
        throw dex;
      }
    }

    // Parse elastic moduli from simparams.json (optional)
    p = cdi.value()[i].find("elastic_data");
    if (p != cdi.value()[i].end()) {
      json::iterator pp = p.value().find("bulk_modulus_GPa");
      if (pp != p.value().end()) {
        phaseData.elastic_K = pp.value();
      }
      pp = p.value().find("shear_modulus_GPa");
      if (pp != p.value().end()) {
        phaseData.elastic_G = pp.value();
      }
      if (phaseData.elastic_K >= 0.0 && phaseData.elastic_G >= 0.0) {
        phaseData.hasElasticData = true;
        // Store in the JSON elastic moduli map
        elMod moduli;
        moduli.K = phaseData.elastic_K;
        moduli.G = phaseData.elastic_G;
        // Calculate E and nu from K and G
        // E = 9KG / (3K + G)
        // nu = (3K - 2G) / (2(3K + G))
        double denom = 3.0 * moduli.K + moduli.G;
        if (denom > 0.0) {
          moduli.E = 9.0 * moduli.K * moduli.G / denom;
          moduli.n = (3.0 * moduli.K - 2.0 * moduli.G) / (2.0 * denom);
        } else {
          moduli.E = 0.0;
          moduli.n = 0.0;
        }
        moduli.altName = phaseData.thamesName;
        elasticModuliFromJSON_[phaseData.thamesName] = moduli;
        if (verbose_) {
          std::clog << "  Loaded elastic moduli for " << phaseData.thamesName
                    << ": K=" << moduli.K << " GPa, G=" << moduli.G << " GPa"
                    << endl;
        }
      }
    }

    //    // Impurity partitioning data
    //    p = cdi.value()[pnum].find("Rd");
    //    if (p != cdi.value().end()) {
    //
    //      ///
    //      /// The data about partitioning of impurities among the hydration
    //      /// product phases as they grow are grouped within a complex
    //      /// field in the input
    //      /// file, so we have a special method to parse it.
    //      ///
    //      try {
    //        parseRdData(p, phaseData);
    //      }
    //    }

    // We have now found all the findable data for
    // this microstructure phase.  Time to process it

    if (phaseData.stressCalc > 0) {
      stressPhaseName_.push_back(phaseData.thamesName);
      stressPhaseId_.push_back(phaseData.id);
    }
    if (phaseData.weak > 0) {
      weakPhaseName_.push_back(phaseData.thamesName);
      weakPhaseId_.push_back(phaseData.id);
    }

    // Figure out if this is a porous phase or not
    // The criterion is that at least one of the constituent GEM phases
    // shall have at least one DC with porosity between 0.0 and 1.0

    bool done = false;
    for (int j = 0;
         j < static_cast<int>(phaseData.microPhaseDCPorosities.size()) && !done;
         ++j) {
      if (phaseData.microPhaseDCPorosities[j] > 0.0 &&
          phaseData.microPhaseDCPorosities[j] < 1.0) {
        porousPhaseName_.push_back(phaseData.thamesName);
        porousPhaseId_.push_back(phaseData.id);
        done = true;
      }
    }

    // Next is a lookup table that will return
    // the ordered list of DC porosities for a given microstructure phase id

    microPhaseDCPorosities_.insert(
        make_pair(phaseData.id, phaseData.microPhaseDCPorosities));

    phaseData.microPhaseDCPorosities.clear();

    microPhaseName_.push_back(phaseData.thamesName);
    microPhaseId_.push_back(phaseData.id);
    microPhaseIdLookup_.insert(make_pair(phaseData.thamesName, phaseData.id));

    double cs;
    for (int j = FIRST_SOLID; j < numEntries; j++) {
      if (j == phaseData.id && abs(phaseData.contactAngle[j] - 180.) < 1.e16) {
        phaseData.contactAngle[j] = 0;
      }
      cs = cos(phaseData.contactAngle[j] * Pi / 180.);
      phaseData.affinity[j] = 1.0 - (2. - 3 * cs + pow(cs, 3)) / 4.;
      phaseData.affinityInt[j] = phaseData.affinity[j] * convFactDbl2IntAff_;
    }
    affinity_.push_back(phaseData.affinity);
    affinityInt_.push_back(phaseData.affinityInt);
    contactAngle_.push_back(phaseData.contactAngle);

    /// Growth template is based on positive affinities only

    growthTemplate_.push_back(calcGrowthTemplate(phaseData.affinity));

    rigidityParticipates_.push_back(phaseData.rigidityParticipates > 0);
    poreSizeDistribution_.push_back(phaseData.poreSizeDist);
    if (verbose_) {
      std::clog << "Pushed pore size distribution data for phase "
                << phaseData.thamesName << endl;
      std::clog << "This phase distribution has "
                << phaseData.poreSizeDist.size() << " entries" << endl;
      std::clog << "Have now registered " << poreSizeDistribution_.size()
                << " PSDs" << endl;
      std::clog.flush();
    }
    phaseData.poreSizeDist.clear();
    grayscale_.push_back(phaseData.gray);
    color_.push_back(phaseData.colors);
    k2o_.push_back(phaseData.k2o);
    na2o_.push_back(phaseData.na2o);
    mgo_.push_back(phaseData.mgo);
    so3_.push_back(phaseData.so3);
    //  RdICId_.push_back(phaseData.RdId);
    //  Rd_.push_back(phaseData.RdVal);
    microPhaseMembers_.insert(make_pair(phaseData.id, phaseData.GEMPhaseId));
    microPhaseDCMembers_.insert(make_pair(phaseData.id, phaseData.DCId));

    int size = phaseData.DCId.size();
    for (int i = 0; i < size; i++) {
      DC_to_MPhID_[phaseData.DCId[i]] = phaseData.id;
    }

    if (phaseData.growingSA != -1) {
      int size = growingVectSA_.size();
      bool inVector = false;
      for (int i = 0; i < size; i++) {
        if (phaseData.growingSA == growingVectSA_[i]) {
          inVector = true;
          break;
        }
      }
      if (!inVector) {
        growingVectSA_.push_back(phaseData.growingSA);
        if (phaseData.shrinkingSA.size() > 0)
          shrinkingSA_.push_back(phaseData.shrinkingSA);
        if (phaseData.volRatiosSA.size() > 0)
          volRatiosSA_.push_back(phaseData.volRatiosSA);
      }
    }

    numMicroPhases_++;

    if (verbose_) {
      std::clog << "Parsed phase " << phaseData.thamesName << endl;
      std::clog.flush();
    }
  }
  return;
}

void ChemicalSystem::parseGelDensificationBlock(const json::iterator p) {
  // Expected JSON (every field optional):
  //   "gel_densification": {
  //     "enabled":   true,
  //     "a":         {"value": 0.901, "range": [...], "provenance": "..."},
  //     "b":         {"value": 0.411, ...},
  //     "rhoSolid":  {"value": 2.604, ...},
  //     "psiI_II":   {"value": 0.942, ...},
  //     "psiII_III": {"value": 0.426, ...}
  //   }

  auto readOptionalValue = [&](const std::string &key, double dflt) -> double {
    auto it = p.value().find(key);
    if (it == p.value().end())
      return dflt;
    auto v = it.value().find("value");
    if (v == it.value().end()) {
      throw DataException("ChemicalSystem", "parseGelDensificationBlock",
                          "gel_densification." + key + ".value not found");
    }
    return v.value().get<double>();
  };

  GelDensificationParameters g;
  auto en = p.value().find("enabled");
  if (en != p.value().end())
    g.enabled = en.value().get<bool>();
  g.a = readOptionalValue("a", g.a);
  g.b = readOptionalValue("b", g.b);
  g.rhoSolid = readOptionalValue("rhoSolid", g.rhoSolid);
  g.psiI_II = readOptionalValue("psiI_II", g.psiI_II);
  g.psiII_III = readOptionalValue("psiII_III", g.psiII_III);

  if (g.rhoSolid <= 1.0) {
    throw DataException("ChemicalSystem", "parseGelDensificationBlock",
                        "gel_densification.rhoSolid must exceed water");
  }
  if (!(0.0 < g.psiII_III && g.psiII_III < g.psiI_II && g.psiI_II <= 1.0)) {
    throw DataException("ChemicalSystem", "parseGelDensificationBlock",
                        "gel_densification needs 0 < psiII_III < psiI_II <= 1");
  }

  gelDensification_ = g;

  std::clog << "--->Parsed gel_densification for CSHQ: enabled="
            << g.enabled << ", a=" << g.a << ", b=" << g.b
            << ", rhoSolid=" << g.rhoSolid << ", psiI_II=" << g.psiI_II
            << ", psiII_III=" << g.psiII_III << endl;
}

void ChemicalSystem::parsePoreSizeDistribution(const json::iterator p,
                                               PhaseData &phaseData) {

  if (verbose_) {
    std::clog << "Reading Pore Size Distribution:" << endl;
    std::clog.flush();
  }

  double sum;
  struct PoreSizeData datarow;
  json::iterator pp;

  phaseData.poreSizeDist.clear();

  sum = 0.0;
  for (int i = 0; i < static_cast<int>(p.value().size()); ++i) {
    pp = p.value()[i].find("diameter");
    if (pp != p.value()[i].end()) {
      datarow.diam = pp.value();
      pp = p.value()[i].find("volumefraction");
      if (pp != p.value()[i].end()) {
        datarow.volfrac = pp.value();
        datarow.volfracsat = 1.0;
      } else {
        std::clog
            << "      WARNING: Malformed data row for pore size distribution "
            << "(no volume fraction)... assuming zero" << endl;
        std::clog.flush();
        datarow.volfrac = 0.0;
      }
      phaseData.poreSizeDist.push_back(datarow);
      sum += datarow.volfrac;
      if (verbose_) {
        // i++;
        // std::clog << "---> " << "   i = " << i << "   " << datarow.diam << "
        // , "
        // << datarow.volfrac << endl; std::clog.flush();
        std::clog << "---> " << datarow.diam << " , " << datarow.volfrac
                  << endl;
        std::clog.flush();
      }
    } else {
      std::clog
          << "      WARNING: Malformed data row for pore size distribution "
          << "(no diameter)... skipping" << endl;
      std::clog.flush();
    }
  }

  if (verbose_) {
    std::clog << "<---- sum = " << sum << "   phaseData.poreSizeDist.size() : "
              << phaseData.poreSizeDist.size() << endl;
    std::clog.flush();
  }

  return;
}

void ChemicalSystem::parseGEMPhaseData(const json::iterator p,
                                       PhaseData &phaseData) {
  int GEMPhaseId = 0;
  string mypstr;
  phaseData.GEMPhaseDCMembers.clear();
  phaseData.microPhaseDCPorosities.clear();
  // bool scrapeWaterDCs = false;

  json::iterator pp;

  for (int i = 0; i < static_cast<int>(p.value().size()); ++i) {
    pp = p.value()[i].find("gemphasename");
    if (pp != p.value()[i].end()) {
      mypstr = pp.value().get<string>();
      phaseData.GEMPhaseName.push_back(const_cast<char *>(mypstr.c_str()));
      // mypstr = pp.value();
      // phaseData.GEMPhaseName.push_back(mypstr);
      // if (mypstr == ElectrolyteGEMName) {
      //   scrapeWaterDCs = true;
      // } else {
      //   scrapeWaterDCs = false;
      // }
      // std::clog << endl
      //      << "GEM Phase name = " << mypstr // << endl;
      //      << ", scrapeWaterDCs = " << scrapeWaterDCs << endl;
      // std::clog.flush();
      //  Assign the global microstructure phase name associated with CSH
      if (mypstr == CSHGEMName) {
        CSHMicroName = phaseData.thamesName;
      }
      if (mypstr == MonocarbGEMName) {
        MonocarbMicroName = phaseData.thamesName;
      }
      if (mypstr == HydrotalcGEMName) {
        HydrotalcMicroName = phaseData.thamesName;
      }
      if (mypstr == AFTGEMName) {
        AFTMicroName = phaseData.thamesName;
      }
      // if (mypstr == MonosulfGEMName) {
      //   AFTMicroName = phaseData.thamesName;
      // }
      GEMPhaseId = getGEMPhaseId(mypstr);
      phaseData.GEMPhaseId.push_back(GEMPhaseId);
    } else {
      throw DataException("ChemicalSystem", "parseGEMPhaseData",
                          "No GEM phase name given");
    }

    pp = p.value()[i].find("gemdc");
    if (pp != p.value()[i].end()) {
      try {
        parseGEMPhaseDCData(pp, phaseData);
      } catch (DataException dex) {
        throw dex;
      }
    } else {
      throw DataException("ChemicalSystem", "parseGEMPhaseData",
                          "No GEM DCs specified");
    }
    GEMPhaseDCMembers_.insert(
        make_pair(GEMPhaseId, phaseData.GEMPhaseDCMembers));
  }
  return;
}

void ChemicalSystem::parseGEMPhaseDCData(const json::iterator pp,
                                         PhaseData &phaseData) {
  string mydcstr;
  // char *mydchar = const_cast<char *>(str.c_str());

  int dcid = 0;
  double porosity = 0.0;
  bool scrapeWaterDCs = false;
  phaseData.GEMPhaseDCMembers.clear();

  json::iterator ppp = pp.value().begin();
  for (int i = 0; i < static_cast<int>(pp.value().size()); ++i) {
    ppp = pp.value()[i].find("gemdcname");
    if (ppp != pp.value()[i].end()) {
      mydcstr = ppp.value().get<string>();
      phaseData.DCName.push_back(const_cast<char *>(mydcstr.c_str()));
      // std::clog << "Phase " << phaseData.thamesName << " found DC " <<
      // mydcstr
      //     << endl;
      // if (mydcstr == AFTDCName) {
      //   AFTMicroName = phaseData.thamesName;
      // }
      if (mydcstr == MonosulfDCName) {
        MonosulfMicroName = phaseData.thamesName;
      }
      if (!scrapeWaterDCs || mydcstr == WaterDCName) {
        // Only for aqueous solution, we keep only the water DC,
        // not all the dissolved components
        dcid = getDCId(mydcstr);
        phaseData.DCId.push_back(dcid);
        phaseData.GEMPhaseDCMembers.push_back(dcid);
        // std::clog << "    GEM DC id = " << dcid // << endl;
        //     << ", scrapeWaterDCs = " << scrapeWaterDCs << endl;
      }
      // Make certain that there will be a porosity associated
      // with this DC
      if (phaseData.microPhaseDCPorosities.size() < phaseData.DCName.size()) {
        phaseData.microPhaseDCPorosities.push_back(0.0);
      }
    } else {
      throw DataException("ChemicalSystem", "parseGEMPhaseDCData",
                          "No DC name given");
    }

    ppp = pp.value()[i].find("gemdcporosity");
    if (ppp != pp.value()[i].end()) {
      porosity = ppp.value();
      // Make certain that there will be a porosity associated
      // with this DC
      if (phaseData.microPhaseDCPorosities.size() < phaseData.DCName.size()) {
        phaseData.microPhaseDCPorosities.push_back(porosity);
      } else {
        phaseData.microPhaseDCPorosities.at(
            phaseData.microPhaseDCPorosities.size() - 1) = porosity;
      }
    }
  }
  return;
}

void ChemicalSystem::parseDisplayData(const json::iterator p,
                                      PhaseData &phaseData) {

  int red, green, blue, gray;

  red = green = blue = gray = 0;
  bool rgbBool = false;

  json::iterator pp = p.value().find("red");
  if (pp != p.value().end()) {
    red = pp.value();
    rgbBool = true;
  }
  pp = p.value().find("green");
  if (pp != p.value().end()) {
    green = pp.value();
    rgbBool = true;
  }
  pp = p.value().find("blue");
  if (pp != p.value().end()) {
    blue = pp.value();
    rgbBool = true;
  }
  pp = p.value().find("gray");
  if (pp != p.value().end()) {
    gray = pp.value();
    rgbBool = true;
  }

  phaseData.colors.clear();
  phaseData.colors.push_back(red);
  phaseData.colors.push_back(green);
  phaseData.colors.push_back(blue);
  phaseData.gray = gray;

  float rgbfColor;

  if (rgbBool) {
    map<string, elemColor>::iterator it = colorN_.find(phaseData.thamesName);
    if (it != colorN_.end()) {
      colorN_[phaseData.thamesName].rgb[0] = red;
      colorN_[phaseData.thamesName].rgb[1] = green;
      colorN_[phaseData.thamesName].rgb[2] = blue;
      colorN_[phaseData.thamesName].gray = gray;

      colorN_[phaseData.thamesName].rgbf[0] =
          static_cast<float>(colorN_[phaseData.thamesName].rgb[0]) / 255.0;
      colorN_[phaseData.thamesName].rgbf[1] =
          static_cast<float>(colorN_[phaseData.thamesName].rgb[1]) / 255.0;
      colorN_[phaseData.thamesName].rgbf[2] =
          static_cast<float>(colorN_[phaseData.thamesName].rgb[2]) / 255.0;
      colorN_[phaseData.thamesName].grayf =
          static_cast<float>(colorN_[phaseData.thamesName].gray) / 255.0;

    } else {
      colorN_[phaseData.thamesName].colorId = colorN_.size();
      colorN_[phaseData.thamesName].altName = phaseData.thamesName;
      colorN_[phaseData.thamesName].rgb.push_back(red);
      colorN_[phaseData.thamesName].rgb.push_back(green);
      colorN_[phaseData.thamesName].rgb.push_back(blue);
      colorN_[phaseData.thamesName].gray = gray;

      rgbfColor = colorN_[phaseData.thamesName].rgb[0] / 255.0;
      colorN_[phaseData.thamesName].rgbf.push_back(rgbfColor);

      rgbfColor = colorN_[phaseData.thamesName].rgb[1] / 255.0;
      colorN_[phaseData.thamesName].rgbf.push_back(rgbfColor);

      rgbfColor = colorN_[phaseData.thamesName].rgb[2] / 255.0;
      colorN_[phaseData.thamesName].rgbf.push_back(rgbfColor);

      rgbfColor = colorN_[phaseData.thamesName].gray / 255.0;
      colorN_[phaseData.thamesName].grayf = rgbfColor;
    }
    // colorN_[phaseData.thamesName].rgbf[0] =
    //     static_cast<float>(colorN_[phaseData.thamesName].rgb[0]) / 255.0;
    // colorN_[phaseData.thamesName].rgbf[1] =
    //     static_cast<float>(colorN_[phaseData.thamesName].rgb[1]) / 255.0;
    // colorN_[phaseData.thamesName].rgbf[2] =
    //     static_cast<float>(colorN_[phaseData.thamesName].rgb[2]) / 255.0;
    // colorN_[phaseData.thamesName].grayf =
    //     static_cast<float>(colorN_[phaseData.thamesName].gray) / 255.0;
  }

  return;
}

void ChemicalSystem::parseImpurityData(const json::iterator p,
                                       PhaseData &phaseData) {

  json::iterator pp = p.value().begin();
  while (pp != p.value().end()) {
    if (pp.key() == "k2ocoeff") {
      phaseData.k2o = pp.value();
    }
    if (pp.key() == "na2ocoeff") {
      phaseData.na2o = pp.value();
    }
    if (pp.key() == "mgocoeff") {
      phaseData.mgo = pp.value();
    }
    if (pp.key() == "so3coeff") {
      phaseData.so3 = pp.value();
    }
    ++pp;
  }
  return;
}

void ChemicalSystem::parseInterfaceData(const json::iterator p,
                                        map<string, int> &phaseids,
                                        PhaseData &phaseData) {

  json::iterator pp = p.value().find("affinity");
  if (pp != p.value().end()) {
    try {
      parseAffinityData(pp, phaseids, phaseData);
    } catch (DataException dex) {
      throw dex;
    }
  }
  return;
}

void ChemicalSystem::parseAffinityData(const json::iterator pp,
                                       map<string, int> &phaseids,
                                       PhaseData &phaseData) {
  int testaftyid;
  double testangleval = 90.0;
  // map<string, int>::iterator it = phaseids.begin();
  string mystr("Null");

  json::iterator ppp;
  for (int i = 0; i < static_cast<int>(pp.value().size()); ++i) {
    ppp = pp.value()[i].find("affinityphase");
    if (ppp != pp.value()[i].end()) {
      mystr = ppp.value();
      map<string, int>::iterator it = phaseids.find(mystr);
      if (it != phaseids.end()) {
        testaftyid = it->second;
        ppp = pp.value()[i].find("contactanglevalue");
        if (ppp != pp.value()[i].end()) {
          testangleval = ppp.value();
          phaseData.contactAngle[testaftyid] = testangleval;
        }
      }
    } else {
      std::clog << "      WARNING: No valid substrate given... skipping"
                << endl;
      std::clog.flush();
    }
  }

  return;
}

void ChemicalSystem::parseSulfateAttackData(const json::iterator p,
                                            map<string, int> &phaseids,
                                            PhaseData &phaseData) {
  string myStr("Null");

  json::iterator pp;
  for (int i = 0; i < static_cast<int>(p.value().size()); ++i) {
    pp = p.value()[i].find("shrinkingMicroPhase");
    if (pp != p.value()[i].end()) {
      myStr = pp.value();
      map<string, int>::iterator it = phaseids.find(myStr);
      if (it != phaseids.end()) {
        phaseData.shrinkingSA.push_back(it->second);
        pp = p.value()[i].find("volumeRatio");
        if (pp != p.value()[i].end()) {
          phaseData.volRatiosSA.push_back(pp.value());
        }
      }
    }
  }
  return;
}

// void ChemicalSystem::parseRdData(const json::iterator p,
//                                  struct PhaseData &phaseData) {
//   int RdId;
//   double RdVal;
//
//   json::iterator pp = p.value().begin();
//   while (pp != p.value().end()) {
//     if (pp.key() == "Rdelement") {
//       string st(pp.value());
//       RdId = getICId(st);
//       phaseData.RdId.push_back(RdId);
//     }
//
//     if (pp.key() == "Rdvalue") {
//       RdVal = pp.value();
//       phaseData.RdVal.push_back(RdVal);
//     }
//     ++pp;
//   }
// }

ChemicalSystem::ChemicalSystem(const ChemicalSystem &obj) {

  ///
  /// This is a straightforward copy constructor
  /// Each member and vector is copied into the newly constructed object
  ///

  numMicroPhases_ = obj.getNumMicroPhases();
  numMicroImpurities_ = obj.getNumMicroImpurities();
  numICs_ = obj.getNumICs();
  numDCs_ = obj.getNumDCs();
  numGEMPhases_ = obj.getNumGEMPhases();
  numSolutionPhases_ = obj.getNumSolutionPhases();
  microPhaseName_ = obj.getMicroPhaseName();
  ICName_ = obj.getICName();
  DCName_ = obj.getDCName();
  GEMPhaseName_ = obj.getGEMPhaseName();
  GEMPhaseDCMembers_ = obj.getGEMPhaseDCMembers();
  microPhaseId_ = obj.getMicroPhaseId();
  isKinetic_ = obj.getIsKinetic();
  ICMoles_ = obj.getICMoles();
  DCMoles_ = obj.getDCMoles();
  ICMolarMass_ = obj.getICMolarMass();
  DCMolarMass_ = obj.getDCMolarMass();
  growthTemplate_ = obj.getGrowthTemplate();
  affinity_ = obj.getAffinity();
  affinityInt_ = obj.getAffinityInt();
  contactAngle_ = obj.getContactAngle();
  microPhaseMembers_ = obj.getMicroPhaseMembers();
  microPhaseMemberVolumeFraction_ = obj.getMicroPhaseMemberVolumeFraction();
  microPhaseDCMembers_ = obj.getMicroPhaseDCMembers();
  microPhaseWettingWeight_ = obj.getMicroPhaseWettingWeight();
  microPhaseWettingWeightInt_ = obj.getMicroPhaseWettingWeightInt();
  microPhasePoreVolumeFraction_ = obj.getMicroPhasePoreVolumeFraction();
  microPhasePoreVolumeFractionInt_ = obj.getMicroPhasePoreVolumeFractionInt();
  poreSizeDistribution_ = obj.getPoreSizeDistribution();
  k2o_ = obj.getK2o();
  na2o_ = obj.getNa2o();
  mgo_ = obj.getMgo();
  so3_ = obj.getSo3();
  // RdICId_ = obj.getRdICId();
  // Rd_ = obj.getRd();
  grayscale_ = obj.getGrayscale();
  color_ = obj.getColor();
  microPhaseIdLookup_ = obj.getMicroPhaseIdLookup();
  ICIdLookup_ = obj.getICIdLookup();
  DCIdLookup_ = obj.getDCIdLookup();
  GEMPhaseIdLookup_ = obj.getGEMPhaseIdLookup();
  microPhaseToGEMPhase_ = obj.getMicroPhaseToGEMPhase();
  ICClassCode_ = obj.getICClassCode();
  DCClassCode_ = obj.getDCClassCode();
  GEMPhaseClassCode_ = obj.getGEMPhaseClassCode();
  DCStoich_ = obj.getDCStoich();
  DCCharge_ = obj.getDCCharge();
  pGEMPhaseStoich_ = obj.getPGEMPhaseStoich();
  GEMPhaseStoich_ = obj.getGEMPhaseStoich();
  ICResiduals_ = obj.getICResiduals();
  ICChemicalPotential_ = obj.getICChemicalPotential();
  DCActivityCoeff_ = obj.getDCActivityCoeff();
  GEMPhaseMoles_ = obj.getGEMPhaseMoles();
  prevGEMPhaseMoles_ = obj.getPrevGEMPhaseMoles();
  GEMPhaseMass_ = obj.getGEMPhaseMass();
  // prevGEMPhaseMass_ = obj.getPrevGEMPhaseMass();
  GEMPhaseVolume_ = obj.getGEMPhaseVolume();
  prevGEMPhaseVolume_ = obj.getPrevGEMPhaseVolume();
  carrier_ = obj.getCarrier();
  specificSurfaceArea_ = obj.getSpecificSurfaceArea();
  DCLowerLimit_ = obj.getDCLowerLimit();
  DCUpperLimit_ = obj.getDCUpperLimit();
  /*
  node_ = obj.getNode();
  */
  T_ = obj.getTemperature();
  P_ = obj.getP();
  Vs_ = obj.getVs();
  Ms_ = obj.getMs();
  pH_ = obj.getPH();
  pe_ = obj.getPe();
  Eh_ = obj.getEh();
  ionicStrength_ = obj.getIonicStrength();
  Gs_ = obj.getGs();
  Hs_ = obj.getHs();
  nodeHandle_ = obj.getNodeHandle();
  nodeStatus_ = obj.getNodeStatus();
  iterDone_ = obj.getIterDone();
  microPhaseVolume_ = obj.getMicroPhaseVolume();
  microVolume_ = obj.getMicroVolume();
  initMicroVolume_ = obj.getInitMicroVolume();
  microPhaseMass_ = obj.getMicroPhaseMass();
  microPhaseMassDissolved_ = obj.getMicroPhaseMassDissolved();
  microVoidVolume_ = obj.getMicroVoidVolume();
  verbose_ = obj.getVerbose();
  warning_ = obj.getWarning();
}

ChemicalSystem::~ChemicalSystem(void) {
  ///
  /// Clear out the maps
  ///

  microPhaseIdLookup_.clear();
  DCIdLookup_.clear();
  ICIdLookup_.clear();
  GEMPhaseIdLookup_.clear();
  microPhaseToGEMPhase_.clear();

  ///
  /// Clear out the vectors
  ///

  microPhaseName_.clear();
  ICName_.clear();
  DCName_.clear();
  GEMPhaseName_.clear();
  microPhaseId_.clear();
  DCStoich_.clear();
  DCCharge_.clear();
  growthTemplate_.clear();
  affinity_.clear();
  affinityInt_.clear();
  contactAngle_.clear();
  microPhaseMembers_.clear();
  microPhaseMemberVolumeFraction_.clear();
  microPhaseMass_.clear();
  microPhaseMassDissolved_.clear();
  microPhaseDCMembers_.clear();
  microPhaseWettingWeight_.clear();
  microPhaseWettingWeightInt_.clear();
  microPhasePoreVolumeFraction_.clear();
  microPhasePoreVolumeFractionInt_.clear();
  poreSizeDistribution_.clear();
  k2o_.clear();
  na2o_.clear();
  mgo_.clear();
  so3_.clear();
  // RdICId_.clear();
  // Rd_.clear();
  grayscale_.clear();
  color_.clear();
  ICClassCode_.clear();
  DCClassCode_.clear();
  GEMPhaseClassCode_.clear();
  GEMPhaseStoich_.clear();

  ///
  /// Free up the dynamically allocated memory
  ///

  delete[] DCLowerLimit_;
  delete[] DCUpperLimit_;
  delete[] specificSurfaceArea_;
  // delete[] prevGEMPhaseMass_;
  delete[] prevGEMPhaseVolume_;
  delete[] prevGEMPhaseMoles_;
  delete[] GEMPhaseMass_;
  delete[] GEMPhaseVolume_;
  delete[] carrier_;
  delete[] GEMPhaseMoles_;
  delete[] DCActivityCoeff_;
  delete[] DCMoles_;
  delete[] DCH0_;
  delete[] ICChemicalPotential_;
  delete[] ICResiduals_;
  delete[] ICMoles_;
  delete[] pGEMPhaseStoich_;
  delete[] pSolidStoich_;
  delete[] pSolutSolidStoich_;
  delete[] solutPhaseMoles_;
  delete[] solutPhaseVolume_;
  delete[] solutPhaseMass_;
  delete[] pSolutPhaseStoich_;

  delete node_;
  node_ = NULL;
}

void ChemicalSystem::getPGEMPhaseStoich(void) {
  double *arout = new double[numICs_];
  for (int i = 0; i < numGEMPhases_; i++) {
    arout = node_->Ph_BC(i, arout);
    for (int j = 0; j < numICs_; j++) {
      pGEMPhaseStoich_[(i * numICs_) + j] = arout[j];
    }
  }
  delete[] arout;
}

void ChemicalSystem::getGEMPhaseStoich(void) {
  double minval = 0.0;
  GEMPhaseStoich_.clear();
  vector<double> vplace;
  vplace.clear();
  vplace.resize(numICs_, 0.0);
  GEMPhaseStoich_.resize(numGEMPhases_, vplace);
  int indexval, oval;
  for (int i = 0; i < numGEMPhases_; i++) {
    if (GEMPhaseName_[i] == "Electrolyte") {

      ///
      /// Normalize to one mole of oxygen
      ///

      oval = (i * numICs_) + getICId("O");
      if (pGEMPhaseStoich_[oval] > 0.0) {
        for (int j = 0; j < numICs_; j++) {
          indexval = (i * numICs_) + j;
          GEMPhaseStoich_[i][j] =
              (pGEMPhaseStoich_[indexval] / pGEMPhaseStoich_[oval]);
        }
      }
    } else {
      for (int j = 0; j < numICs_; j++) {
        indexval = (i * numICs_) + j;
        GEMPhaseStoich_[i][j] = (pGEMPhaseStoich_[indexval] / minval);
      }
    }
  }
}

void ChemicalSystem::writeChemSys(ofstream &out) {
  int j;

  ///
  /// First we will list details for the ICs
  ///
  out << "Simulation performed at: T = " << T_ << "K" << endl;
  out << "                         P = " << P_ << "Pa" << endl << endl;
  out << "Report on the Material Database" << endl;
  out << "-------------- ChemicalSystem -----------------" << endl << endl;
  out << endl << "List of Independent Components :" << endl;
  out << "numICs_ = " << numICs_ << endl;
  out << "IC_Id) ICName_[i] / ICClassCode_[i] / ICMolarMass_[i]" << endl;
  for (int i = 0; i < numICs_; i++) {
    out << i << ") Name: " << ICName_[i] << endl;
    out << "       classcode            : " << ICClassCode_[i] << endl;
    out << "       molar mass (g/mol)   : " << ICMolarMass_[i] << endl << endl;
  }

  out << endl << "List of Dependent Components:" << endl;
  out << "numDCs_ = " << numDCs_ << endl;
  out << "DC_Id) DCName_[i] / DCClassCode_[i] / DCMolarMass_[i] / "
         "node_->DCtoPh_DBR(i)"
      << endl;
  for (int i = 0; i < numDCs_; i++) {
    out << endl << i << ") Name: " << DCName_[i] << endl;
    out << "       classcode            : " << DCClassCode_[i] << endl;
    out << "       molar mass (g/mol)   : " << DCMolarMass_[i] << endl;
    out << "       molar volume (m3/mol): " << getDCMolarVolume(i) << endl;
    out << "       DBR index            : " << std::setw(3) << std::right
        << node_->DCtoPh_DBR(i)
        << " => GEM Phase    : " << GEMPhaseName_[node_->DCtoPh_DBR(i)] << endl;
    if (DC_to_MPhID_[i] != -1) {
      out << "       microPhaseId         : " << std::setw(3) << std::right
          << DC_to_MPhID_[i]
          << " => THAMES Phase : " << microPhaseName_[DC_to_MPhID_[i]] << endl;
    } else {
      out << "       microPhaseId         : " << std::setw(3) << std::right
          << DC_to_MPhID_[i] << " => THAMES Phase : no THAMES Phase !!!"
          << endl;
    }
  }

  out << endl << "List of GEM Phases:" << endl;
  out << "numGEMPhases_ = " << numGEMPhases_ << endl;
  out << "GEMPhase_Id) GEMPhaseName_[i] / GEMPhaseClassCode_[i]" << endl;
  for (int i = 0; i < numGEMPhases_; i++) {
    out << endl << i << ") Name: " << GEMPhaseName_[i] << endl;
    out << "        classcode: " << GEMPhaseClassCode_[i] << endl;
  }

  vector<int> compDC;
  out << endl << "List of Microstructure Phases (THAMES Phases):" << endl;
  out << "numMicroPhases_ = " << numMicroPhases_ << endl;
  out << "microPhase_Id) microPhaseName_[i] / microPhaseId_[i] / "
         "randomGrowth_[i] / affinity_[i][j] / growthTemplate_[i][j] / "
         "microPhaseWettingWeight_[i]"
      << endl;
  for (int i = 0; i < numMicroPhases_; i++) {
    out << endl << i << ") Name: " << microPhaseName_[i] << endl;
    out << "                     id: " << microPhaseId_[i] << endl;
    out << "               affinity: " << endl;
    for (j = 0; j < static_cast<int>(affinity_[i].size()); j++) {
      if (affinity_[i][j] != 0) {
        out << "                  affinity to " << j << ": " << affinity_[i][j]
            << "   " << microPhaseName_[j] << endl;
      } else {
        out << "                  affinity to " << j << "t: " << affinity_[i][j]
            << endl;
      }
    }
    out << "        growthTemplate:";
    if (growthTemplate_[i].size() != 0) {
      for (j = 0; j < static_cast<int>(growthTemplate_[i].size()); j++) {
        out << " " << growthTemplate_[i][j] << "("
            << microPhaseName_[growthTemplate_[i][j]] << ")";
      }
    } else {
      out << "  - no templates";
    }
    out << endl;
    out << "              porosity: " << microPhaseWettingWeight_[i] << endl;
    out << "            impurities: " << endl;
    out << "                  k2o_[i]: " << k2o_[i] << endl;
    out << "                 na2o_[i]: " << na2o_[i] << endl;
    out << "                  mgo_[i]: " << mgo_[i] << endl;
    out << "                  so3_[i]: " << so3_[i] << endl;
    compDC = getMicroPhaseDCMembers(i);
    out << "        DCs components:";
    if (compDC.size() != 0) {
      for (j = 0; j < static_cast<int>(compDC.size()); j++) {
        out << " " << compDC[j] << "(" << DCName_[compDC[j]] << ")";
      }
    } else {
      out << "  - no DC components";
    }
    out << endl;
  }

  out << endl << "        equivalence microPhaseId/DCId/GEMPhaseId:" << endl;
  for (int i = ELECTROLYTEID; i < numMicroPhases_; ++i) {
    // if (i >= 1) {
    int DCId = getMicroPhaseDCMembers(i, 0);
    int indDBR = node_->DCtoPh_DBR(DCId);

    out << endl
        << "   " << i << "\tmicroPhaseName_[i]: " << microPhaseName_[i] << endl;
    out << "          GEMPhaseId: " << indDBR
        << "\tGEMPhaseName_: " << GEMPhaseName_[indDBR] << endl;
    out << "          DCId      : " << DCId << "\tDCName_: " << DCName_[DCId]
        << endl;
    // }
  }

  return;
}

void ChemicalSystem::setMicroPhaseMass(const unsigned int idx,
                                       const double val) {
  try {
    microPhaseMass_.at(idx) = val;
  } catch (out_of_range &oor) {
    EOBException ex("ChemicalSystem", "setMicroPhaseMass", "microPhaseMass_",
                    microPhaseMass_.size(), idx);
    ex.printException();
    exit(1);
  }
  int DCId = 0;
  if (idx == ELECTROLYTEID) {
    DCId = getDCId("H2O@");
  } else if (idx != VOIDID) {
    DCId = getMicroPhaseDCMembers(idx, 0);
  }
  if (idx != VOIDID) {
    double v0 = node_->DC_V0(DCId, P_, T_);
    double dcmm = getDCMolarMass(DCId);
    if (dcmm < 1.0e-9) {
      FloatException fex("ChemicalSystem", "setMicroPhaseMass",
                         "Divide by zero (dcmm)");
      fex.printException();
      exit(1);
    }
    setMicroPhaseVolume(idx, (val * v0 / dcmm));
  }

  return;
}

void ChemicalSystem::calcMicroPhasePorosity(const unsigned int idx) {

  // No point in doing this if the phase is not present

  double porosity = 0.0;

  // Get the first GEM phase for this microstructure phase

  /// @todo Generalize calcMicroPhasePorosity so that we
  /// don't just check the first GEM Phase listed as part
  /// of this microstructure phase
  unsigned int gemphaseid = getMicroPhaseToGEMPhase(idx, 0);

  // Find all the DC ids for this GEM phase
  vector<int> DClist = getGEMPhaseDCMembers(gemphaseid);
  // Get the porosities for each DC in the microstructure phase
  int DClistSize = DClist.size();

  vector<double> DCporosities = getMicroPhaseDCPorosities(idx);

  if (verbose_) {
    std::clog << "ChemicalSystem::calcMicroPhasePorosity for "
              << microPhaseName_[idx] << endl;
    std::clog << "    This phase's GEM phase id = " << gemphaseid
              << " and volume = " << getMicroPhaseVolume(idx) << " m3" << endl;
    std::clog << "    The DC members for this GEM phase are:" << endl;
    for (int ii = 0; ii < DClistSize; ++ii) {
      std::clog << "        " << DClist[ii] << " (" << getDCName(DClist[ii])
                << ")" << endl;
      std::clog.flush();
    }
  }

  /// @todo Do we need to check that DClist and DCporosities are the same
  /// size?
  /// @todo Do we need to check that DClist and DCporosities are in the same
  /// order?
  /// @note I think this is already guaranteed when we parse the phase data

  // Loop over them one by one and get each one's volume and
  // subvoxel porosity.  Create a volume weighted average
  // of porosities

  /// @todo Will this work for voxel-scale porosity?  Conc will be molal

  double conc = 0.0; // Temporary variable for holding concentrations
                     // For solid phases this will be mole fraction

  int DCId = 0;
  double vol = 0.0;
  double sumvol = 0.0;
  double weightedporosities = 0.0;

  // JWB (2023-Apr-22) This algorithm works ONLY if there are no
  // solid solutions that are kinetic phases.  But THAMES is not
  // set up for that in all sorts of ways and this is not the
  // biggest of them.

  if (DClistSize == 1) {
    DCId = DClist[0];
    porosity = DCporosities[0];
    conc = 1.0;
    vol = conc * getDCMolarVolume(DCId);
    if (verbose_) {
      std::clog << "    " << getDCName(DCId) << " (" << DCId
                << ") concentration = " << conc << endl;
      std::clog << "    " << getDCName(DCId) << " (" << DCId
                << ") porosity = " << porosity << endl;
      std::clog << "    " << getDCName(DCId) << " (" << DCId
                << ") molarvolume = " << getDCMolarVolume(DCId) << endl;
      std::clog << "****" << endl;
      std::clog.flush();
    }
  } else {
    // int DClistSize = DClist.size();
    for (int i = 0; i < DClistSize; ++i) {
      DCId = DClist[i];
      conc = getDCConcentration(DCId);
      porosity = DCporosities[i];
      vol = conc * getDCMolarVolume(DCId);
      weightedporosities += (vol * porosity);
      sumvol += vol;
      if (verbose_) {
        std::clog << "    " << getDCName(DCId) << " (" << DCId
                  << ") concentration = " << conc
                  << "   DCMoles_ = " << DCMoles_[DCId] << endl;
        std::clog << "    " << getDCName(DCId) << " (" << DCId
                  << ") porosity = " << porosity << endl;
        std::clog << "    " << getDCName(DCId) << " (" << DCId
                  << ") molarvolume = " << getDCMolarVolume(DCId) << endl;
        std::clog << "****" << endl;
        std::clog.flush();
      }
    }
    if (sumvol > 0.0) {
      porosity = (weightedporosities / sumvol);
    } else {
      porosity = 0.0;
    }
    if (verbose_) {
      std::clog << "    " << microPhaseName_[idx]
                << " subvoxel porosity = " << porosity << endl;
      std::clog.flush();
    }
  }

  // setMicroPhaseWettingWeight(idx, porosity);

  int testPorInt;
  double testPorDbl = 0.0;

  ///
  /// C-S-H gel porosity follows the space available to it, not its
  /// composition (GelDensificationParameters.h). The composition-weighted
  /// value above stands only when this is switched off, or before the CSHQ
  /// solid holds any Si (no psi, and no GEMS solid density, to work from).
  ///

  if (microPhaseName_[idx] == CSHGEMName && gelDensification_.enabled) {
    const int gemId = static_cast<int>(gemphaseid);
    double siMoles = 0.0;
    double waterMoles = 0.0;
    const double psi = calcCSHPsi(gemId, siMoles, waterMoles);
    const double solidVolume = GEMPhaseVolume_[gemId];
    const double solidMass = GEMPhaseMass_[gemId];
    if (psi >= 0.0 && solidVolume > 0.0 && solidMass > 0.0) {
      const double waterDensity =
          DCMolarMass_[waterDCId_] / (getDCMolarVolume(waterDCId_) * 1.0e6);
      const double solidDensity = solidMass / (solidVolume * 1.0e6);
      // Target density from psi, then the envelope rule; see
      // densifiedGelPorosity in GelDensificationParameters.h.
      const double phi = densifiedGelPorosity(
          psi, solidDensity, waterDensity, solidVolume, cshSolidCommitted_,
          cshEnvelopeCommitted_, gelDensification_);

      cshSolidTrial_ = solidVolume;
      cshEnvelopeTrial_ = solidVolume / (1.0 - phi);

      if (verbose_) {
        std::clog << "    ChemicalSystem::calcMicroPhasePorosity - CSHQ: "
                  << "composition phi = " << porosity << ", psi = " << psi
                  << ", densified phi = " << phi << endl;
      }
      porosity = phi;
    }
  }

  testPorInt = porosity * convFactDbl2IntPor_;
  testPorDbl = testPorInt / static_cast<double>(convFactDbl2IntPor_);

  microPhaseWettingWeightInt_[idx] = testPorInt;
  microPhaseWettingWeight_[idx] = testPorDbl;

  /// For a solid phase the pore-volume fraction IS its sub-voxel porosity;
  /// only VOID and ELECTROLYTE make the two concepts diverge, and those are
  /// set once at construction and never recomputed here.
  microPhasePoreVolumeFractionInt_[idx] = testPorInt;
  microPhasePoreVolumeFraction_[idx] = testPorDbl;

  if (microPhaseName_[idx] == "CSHQ") {
    std::clog << "    ChemicalSystem::calcMicroPhasePorosity - "
              << microPhaseName_[idx]
              << " : microPhaseWettingWeight_ = " << microPhaseWettingWeight_[idx]
              << "    microPhaseWettingWeightInt_= " << microPhaseWettingWeightInt_[idx]
              << endl;
  }
  // microPhaseWettingWeight_[idx] = porosity;

  return;
}

int ChemicalSystem::calculateState(double time, bool isFirst = false,
                                   int cyc = 0) {

  /// used to check if all DCMoles_ have right values according to corresponding
  ///   DCUpperLimit_ & DCUpperLimit_
  // int ChemicalSystem::calculateState(double time, vector<int> updateDCId,
  //                                    vector<int> updatePHId,
  //                                    bool isFirst = false,
  //                                    int cyc = 0) {
  //
  // int updateDCIdSize = updateDCId.size();
  // vector<bool> resetIniDC(numDCs_, false);
  // static int timesLimitFailed_K = 0;
  // static int timesLimitFailed_nK = 0;
  // if (updateDCIdSize > 0)
  //   for(int i = 0; i < updateDCIdSize; i++) {
  //     resetIniDC[updateDCId[i]] = true;
  //   }

  string msg;

  vector<double> microPhaseVolumes = getMicroPhaseVolume();

  // Always use AIA (Automatic Initial Approximation) mode.
  // SIA mode was tried but caused E06IPM Main Descent failures
  // because large IC changes between cycles make the previous
  // solution a poor starting point.
  nodeStatus_ = NEED_GEM_AIA;

  for (int i = 0; i < numDCs_; i++) {
    if (keepDCLowerLimit_[i] > 0)
      DCLowerLimit_[i] = keepDCLowerLimit_[i];
  }

  ///
  /// Next function loads the input data for the THAMES node into the
  /// instance of the DBR structure.  This call precedes the GEM_run call
  ///
  /// This function returns nothing and appears to be incapable of throwing
  /// an exception.
  ///
  /// @todo Check carefully if this function can throw an exception
  ///
  /// @note MT in the function name stands for "mass transport", which is
  /// the generic designation given to the code that couples to GEMS, THAMES
  /// in this case.
  ///

  // if (timesGEMFailed_ == 0) // check!
  //   std::clog << endl
  //        << "  ChemicalSystem::calculateState - cyc = " << cyc << " : ENTER"
  //        << endl;

  compensateChargeMoles();

  bool doAttack = (time > beginAttackTime_) ? true : false;
  if (doAttack) {
    std::clog << endl
              << "  ChemicalSystem::calculateState - cyc = " << cyc
              << " : doAttack = " << doAttack << endl;

    DCLowerLimit_[aliteDCId_] = DCMoles_[aliteDCId_];
    DCLowerLimit_[beliteDCId_] = DCMoles_[beliteDCId_];
    DCLowerLimit_[aluminateDCId_] = DCMoles_[aluminateDCId_];
    DCLowerLimit_[ferriteDCId_] = DCMoles_[ferriteDCId_];
    DCUpperLimit_[aliteDCId_] = DCMoles_[aliteDCId_];
    DCUpperLimit_[beliteDCId_] = DCMoles_[beliteDCId_];
    DCUpperLimit_[aluminateDCId_] = DCMoles_[aluminateDCId_];
    DCUpperLimit_[ferriteDCId_] = DCMoles_[ferriteDCId_];
  }

  // Check and set chemical conditions on electrolyte and gas phase. Fixed
  // concentrations are not reset here, only after the solve: a reset now would
  // take away what the dissolving phases have just released, before it can form
  // products.
  if (doAttack)
    setElectrolyteComposition(doAttack);
  setGasComposition(doAttack);

  // Enforce minimum IC amounts (IC_FLOOR) on every cycle.
  // This prevents ICs from depleting to near-zero values that cause
  // numerical instability in GEMS Mass Balance Refinement (MBR).
  checkICMoles();

  if (verbose_) {
    std::clog << endl
              << endl
              << "ChemicalSystem::calculateState Entering GEM_from_MT cyc = "
              << cyc << "    time = " << time << endl;
    std::clog << "DCMoles:" << endl;
    for (int i = 0; i < numDCs_; ++i) {
      std::clog << "    " << i << "   " << DCName_[i] << ": " << DCMoles_[i]
                << ", [" << DCLowerLimit_[i] << ", " << DCUpperLimit_[i] << "]"
                << endl;
    }
    std::clog.flush();
    std::clog << "ICMoles:" << endl;
    for (int i = 0; i < numICs_; ++i) {
      std::clog << "    " << ICName_[i] << ": " << ICMoles_[i] << endl;
    }
    std::clog.flush();
    std::clog << "specificSurfaceArea_:" << endl;
    for (int i = 0; i < numGEMPhases_; ++i) {
      std::clog << "    " << GEMPhaseName_[i] << ": " << specificSurfaceArea_[i]
                << endl;
    }
    std::clog.flush();
  }

  ///
  /// Run GEM thermodynamic calculation.
  ///
  /// This starts the thermodynamic calculation and returns the results,
  /// including the ionic strength, pH, IC chemical potentials, DC moles,
  /// phase moles, phase volumes, and other results of the calculation.  All
  /// of these parameters are loaded into the THAMES vectors that keep track
  /// of these things, since, they were passed to the GEM calculation by
  /// reference.
  ///
  /// The argument is false if we want to use activity coefficients and
  /// speciation from a previous GEM_run, but is true if we want to use the
  /// activity coefficients and speciation stored in a DBR memory structure
  /// read from a DBR file
  ///
  /// For continuation problems (advancing timesteps), using the previous
  /// solution (SIA mode with false) gives a much better initial guess and
  /// helps the Mass Balance Refinement (MBR) algorithm converge.
  ///
  /// Possible return values for nodeStatus_:
  ///    0 (NO_GEM_SOLVER): No GEM recalculation needed for node
  ///    1 (NEED_GEM_AIA) : Need GEM calc with LPP (auto initial approx, AIA)
  ///    2 (OK_GEM_AIA)   : OK after GEM calc with LPP AIA
  ///    3 (BAD_GEM_AIA)  : Not fully trusworthy result after calc with LPP AIA
  ///    4 (ERR_GEM_AIA)  : Failure (no result) in GEM calc with LPP AIA
  ///    5 (NEED_GEM_SIA) : Need GEM calc with no-LPP (smart initial approx,
  ///    SIA) 6 (OK_GEM_SIA)   : OK after GEM calc with SIA 7 (BAD_GEM_SIA)  :
  ///    Not fully trusworthy result after calc with SIA 8 (ERR_GEM_SIA)  :
  ///    Failure (no result) in GEM calc with SIA 9 (T_ERROR_GEM ) : Terminal
  ///    error (e.g., memory corruption). Need restart
  ///

  // solveWithEquilibriumStops always uses true for AIA mode (fresh start from
  // DBR file each cycle)
  solveWithEquilibriumStops(time);

  if (isFirst) {
    for (int i = 0; i < numICs_; i++) {
      ICMoles_[i] = 0.0;
    }
  }

  if (!(nodeStatus_ == OK_GEM_AIA || nodeStatus_ == OK_GEM_SIA)) {
    bool dothrow = false;
    if (verbose_) {
      cerr << endl
           << "  ChemicalSystem::calculateState - GEM_run ERROR: nodeStatus_ = "
           << nodeStatus_ << endl;
    }
    switch (nodeStatus_) {
    case NEED_GEM_AIA:
      msg = "    Need GEM calc with auto initial approx (AIA)";
      cerr << msg << endl;
      dothrow = false;
      break;
    case BAD_GEM_AIA:
      timesGEMWarned_++;
      std::clog << endl
                << "    ChemicalSystem::calculateState - 0 - cyc = " << cyc
                << " : GEM_run OK (time = " << time
                << ") ->  GEM_run has failed " << timesGEMFailed_
                << " consecutive times before to find this solution "
                   "(timesGEMWarned_ = "
                << timesGEMWarned_ << ")" << endl;

      timesGEMFailed_ = 0;

      if (verbose_) {
        msg = "    Untrustworthy result with auto initial approx (AIA)";
        cerr << msg << endl;
      }
      dothrow = false;
      break;
    case ERR_GEM_AIA:
      // std::clog << "  ChemicalSystem::calculateState - cyc = " << cyc
      //      << " : GEM_run FAILED (ERR_GEM_AIA)" << endl;
      msg =
          "  ChemicalSystem::calculateState - Failed result with auto initial "
          "approx (AIA)";
      if (verbose_) {
        cerr << msg << ", GEMS failed " << timesGEMFailed_ << " times" << endl;
      }
      node_->GEM_print_ipm("IPM_dump.txt");
      timesGEMFailed_++;
      dothrow = (timesGEMFailed_ > maxGEMFails_) ? true : false;
      break;
    case NEED_GEM_SIA:
      msg = "    Need GEM calc with smart initial approx (SIA)";
      cerr << msg << endl;
      dothrow = false;
      break;
    case BAD_GEM_SIA:
      msg = "    Untrustworthy result with smart initial approx (SIA)";
      cerr << msg << endl;
      dothrow = false;
      break;
    case ERR_GEM_SIA:
      msg = "    ChemicalSystem::calculateState - Failed result with smart "
            "initial "
            "approx (SIA)";
      cerr << msg << ", GEMS failed " << timesGEMFailed_ << " times" << endl;
      node_->GEM_print_ipm("IPM_dump.txt");
      timesGEMFailed_++;
      dothrow = (timesGEMFailed_ > maxGEMFails_) ? true : false;
      break;
    case T_ERROR_GEM:
      msg = "    Terminal GEM error; need restart";
      cerr << msg << endl;
      dothrow = true;
      break;
    case NO_GEM_SOLVER:
      msg = "    No GEM recalculation needed for node";
      cerr << msg << endl;
      dothrow = false;
      break;
    }
    if (dothrow) {
      throw GEMException("ChemicalSystem", "calculateState", msg);
    }
  } else {
    // string finStrNodeStatus;
    // if (nodeStatus_ == 2) {
    //   finStrNodeStatus = "OK_GEM_AIA";
    // } else if (iniNodeStatus == 6) {
    //   finStrNodeStatus = "OK_GEM_SIA";
    // }
    // std::clog << endl <<"  ChemicalSystem::calculateState - for cyc = " <<
    // cyc << " : OK" << endl; std::clog << "    ChemicalSystem::calculateState
    // - initial nodeStatus_ = " << iniNodeStatus << " [" << iniStrNodeStatus <<
    // "]" << endl; std::clog << "    ChemicalSystem::calculateState - final
    // nodeStatus_   = " << nodeStatus_ << " [" << finStrNodeStatus << "]" <<
    // endl;

    std::clog << endl
              << "    ChemicalSystem::calculateState - 1 - cyc = " << cyc
              << " : GEM_run OK (time = " << time << ") ->  GEM_run has failed "
              << timesGEMFailed_
              << " consecutive times before to find this solution "
                 "(timesGEMWarned_ = "
              << timesGEMWarned_ << ")" << endl;

    // std::clog << "    ChemicalSystem::calculateState - solution for kinetic
    // controlled phases:" << endl; for (int i = 0; i < numMicroPhases_; i++) {
    //   if (isKinetic_[i]) {
    //     std::clog << "      i = " << std::setw(3) << std::right << i << " : "
    //     << std::setw(15) << std::left
    //          << microPhaseName_[i]
    //          << " => updated scaledMass (microPhaseMass_[i]) = " <<
    //          microPhaseMass_[i]
    //          << " , microPhaseMassDissolved_[i] = " <<
    //          microPhaseMassDissolved_[i]
    //          << " and volume = " << microPhaseVolume_[i] << endl;
    //   }
    // }

    timesGEMFailed_ = 0;
  }

  if (timesGEMFailed_ > 0) {
    // std::clog << "  ChemicalSystem::calculateState - GEM_run has failed "
    //      << timesGEMFailed_ << " consecutive times  cyc = " << cyc << endl;
    // if (timesGEMFailed_ % 10000  == 0) {
    //   std::clog << endl << "  ChemicalSystem::calculateState - test : GEM_run
    //   has failed "
    //        << timesGEMFailed_ << " consecutive times  cyc = " << cyc << endl;
    // }
    return timesGEMFailed_;
  }

  if (verbose_) {
    std::clog
        << "    Going into ChemicalSystem::calculateState::GEM_to_MT (2)... ";
    std::clog.flush();
  }

  ///
  /// Next call retrieves the GEMIPM chemical speciation calculation
  /// results from the DBR structure instance into memory provided by
  /// the THAMES code.  The dimensions and ordering of the arrays must
  /// correspond to those in currently existing DCH memory structure
  ///
  /// This function returns nothing and appears unable of throwing exceptions
  /// @todo Check carefully whether this function can throw an exception
  ///

  node_->GEM_to_MT(nodeHandle_, nodeStatus_, iterDone_, Vs_, Ms_, Gs_, Hs_,
                   ionicStrength_, pH_, pe_, Eh_, &ICResiduals_[0],
                   &ICChemicalPotential_[0], &DCMoles_[0], &DCActivityCoeff_[0],
                   &solutPhaseMoles_[0], &solutPhaseVolume_[0],
                   &solutPhaseMass_[0], &pSolutPhaseStoich_[0], &carrier_[0],
                   &specificSurfaceArea_[0], &pSolidStoich_[0]);

  // Phases that may stop at equilibrium: take their masses from GEMS
  for (const int phaseId : stopAtEquilibrium_) {
    const int DCId = getMicroPhaseDCMembers(phaseId, 0);
    updateMicroPhaseMasses(
        phaseId, std::max(0.0, DCMoles_[DCId]) * getDCMolarMass(DCId), 0);
  }

  /// used to check if all DCMoles_ have right values according to corresponding
  ///   DCUpperLimit_ & DCUpperLimit_

  if (verbose_) {
    std::clog << endl << "Done!" << endl;
    std::clog << "ChemicalSystem::calculateState Exiting GEM_to_MT cyc = "
              << cyc << "    time = " << time << endl;
    std::clog << "DCMoles:" << endl;
    for (int i = 0; i < numDCs_; ++i) {
      std::clog << "    " << DCName_[i] << ": " << DCMoles_[i] << ", ["
                << DCLowerLimit_[i] << ", " << DCUpperLimit_[i] << "]" << endl;
    }
    std::clog << "ICMoles:" << endl;
    for (int i = 0; i < numICs_; ++i) {
      std::clog << "    " << ICName_[i] << ": " << ICMoles_[i] << endl;
    }
    std::clog << "specificSurfaceArea_:" << endl;
    for (int i = 0; i < numGEMPhases_; ++i) {
      std::clog << "    " << GEMPhaseName_[i] << ": " << specificSurfaceArea_[i]
                << endl;
    }
    std::clog << "after GEM_to_MT...Ms_ = " << Ms_ << ", Hs_ = " << Hs_ << endl;
    std::clog.flush();
  }

  // writePhasemoles();

  for (int i = 0; i < numDCs_; i++) {
    if (keepDCLowerLimit_[i] > 0 && DCMoles_[i] > DCLowerLimit_[i])
      keepDCLowerLimit_[i] = 0.0;
  }

  microVolume_ = 0.0;

  setGEMPhaseMass();   // => GEMPhaseMass_[i]
  setGEMPhaseVolume(); // => GEMPhaseVolume_[i]

  int microPhaseMembersSize_i;

  microPhaseMass_[ELECTROLYTEID] = microPhaseVolume_[ELECTROLYTEID] = 0.0;

  for (int i = FIRST_SOLID; i < numMicroPhases_; i++) {
    if (!isKinetic_[i]) {
      calcMicroPhasePorosity(i);
      microPhaseMass_[i] = microPhaseVolume_[i] = 0.0;
    }
  }

  double phi; // local variable to store subvoxel volume fraction of pores of
              // a phase 0 <= phi <= 1

  if (verbose_) {
    std::clog << endl
              << "    ~~~~>After calculateState, "
              << "printing microPhaseVolumes" << endl;
    for (int i = 0; i < numMicroPhases_; ++i) { // microPhaseVolumes.size()
      std::clog << "    Phase name " << microPhaseName_[i]
                << ": volume = " << microPhaseVolumes[i] << endl;
      std::clog.flush();
    }
    // std::clog << "%%%%%%%%%% Printing GEM Masses and "
    //      << "Volumes in this Step %%%%%%%" << endl;

    // for (int myid = 0; myid < numGEMPhases_; myid++) {
    //   std::clog << "Mass and volume of GEM phase " <<
    //   node_->pCSD()->PHNL[myid]
    //        << " = " << GEMPhaseMass_[myid] << " g and " <<
    //        GEMPhaseVolume_[myid]
    //        << " m3" << endl;
    // }
    // std::clog << "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%"
    //      << "%%%%%%%%%%%%%%%%%%%%%%%%%%%" << endl;
  }

  /// JWB 2023-07-29
  /// Assign the molar enthalpy of each DC

  for (int i = 0; i < numDCs_; i++) {
    DCH0_[i] = node_->DC_H0(i, P_, T_);
  }

  /// JWB 2023-04-14
  /// Account for subvoxel porosity within each microstructure phase here
  /// We used to do this in the Lattice class but it is cleaner here

  totVolPors_ = 0;

  double totVolSols = 0;
  double apVolume = 0;

  // for test of simparams.json
  if (testDCinSimparamsFile_)
    testDCinSimparamsFile(cyc);

  for (int i = ELECTROLYTEID; i < numMicroPhases_; i++) {
    if (verbose_) {
      std::clog << "Setting microPhase amounts for " << i << " = "
                << microPhaseName_[i] << endl;
      std::clog.flush();
    }

    // Pore-volume fraction, not the wmc wetting weight. The loop starts at
    // ELECTROLYTEID and ELECTROLYTE takes the branch below, so the 1/(1-phi)
    // inflation only ever sees solids, for which the two agree.
    phi = microPhasePoreVolumeFraction_[i];

    if (!isKinetic_[i]) {
      // calcMicroPhasePorosity(i);
      // phi = microPhaseWettingWeight_[i];

      microPhaseMembersSize_i = microPhaseMembers_[i].size();

      for (int j = 0; j < microPhaseMembersSize_i; j++) {

        microPhaseMass_[i] += GEMPhaseMass_[microPhaseMembers_[i][j]];

        if (verbose_) {
          std::clog << "    Is NOT a KINETIC phase: is composed of "
                    << GEMPhaseName_[microPhaseMembers_[i][j]]
                    << " having mass = "
                    << GEMPhaseMass_[microPhaseMembers_[i][j]]
                    << " and volume = "
                    << GEMPhaseVolume_[microPhaseMembers_[i][j]]
                    << " and porosity = " << phi << endl;
          std::clog.flush();
        }

        /// Here is where the subvoxel porosity is included
        /// @todo Need a more disciplined approach to making sure
        /// these are solid phases and not voxel-scale porosity

        if (i == ELECTROLYTEID) {
          microPhaseVolume_[i] += GEMPhaseVolume_[microPhaseMembers_[i][j]];
          // std::clog << endl << "   i = " << i << "   j = " << j
          //      << "   GEMPhaseName_ = " <<
          //      GEMPhaseName_[microPhaseMembers_[i][j]]
          //      << "   microPhaseVolume_[i](use GEMPhaseVolume_!!! ) = " <<
          //      microPhaseVolume_[i]
          //      << "   numMoles(use waterMolarVol_(waterDCId)!!!) = "
          //      << microPhaseVolume_[i]/waterMolarVol_ <<  endl;
          // std::clog << endl << "   DCMoles_[waterDCId_] = " <<
          // DCMoles_[waterDCId_]
          //      << "   waterMolarVol_ = " << waterMolarVol_ << endl;
        } else if (phi < 1.0) {
          microPhaseVolume_[i] +=
              (GEMPhaseVolume_[microPhaseMembers_[i][j]] / (1.0 - phi));

          if (phi > 0)
            std::clog
                << "    ChemicalSystem::calculateState - POROSITY - cyc = "
                << cyc << " : phId/phName = " << i << " / "
                << microPhaseName_[i]
                // << "  phNameGEMS = " <<
                // GEMPhaseName_[microPhaseMembers_[i][j]]
                << "  =>  phi/volumeGEMS/volumeTHAMES = " << phi << " / "
                << GEMPhaseVolume_[microPhaseMembers_[i][j]] << " / "
                << microPhaseVolume_[i] << endl;

          totVolSols += GEMPhaseVolume_[microPhaseMembers_[i][j]];
          totVolPors_ +=
              ((GEMPhaseVolume_[microPhaseMembers_[i][j]] / (1.0 - phi)) -
               GEMPhaseVolume_[microPhaseMembers_[i][j]]);

        } else {
          // std::clog << "WARNING: A solid phase with porosity = 1.0?" << endl;
          // std::clog.flush();
          // microPhaseVolume_[i] +=
          //     (GEMPhaseVolume_[microPhaseMembers_[i][j]] / (0.001));

          std::clog << endl
                    << "ChemicalSystem::calculateState error1 - "
                       "solid phase having microPhaseWettingWeight_ >= 1 for cyc = "
                    << cyc << " and microPhaseId_ = " << i << " :" << endl;
          for (int i = ELECTROLYTEID; i < numMicroPhases_; i++) {
            std::clog << "   " << i << " : phName/microPhaseWettingWeight_ : "
                      << microPhaseName_[i] << " / " << microPhaseWettingWeight_[i]
                      << endl;
          }
          std::clog << endl << "end program" << endl;

          throw GEMException("ChemicalSystem", "calculateState",
                             "error : microPhaseWettingWeight_ >= 1");
        }
      }

      if (i != ELECTROLYTEID)
        microVolume_ += microPhaseVolume_[i];

      if (microPhaseVolume_[i] < 0) {
        std::clog
            << endl
            << "ChemicalSystem::calculateState error1 - microPhaseVolume_ < 0 "
               "for cyc = "
            << cyc << " :" << endl;
        for (int i = ELECTROLYTEID; i < numMicroPhases_; i++) {
          std::clog << "   " << i
                    << " : phName/microPhaseVolume_ : " << microPhaseName_[i]
                    << " / " << microPhaseVolume_[i] << endl;
        }
        std::clog << endl << "end program" << endl;

        throw GEMException("ChemicalSystem", "calculateState",
                           "error1 : microPhaseVolume_ < 0");
        // exit(0);
      }
    } else {
      // calcMicroPhasePorosity(i);
      // phi = getMicroPhaseWettingWeight(i);
      if (verbose_) {
        std::clog << "    IS a KINETIC phase: is composed of "
                  << GEMPhaseName_[microPhaseMembers_[i][0]]
                  << "  having mass = " << microPhaseMass_[i]
                  << "  and volume = " << microPhaseVolume_[i]
                  << "  and internal porosity = " << phi << endl;
        std::clog.flush();
      }

      ///
      /// microPhaseMass and microPhaseVolume for kinetic phases are
      /// already set in KineticModel::calculateKineticStep
      ///

      microVolume_ += (microPhaseVolume_[i] / (1.0 - phi));
      totVolSols += microPhaseVolume_[i];
      totVolPors_ +=
          ((microPhaseVolume_[i] / (1.0 - phi)) - microPhaseVolume_[i]);

      if (microPhaseVolume_[i] < 0) {
        std::clog
            << endl
            << "ChemicalSystem::calculateState error2 - microPhaseVolume_ < 0 "
               "for cyc = "
            << cyc << " :" << endl;
        for (int i = ELECTROLYTEID; i < numMicroPhases_; i++) {
          std::clog << "   " << i
                    << " : phName/microPhaseVolume_ : " << microPhaseName_[i]
                    << " / " << microPhaseVolume_[i] << endl;
        }
        std::clog << endl << "end program" << endl;

        throw GEMException("ChemicalSystem", "calculateState",
                           "error2 : microPhaseVolume_ < 0");
        // exit(0);
      }
    }
  }

  scaledCementMass_ = 0;
  for (int i = 0; i < isParrotKillohSize_; i++) {
    scaledCementMass_ += microPhaseMass_[isParrotKilloh_[i]];
    // std::clog << "  ChemicalSystem::calculateState for cyc = " << cyc
    //      << "  i = " << i << "  isParrotKilloh_[i] = " << isParrotKilloh_[i]
    //      << "   "
    //      << microPhaseMass_[isParrotKilloh_[i]] << endl;
  }

  /// No increment unless the saturated branch below finds one; a retry
  /// recomputes it from the restored state.
  waterImbibedTrial_ = 0.0;

  if (isSaturated_) { // System is saturated

    double water_molesincr = 0;
    double water_volincr = 0;
    int path = 0;
    std::clog << "    ChemicalSystem::calculateState - cyc/path = " << cyc
              << " / " << path
              << " : microVolume_/water_volINIT/totVolSols/totVolPors_/ = "
              << microVolume_ << " / " << microPhaseVolume_[ELECTROLYTEID]
              << " / " << totVolSols << " / " << totVolPors_ << endl;
    if (microPhaseVolume_[ELECTROLYTEID] > totVolPors_) {

      // apVolume = totVolSols + (microPhaseVolume_[ELECTROLYTEID] -
      // totVolPors);
      apVolume =
          microVolume_ + (microPhaseVolume_[ELECTROLYTEID] - totVolPors_);
      if (initMicroVolume_ > apVolume) {
        path = 1;
        water_volincr = initMicroVolume_ - apVolume;
      }

    } else {
      // microPhaseVolume_[ELECTROLYTEID] <= totVolPors

      if (initMicroVolume_ > microVolume_) {
        path = 2;
        water_volincr = initMicroVolume_ - microVolume_ +
                        (totVolPors_ - microPhaseVolume_[ELECTROLYTEID]);
      } else {
        // initMicroVolume_ <= microVolume_
        path = 3;
        water_volincr = totVolPors_ - microPhaseVolume_[ELECTROLYTEID];
      }
    }

    if (water_volincr > 0) {

      water_molesincr = water_volincr / waterMolarVol_;
      if (verbose_) {
        std::clog << "System is saturated - 0 - : wDCId = " << waterDCId_
                  << endl;
        std::clog << "    water_molarv = " << waterMolarVol_ << endl;
        std::clog << "    volume increase of water is: " << water_volincr
                  << endl;
        std::clog << "    water_molesincr = " << water_molesincr << endl;
      }
      DCMoles_[waterDCId_] += water_molesincr;
      /// Chemical shrinkage is the volume change of the reaction, so water
      /// that came from outside has to be accounted for separately rather
      /// than counted as reaction product. Assign, do not add: a retried
      /// cycle restores DCMoles_ and calls this again, and only the last
      /// call's increment is real. Controller commits it on acceptance.
      waterImbibedTrial_ = water_volincr;

      // double waterMolarMass = getDCMolarMass(wDCId);
      microPhaseMass_[ELECTROLYTEID] += (water_molesincr * waterMolarMass_);
      microPhaseVolume_[ELECTROLYTEID] += water_volincr;

      std::clog << "    ChemicalSystem::calculateState - cyc/path = " << cyc
                << " / " << path
                << " : water_volincr/water_volTOT/water_molesincr = "
                << water_volincr << " / " << microPhaseVolume_[ELECTROLYTEID]
                << " / " << water_molesincr << endl;
      // newMicroVolume_ = initMicroVolume_;

    } else if (water_volincr < 0) {

      std::clog << endl
                << "    ChemicalSystem::calculateState  error - cyc/path = "
                << cyc << " / " << path
                << " : water_volincr = " << water_volincr << " < 0 !!!" << endl;
      std::clog << endl << "stop" << endl;

    } else {
      // water_volincr = 0

      std::clog << "    ChemicalSystem::calculateState - cyc/path = " << cyc
                << " / " << path
                << " : water_volincr/water_volTOT/water_molesincr = "
                << water_volincr << " / " << microPhaseVolume_[ELECTROLYTEID]
                << " / " << water_molesincr << endl;
    }
  }

  microVolume_ += microPhaseVolume_[ELECTROLYTEID];

  if (verbose_) {
    std::clog << "GEM volume change = "
              << 100.0 * (microVolume_ - initMicroVolume_) / (initMicroVolume_)
              << " %" << endl;
    std::clog.flush();
  }

  if (initMicroVolume_ < microVolume_) {
    std::clog << "    ChemicalSystem::calculateState - cyc = " << cyc
              << " : initMicroVolume_ < microVolume_ : " << initMicroVolume_
              << " < " << microVolume_ << endl;
  }

  ///
  /// The saturation indices come from the solve just done. GEMS gives one for
  /// every phase, present or not, from the element chemical potentials, so a
  /// kinetically controlled phase held at its amount shows its true
  /// supersaturation. (Before 6.0.5 every run did a second solve for this after
  /// raising each scarce dissolved element to ICTHRESH, which inflated the
  /// index of any phase containing it.)
  ///

  updateMicroPhaseSI();

  ///
  /// The exception is a solution held at fixed or attack concentrations. Its
  /// reservoir refills after the products have precipitated, and the phases
  /// then sit in the refilled solution, so that is the one to equilibrate and
  /// take the indices from. Using the solve above instead makes a held
  /// solution look depleted, which speeds up dissolution and depletes it more.
  ///

  if (cyc > 0) {
    bool doAttackNow = (time >= beginAttackTime_) ? true : false;
    setElectrolyteComposition(doAttackNow);
    setGasComposition(doAttackNow);
    if (doAttackNow || fixedSolutionComposition_.size() > 0 ||
        fixedGasComposition_.size() > 0) {
      calculateSolutionSI(0.0);
    }
  }

  // Everything in ICMoles_ has been used; the next cycle starts from zero
  for (int i = 0; i < numICs_; i++) {
    ICMoles_[i] = 0.0;
  }

  if (verbose_) {
    std::clog << "Leaving ChemicalSystem::calculateState now" << endl;
    std::clog.flush();
  }

  return timesGEMFailed_;
}

void ChemicalSystem::solveWithEquilibriumStops(const double time) {
  // How the amount of a phase is decided in a solve
  enum class AmountRule {
    fullReaction,  // the phase reacts by its full kinetic amount
    chosenByGEMS,  // GEMS chooses the amount
    heldAtRangeEnd // the phase is held at one end of its kinetic range
  };

  struct Phase {
    int phaseId;
    int DCId;
    double start; // moles at the start of the step
    double full;  // moles after reacting by the full kinetic amount
    double least; // fewest and most moles that the kinetics allows
    double most;
    AmountRule rule;
    double moles;   // moles to hold, unless GEMS chooses the amount
    bool mayExtend; // true if the kinetic range may still be extended
  };

  const double tolSI = 1.0e-4;     // tolerance on a saturation index of 1
  const double tolMoles = 1.0e-10; // too small an amount to matter

  const std::vector<double> startMoles(DCMoles_, DCMoles_ + numDCs_);
  const std::vector<int> dissolvedDCs = getMicroPhaseDCMembers(ELECTROLYTEID);
  std::vector<Phase> phases;

  for (const int phaseId : stopAtEquilibrium_) {
    const int DCId = getMicroPhaseDCMembers(phaseId, 0);
    const double start = DCMoles_[DCId];

    // The kinetic limits are the start and the end of the full reaction
    const double full = (DCUpperLimit_[DCId] > start) ? DCUpperLimit_[DCId]
                                                      : DCLowerLimit_[DCId];
    AmountRule rule = AmountRule::fullReaction;
    if (full > start) {
      // A precipitating phase must not use up an element. If its full amount
      // needs too much of one, let GEMS choose the amount from the beginning.
      for (int i = 0; i < numICs_; ++i) {
        double dissolved = 0.0;
        for (const int dc : dissolvedDCs)
          dissolved += DCMoles_[dc] * getDCStoich(dc, i);
        const double needed = (full - start) * getDCStoich(DCId, i);
        if (needed > 0.0 && needed > MAX_KINETIC_UPTAKE * dissolved)
          rule = AmountRule::chosenByGEMS;
      }
    }
    const bool mayExtend = (molesDissolvedAt_.count(phaseId) > 0);
    phases.push_back({phaseId, DCId, start, full, std::min(start, full),
                      std::max(start, full), rule, full, mayExtend});

    // The mass is read back from GEMS after the solve
    microPhaseMass_[phaseId] = start * getDCMolarMass(DCId);
  }

  // Each phase can only go from fullReaction to chosenByGEMS to heldAtRangeEnd,
  // and its range is extended at most once, so this loop always ends
  bool solveAgain = true;
  while (solveAgain) {
    solveAgain = false;

    for (const Phase &p : phases) {
      const bool isFree = (p.rule == AmountRule::chosenByGEMS);
      DCLowerLimit_[p.DCId] = isFree ? 0.0 : p.moles;
      DCUpperLimit_[p.DCId] = isFree ? 1.0e6 : p.moles;
    }

    std::copy(startMoles.begin(), startMoles.end(), DCMoles_);
    nodeStatus_ = NEED_GEM_AIA;
    node_->GEM_from_MT(nodeHandle_, nodeStatus_, T_, P_, Vs_, Ms_, ICMoles_,
                       DCUpperLimit_, DCLowerLimit_, specificSurfaceArea_,
                       DCMoles_);
    node_->GEM_from_MT_time(time, 1.0);
    nodeStatus_ = node_->GEM_run(true);

    if (nodeStatus_ != OK_GEM_AIA && nodeStatus_ != BAD_GEM_AIA)
      break; // no result to check; calculateState handles the failure

    for (Phase &p : phases) {
      if (p.rule == AmountRule::fullReaction) {
        const double SI =
            pow(10, node_->Ph_SatInd(microPhaseMembers_[p.phaseId][0]));
        const bool passedEquilibrium =
            (p.moles < p.start && SI > 1.0 + tolSI) ||
            (p.moles > p.start && SI < 1.0 - tolSI);

        // Other phases can change the solution a lot during the step, so the
        // kinetics must also allow the amount for the new saturation index,
        // which can be in the other direction
        bool rangeGrew = false;
        if (p.mayExtend) {
          const double end =
              std::max(0.0, p.start - molesDissolvedAt_[p.phaseId](SI));
          rangeGrew = (end < p.least - tolMoles || end > p.most + tolMoles);
          if (rangeGrew) {
            p.mayExtend = false;
            p.least = std::min(p.least, end);
            p.most = std::max(p.most, end);
            p.moles = end;
          }
        }

        if (passedEquilibrium || (rangeGrew && p.moles > p.start)) {
          // For growth, the solution may not hold enough for the new amount
          p.rule = AmountRule::chosenByGEMS;
          solveAgain = true;
        } else if (rangeGrew) {
          solveAgain = true;
        }
      } else if (p.rule == AmountRule::chosenByGEMS) {
        const double found = node_->DC_n(p.DCId);
        if (found < p.least - tolMoles || found > p.most + tolMoles) {
          p.rule = AmountRule::heldAtRangeEnd;
          p.moles = (found < p.least) ? p.least : p.most;
          solveAgain = true;
        }
      }
    }
  }

  // Controller may solve this step again, so put the starting state back
  std::copy(startMoles.begin(), startMoles.end(), DCMoles_);
  for (const Phase &p : phases) {
    DCLowerLimit_[p.DCId] = std::min(p.start, p.full);
    DCUpperLimit_[p.DCId] = std::max(p.start, p.full);
  }
}

void ChemicalSystem::updateMicroPhaseSI(void) {
  for (int i = FIRST_SOLID; i < numMicroPhases_; ++i) {
    double aveSI = 0.0;
    const int size = microPhaseMembers_[i].size();
    for (int j = 0; j < size; ++j) {
      aveSI += pow(10, node_->Ph_SatInd(microPhaseMembers_[i][j]));
    }
    microPhaseSI_[i] = aveSI / size;
  }
}

void ChemicalSystem::calculateSolutionSI(double minICMoles) {

  double thr = minICMoles;

  string msg;
  vector<double> ICMoles;
  int i, j;
  int numICs1 = numICs_ - 1;
  // double totCharge = 0.0;
  nodeStatus_ = ERR_GEM_AIA; // this is NOT a mistake!
  vector<double> locDCLowerLimit;
  vector<double> locDCUpperLimit;

  ICMoles.clear();
  ICMoles.resize(numICs_, 0.0);

  for (int i = 0; i < numDCs_; i++) {
    locDCLowerLimit.push_back(DCLowerLimit_[i]);
    locDCUpperLimit.push_back(DCUpperLimit_[i]);
    if (DCClassCode_[i] != 'S' && DCClassCode_[i] != 'T' &&
        DCClassCode_[i] != 'W') {
      // DCMoles_[i] = DCMolesDBR_[i];
      // DCUpperLimit_[i] = DCMolesDBR_[i];
      // DCLowerLimit_[i] = DCMolesDBR_[i];
      // DCMoles_[i] = 0.0;
      DCUpperLimit_[i] = DCMoles_[i];
      DCLowerLimit_[i] = DCMoles_[i];
    } else {
      // totCharge += DCMoles_[i] * DCCharge_[i];
      for (j = 0; j < numICs_; j++) {
        ICMoles[j] += DCMoles_[i] * getDCStoich(i, j);
      }
      DCLowerLimit_[i] = 0.0;
      DCUpperLimit_[i] = 1.0e6;
    }
  }

  // Neutralize the solution, and give every element at least thr moles
  ICMoles_[numICs1] = -ICMoles[numICs1];
  for (i = 0; i < numICs1; i++) {
    if (ICMoles[i] < thr) // ICTHRESH)
      ICMoles_[i] = thr;  // ICTHRESH;
  }

  while (nodeStatus_ == ERR_GEM_AIA) {
    nodeStatus_ = NEED_GEM_AIA;

    node_->GEM_from_MT(nodeHandle_, nodeStatus_, T_, P_, Vs_, Ms_, ICMoles_,
                       DCUpperLimit_, DCLowerLimit_, specificSurfaceArea_,
                       DCMoles_);

    nodeStatus_ = node_->GEM_run(true);
    if (!(nodeStatus_ == OK_GEM_AIA || nodeStatus_ == OK_GEM_SIA)) {
      bool dothrow = false;
      if (verbose_) {
        cerr << endl
             << "  ChemicalSystem::calculateSolutionSI - GEM_run ERROR: nodeStatus_ = "
             << nodeStatus_ << endl;
      }
      switch (nodeStatus_) {
      case NEED_GEM_AIA:
        msg = "    ChemicalSystem::calculateSolutionSI : Need GEM calc with auto"
              " initial approx (AIA) - NEED_GEM_AIA";
        cerr << msg << endl;
        dothrow = false;
        break;
      case BAD_GEM_AIA:
        timesGEMWarned_++;
        std::clog << "      ChemicalSystem::calculateSolutionSI :"
                     " GEM_run OK (BAD_GEM_AIA)  ->  nodeStatus_ "
                  << nodeStatus_ << " (timesGEMWarned_ = " << timesGEMWarned_
                  << ")" << endl;

        if (verbose_) {
          msg =
              "    ChemicalSystem::calculateSolutionSI - Untrustworthy result with auto"
              " initial approx (AIA) - BAD_GEM_AIA";
          cerr << msg << endl;
        }
        dothrow = false;
        break;
      case ERR_GEM_AIA:
        msg = "      ChemicalSystem::calculateSolutionSI - GEM_run failed result with "
              "auto initial "
              "approx (AIA) - ERR_GEM_AIA";
        std::clog << msg << " => nodeStatus_ = " << nodeStatus_ << endl;
        if (verbose_) {
          cerr << msg << ", GEMS failed - ERR_GEM_AIA" << endl;
        }
        node_->GEM_print_ipm("IPM_dump.txt");

        dothrow = true; // false;
        break;
      case NEED_GEM_SIA:
        msg = "    ChemicalSystem::calculateSolutionSI - Need GEM calc with smart"
              "initial approx (SIA) - NEED_GEM_SIA";
        std::clog << endl << msg << endl;
        cerr << msg << endl;
        dothrow = false;
        break;
      case BAD_GEM_SIA:
        msg = "    ChemicalSystem::calculateSolutionSI - Untrustworthy result "
              "with smart initial approx (SIA) - BAD_GEM_SIA";
        cerr << msg << endl;
        dothrow = false;
        break;
      case ERR_GEM_SIA:
        msg = "    ChemicalSystem::calculateSolutionSI - GEM_run failed result with "
              "smart "
              "initial approx (SIA)";
        cerr << msg << ", GEMS failed - ERR_GEM_SIA" << endl;
        node_->GEM_print_ipm("IPM_dump.txt");
        timesGEMFailed_++;
        dothrow = true;
        break;
      case T_ERROR_GEM:
        msg = "    ChemicalSystem::calculateSolutionSI - Terminal GEM error;"
              "need restart - T_ERROR_GEM";
        cerr << msg << endl;
        dothrow = true;
        break;
      case NO_GEM_SOLVER:
        msg = "    ChemicalSystem::calculateSolutionSI - No GEM recalculation needed"
              "for node - NO_GEM_SOLVER";
        cerr << msg << endl;
        dothrow = false;
        break;
      }
      if (dothrow) {
        // std::clog << "    ChemicalSystem::calculateSolutionSI -"
        //      << " : GEM_run error -> dothrow -> nodeStatus_ = "
        //      << nodeStatus_ << endl;
        // std::clog << endl << msg << endl;

        thr = std::max(10.0 * thr, 1.0e-12);
        if (thr > limitICTHRESH) { // 1.0e-3
          std::clog << endl
                    << "      ChemicalSystem::calculateSolutionSI"
                    << " - exit for thr (i.e. ICTHRESH limit) = "
                    << setprecision(3) << thr << setprecision(15) << endl;
          throw GEMException("ChemicalSystem", "calculateSolutionSI", msg);
        }

        // all ICMoles, including charge, do not change
        for (i = 0; i < numICs1; i++) {
          if (ICMoles[i] < thr) // ICTHRESH)
            ICMoles_[i] = thr;  // ICTHRESH;
        }
      }
    } else {
      std::clog << "      ChemicalSystem::calculateSolutionSI - end"
                << " : GEM_run OK  ->  nodeStatus_ = " << nodeStatus_
                << " for thr (i.e. ICTHRESH) = " << setprecision(3) << thr
                << setprecision(15) << endl;
    }

  } // while

  updateMicroPhaseSI();

  // reset ICMoles_ to 0
  for (int i = 0; i < numICs_; i++)
    ICMoles_[i] = 0.0;

  // reset DCUpperLimit_ & DCLowerLimit_ to their initial values
  for (int i = 0; i < numDCs_; i++) {
    DCUpperLimit_[i] = locDCUpperLimit[i];
    DCLowerLimit_[i] = locDCLowerLimit[i];
  }
}

void ChemicalSystem::initElasticModuliMap(void) {
  // (1): Table 1 from Haecker et al. /
  // Cement and Concrete Research 35(2005)1948–1960
  // (k,G) -> (E,n) : E = 9KG/(3K + G)  &  n = (3K - 2G)/(2(3K + G))
  // (E,n) -> (k,G) : K = E/(3(1 - 2n)) &  G = E/(2(1 + n))
  // struct elMod {
  //   float K; // bulk modulus    : K(GPa)
  //   float G; // shear modulus   : G(GPa)
  //   float E; // Young's modulus : E(GPa)
  //   float n; // Poisson's ratio
  //   string altName;
  // };
  // map<string, elMod> elasticModuli_;

  // cement chemistry notation :
  //   C=CaO, S=SiO2,A=Al2O3, F=Fe2O3, H=H2O, K=K2O, N=Na2O, M=MgO
  //   s=SO3, c=CO2

  elasticModuli_["Void"].K = 0.0;
  elasticModuli_["Void"].G = 0.0;
  elasticModuli_["Void"].E = 0.0;
  elasticModuli_["Void"].n = 0.0;
  elasticModuli_["Void"].altName = "Empty";

  // (1)
  elasticModuli_["Electrolyte"].K = 2.2;
  elasticModuli_["Electrolyte"].G = 0.0;
  elasticModuli_["Electrolyte"].E = 0.0;
  elasticModuli_["Electrolyte"].n = 0.5;
  elasticModuli_["Electrolyte"].altName = "Porosity";

  // (1)
  elasticModuli_["Alite"].K = 105.2;
  elasticModuli_["Alite"].G = 44.80;
  elasticModuli_["Alite"].E = 117.6;
  elasticModuli_["Alite"].n = 0.314;
  elasticModuli_["Alite"].altName = "C3S";

  // (1) - same as Alite
  elasticModuli_["Belite"].K = 105.2;
  elasticModuli_["Belite"].G = 44.80;
  elasticModuli_["Belite"].E = 117.6;
  elasticModuli_["Belite"].n = 0.314;
  elasticModuli_["Belite"].altName = "C2S";

  // (1) - same as Alite
  elasticModuli_["Aluminate"].K = 105.2;
  elasticModuli_["Aluminate"].G = 44.80;
  elasticModuli_["Aluminate"].E = 117.6;
  elasticModuli_["Aluminate"].n = 0.314;
  elasticModuli_["Aluminate"].altName = "C3A";

  // (1) - same as Alite
  elasticModuli_["Ferrite"].K = 105.2;
  elasticModuli_["Ferrite"].G = 44.80;
  elasticModuli_["Ferrite"].E = 117.6;
  elasticModuli_["Ferrite"].n = 0.314;
  elasticModuli_["Ferrite"].altName = "C4AF";

  // (1)
  elasticModuli_["Gypsum"].K = 42.5;
  elasticModuli_["Gypsum"].G = 15.7;
  elasticModuli_["Gypsum"].E = 45.7;
  elasticModuli_["Gypsum"].n = 0.33;
  elasticModuli_["Gypsum"].altName = "CsH2, CaSO4*2H2O, Dihydrate";

  // (1)
  elasticModuli_["Bassanite"].K = 52.4;
  elasticModuli_["Bassanite"].G = 24.2;
  elasticModuli_["Bassanite"].E = 62.9;
  elasticModuli_["Bassanite"].n = 0.30;
  elasticModuli_["Bassanite"].altName = "CsH1/2, CaSO4*0.5H2O, Hemihydrate";

  // (1)
  elasticModuli_["Anhydrite"].K = 54.90;
  elasticModuli_["Anhydrite"].G = 29.30;
  elasticModuli_["Anhydrite"].E = 80.00;
  elasticModuli_["Anhydrite"].n = 0.275;
  elasticModuli_["Anhydrite"].altName = "Cs, CaSO4";

  // (1)
  elasticModuli_["Arcanite"].K = 31.90;
  elasticModuli_["Arcanite"].G = 17.40;
  elasticModuli_["Arcanite"].E = 44.20;
  elasticModuli_["Arcanite"].n = 0.269;
  elasticModuli_["Arcanite"].altName = "Ks, K2SO4";

  // (1)
  elasticModuli_["Thenardite"].K = 43.40;
  elasticModuli_["Thenardite"].G = 22.30;
  elasticModuli_["Thenardite"].E = 57.10;
  elasticModuli_["Thenardite"].n = 0.281;
  elasticModuli_["Thenardite"].altName = "Ns, Na2SO4";

  // (1)
  elasticModuli_["SilicaAm"].K = 36.50;
  elasticModuli_["SilicaAm"].G = 31.20;
  elasticModuli_["SilicaAm"].E = 72.80;
  elasticModuli_["SilicaAm"].n = 0.167;
  elasticModuli_["SilicaAm"].altName = "S, SiO2, Silica fume, Amorphous silica";

  // (1)
  elasticModuli_["Portlandite"].K = 40.00;
  elasticModuli_["Portlandite"].G = 16.00;
  elasticModuli_["Portlandite"].E = 42.30;
  elasticModuli_["Portlandite"].n = 0.324;
  elasticModuli_["Portlandite"].altName = "CH, Ca(OH)2";

  // (1)
  elasticModuli_["CSHQ"].K = 14.9;
  elasticModuli_["CSHQ"].G = 9.00;
  elasticModuli_["CSHQ"].E = 22.4;
  elasticModuli_["CSHQ"].n = 0.25;
  elasticModuli_["CSHQ"].altName = "CSH, C-S-H";

  // (1)
  elasticModuli_["Calcite"].K = 69.8;
  elasticModuli_["Calcite"].G = 30.4;
  elasticModuli_["Calcite"].E = 79.6;
  elasticModuli_["Calcite"].n = 0.31;
  elasticModuli_["Calcite"].altName =
      "Cc, CaCO3, Limestone, Aragonite, Vaterite";

  // (1) - same as CSHQ
  elasticModuli_["Hydrogarnet"].K = 14.9;
  elasticModuli_["Hydrogarnet"].G = 9.00;
  elasticModuli_["Hydrogarnet"].E = 22.4;
  elasticModuli_["Hydrogarnet"].n = 0.25;
  elasticModuli_["Hydrogarnet"].altName = "C3AH6, Hydrogarnet";

  // (1) - same as CSHQ
  elasticModuli_["AFt"].K = 14.9;
  elasticModuli_["AFt"].G = 9.00;
  elasticModuli_["AFt"].E = 22.4;
  elasticModuli_["AFt"].n = 0.25;
  elasticModuli_["AFt"].altName = "C6As3H32, Ettringite";

  // (1) - same as Portlandite
  elasticModuli_["AFm"].K = 40.00;
  elasticModuli_["AFm"].G = 16.00;
  elasticModuli_["AFm"].E = 42.30;
  elasticModuli_["AFm"].n = 0.234;
  elasticModuli_["AFm"].altName = "C4AsH12, AFm";

  // (1) - same as CSHQ
  elasticModuli_["FH3"].K = 14.9;
  elasticModuli_["FH3"].G = 9.00;
  elasticModuli_["FH3"].E = 22.4;
  elasticModuli_["FH3"].n = 0.25;
  elasticModuli_["FH3"].altName = "FH3, Iron hydroxide";

  // (1) - same as Portlandite
  elasticModuli_["CaCl2"].K = 40.00;
  elasticModuli_["CaCl2"].G = 16.00;
  elasticModuli_["CaCl2"].E = 42.30;
  elasticModuli_["CaCl2"].n = 0.324;
  elasticModuli_["CaCl2"].altName = "Calcium chloride";

  // (1) - same as CSHQ
  elasticModuli_["Hydrocalumite"].K = 14.9;
  elasticModuli_["Hydrocalumite"].G = 9.00;
  elasticModuli_["Hydrocalumite"].E = 22.4;
  elasticModuli_["Hydrocalumite"].n = 0.25;
  elasticModuli_["Hydrocalumite"].altName = "C3A(CaCl2)H10, Friedel salt";

  // (1) - same as CSHQ
  elasticModuli_["Stratlingite"].K = 14.9;
  elasticModuli_["Stratlingite"].G = 9.00;
  elasticModuli_["Stratlingite"].E = 22.4;
  elasticModuli_["Stratlingite"].n = 0.25;
  elasticModuli_["Stratlingite"].altName = "C2ASH8, Stratlingite";

  // (1) - same as AFm
  elasticModuli_["AFmc"].K = 40.00;
  elasticModuli_["AFmc"].G = 16.00;
  elasticModuli_["AFmc"].E = 42.30;
  elasticModuli_["AFmc"].n = 0.234;
  elasticModuli_["AFmc"].altName =
      "C4AcH11, AFm-c, Monoarbonate, Carboaluminate";

  // elasticModuli_["Monosulfate"].K = ;
  // elasticModuli_["Monosulfate"].G = ;
  // elasticModuli_["Monosulfate"].E = ;
  // elasticModuli_["Monosulfate"].n = ;
  // elasticModuli_["Monosulfate"].altName = "Sulfoaluminate";

  // gitCheckout375c4798 * - as Portlandite
  elasticModuli_["Brucite"].K = 40.00;
  elasticModuli_["Brucite"].G = 16.00;
  elasticModuli_["Brucite"].E = 42.30; // *
  elasticModuli_["Brucite"].n = 0.324; // *
  elasticModuli_["Brucite"].altName = "MH, Mg(OH)2";

  // gitCheckout375c4798 * - as Alite
  elasticModuli_["CaO"].K = 105.2;
  elasticModuli_["CaO"].G = 44.80;
  elasticModuli_["CaO"].E = 117.6; // *
  elasticModuli_["CaO"].n = 0.314; // *
  elasticModuli_["CaO"].altName = "C, Free lime";

  // gitCheckout375c4798 * - as CSHQ
  elasticModuli_["Hydrotalcite"].K = 14.9;
  elasticModuli_["Hydrotalcite"].G = 9.00;
  elasticModuli_["Hydrotalcite"].E = 22.4; // *
  elasticModuli_["Hydrotalcite"].n = 0.25; // *
  elasticModuli_["Hydrotalcite"].altName = "Hydrotalcite";

  // gitCheckout375c4798 * - as Alite
  elasticModuli_["Periclase"].K = 105.2;
  elasticModuli_["Periclase"].G = 44.80;
  elasticModuli_["Periclase"].E = 117.0; // *
  elasticModuli_["Periclase"].n = 0.314; // *
  elasticModuli_["Periclase"].altName = "M, MgO";

  // gitCheckout375c4798 * - as CSHQ
  elasticModuli_["Damage"].K = 14.9;
  elasticModuli_["Damage"].G = 9.00;
  elasticModuli_["Damage"].E = 22.4; // *
  elasticModuli_["Damage"].n = 0.25; // *
  elasticModuli_["Damage"].altName = "Damage";

  /*
  elasticModuli_["C2AS(am)"].K = ;
  elasticModuli_["C2AS(am)"].G = ;
  elasticModuli_["C2AS(am)"].E = ;
  elasticModuli_["C2AS(am)"].n = ;
  elasticModuli_["C2AS(am)"].altName = "C2AS(am)";

  elasticModuli_["CA2S(am)"].K = ;
  elasticModuli_["CA2S(am)"].G = ;
  elasticModuli_["CA2S(am)"].E = ;
  elasticModuli_["CA2S(am)"].n = ;
  elasticModuli_["CA2S(am)"].altName = "CA2S(am)";

  elasticModuli_["K6A2S(am)"].K = ;
  elasticModuli_["K6A2S(am)"].G = ;
  elasticModuli_["K6A2S(am)"].E = ;
  elasticModuli_["K6A2S(am)"].n = ;
  elasticModuli_["K6A2S(am)"].altName = "K6A2S(am)";

  elasticModuli_["Diopside"].K = ;
  elasticModuli_[""].G = ;
  elasticModuli_[""].E = ;
  elasticModuli_[""].n = ;
  elasticModuli_["Diopside"].altName = "Pyroxene";

  elasticModuli_["Forsterite"].K = ;
  elasticModuli_["Forsterite"].G = ;
  elasticModuli_["Forsterite"].E = ;
  elasticModuli_["Forsterite"].n = ;
  elasticModuli_["Forsterite"].altName = "Olivine";

  elasticModuli_["Goethite"].K = ;
  elasticModuli_["Goethite"].G = ;
  elasticModuli_["Goethite"].E = ;
  elasticModuli_["Goethite"].n = ;
  elasticModuli_["Goethite"].altName = "Goethite";

  elasticModuli_["Mullite"].K = ;
  elasticModuli_["Mullite"].G = ;
  elasticModuli_["Mullite"].E = ;
  elasticModuli_["Mullite"].n = ;
  elasticModuli_["Mullite"].altName = "Mullite";

  elasticModuli_["Pyrite"].K = ;
  elasticModuli_["Pyrite"].G = ;
  elasticModuli_["Pyrite"].E = ;
  elasticModuli_["Pyrite"].n = ;
  elasticModuli_["Pyrite"].altName = "FeS";

  elasticModuli_["Pyrrhotite"].K = ;
  elasticModuli_["Pyrrhotite"].G = ;
  elasticModuli_["Pyrrhotite"].E = ;
  elasticModuli_["Pyrrhotite"].n = ;
  elasticModuli_["Pyrrhotite"].altName = "Pyrrhotite";

  elasticModuli_["Quartz"].K = ;
  elasticModuli_["Quartz"].G = ;
  elasticModuli_["Quartz"].E = ;
  elasticModuli_["Quartz"].n = ;
  elasticModuli_["Quartz"].altName = "Silica";

  elasticModuli_["Sodalite"].K = ;
  elasticModuli_["Sodalite"].G = ;
  elasticModuli_["Sodalite"].E = ;
  elasticModuli_["Sodalite"].n = ;
  elasticModuli_["Sodalite"].altName = "Sodalite";

  elasticModuli_["Syngenite"].K = ;
  elasticModuli_["Syngenite"].G = ;
  elasticModuli_["Syngenite"].E = ;
  elasticModuli_["Syngenite"].n = ;
  elasticModuli_["Syngenite"].altName = "Syngenite";

  elasticModuli_["Troilite"].K = ;
  elasticModuli_["Troilite"].G = ;
  elasticModuli_["Troilite"].E = ;
  elasticModuli_["Troilite"].n = ;
  elasticModuli_["Troilite"].altName = "Troilite";

  elasticModuli_["Zeolite"].K = ;
  elasticModuli_["Zeolite"].G = ;
  elasticModuli_["Zeolite"].E = ;
  elasticModuli_["Zeolite"].n = ;
  elasticModuli_["Zeolite"].altName = "Zeolite";

  elasticModuli_["Dolomite"].K = ;
  elasticModuli_["Dolomite"].G = ;
  elasticModuli_["Dolomite"].E = ;
  elasticModuli_["Dolomite"].n = ;
  elasticModuli_["Dolomite"].altName = "Dolomite";
  */

  // NOTE: The override logic has been moved to applyElasticModuliFromJSON()
  // which must be called AFTER parseDoc() has populated elasticModuliFromJSON_
}

void ChemicalSystem::applyElasticModuliFromJSON(void) {
  // Override with values from simparams.json if available
  // This allows users to provide custom elastic moduli via the JSON input file
  if (!elasticModuliFromJSON_.empty()) {
    std::clog << "Overriding elastic moduli with values from simparams.json:"
              << endl;
    for (auto &entry : elasticModuliFromJSON_) {
      elasticModuli_[entry.first] = entry.second;
      std::clog << "  " << entry.first << ": K=" << entry.second.K
                << " GPa, G=" << entry.second.G << " GPa" << endl;
    }
  } else {
    std::clog
        << "No elastic moduli overrides found in simparams.json, using defaults"
        << endl;
  }
}

void ChemicalSystem::initColorMap(void) {
  // struct elemColor {
  //   int colorId;
  //   string altName;
  //   vector<int> rgb;
  //   int gray;
  // };

  colorN_["Void"].colorId = 0;
  colorN_["Void"].altName = "Empty";
  colorN_["Void"].rgb.push_back(0);
  colorN_["Void"].rgb.push_back(0);
  colorN_["Void"].rgb.push_back(0);
  colorN_["Void"].gray = 0;

  colorN_["Electrolyte"].colorId = 1;
  colorN_["Electrolyte"].altName = "Porosity";
  colorN_["Electrolyte"].rgb.push_back(0);
  colorN_["Electrolyte"].rgb.push_back(25);
  colorN_["Electrolyte"].rgb.push_back(25);
  colorN_["Electrolyte"].gray = 25;

  colorN_["AFm"].colorId = 2;
  colorN_["AFm"].altName = "AFm";
  colorN_["AFm"].rgb.push_back(244);
  colorN_["AFm"].rgb.push_back(70);
  colorN_["AFm"].rgb.push_back(203);
  colorN_["AFm"].gray = 106;

  colorN_["AFmc"].colorId = 3;
  colorN_["AFmc"].altName = "AFm-c, Carboaluminate";
  colorN_["AFmc"].rgb.push_back(250);
  colorN_["AFmc"].rgb.push_back(198);
  colorN_["AFmc"].rgb.push_back(220);
  colorN_["AFmc"].gray = 108;

  colorN_["AFt"].colorId = 4;
  colorN_["AFt"].altName = "Ettringite";
  colorN_["AFt"].rgb.push_back(127);
  colorN_["AFt"].rgb.push_back(0);
  colorN_["AFt"].rgb.push_back(255);
  colorN_["AFt"].gray = 113;

  colorN_["Alite"].colorId = 5;
  colorN_["Alite"].altName = "C3S";
  colorN_["Alite"].rgb.push_back(42);
  colorN_["Alite"].rgb.push_back(42);
  colorN_["Alite"].rgb.push_back(210);
  colorN_["Alite"].gray = 220;

  colorN_["Aluminate"].colorId = 6;
  colorN_["Aluminate"].altName = "C3A";
  colorN_["Aluminate"].rgb.push_back(178);
  colorN_["Aluminate"].rgb.push_back(178);
  colorN_["Aluminate"].rgb.push_back(178);
  colorN_["Aluminate"].gray = 195;

  colorN_["Anhydrite"].colorId = 7;
  colorN_["Anhydrite"].altName = "Anhydrite";
  colorN_["Anhydrite"].rgb.push_back(255);
  colorN_["Anhydrite"].rgb.push_back(255);
  colorN_["Anhydrite"].rgb.push_back(128);
  colorN_["Anhydrite"].gray = 140;

  colorN_["Arcanite"].colorId = 8;
  colorN_["Arcanite"].altName = "K2SO4";
  colorN_["Arcanite"].rgb.push_back(255);
  colorN_["Arcanite"].rgb.push_back(0);
  colorN_["Arcanite"].rgb.push_back(0);
  colorN_["Arcanite"].gray = 100;

  colorN_["Bassanite"].colorId = 9;
  colorN_["Bassanite"].altName = "Hemihydrate";
  colorN_["Bassanite"].rgb.push_back(255);
  colorN_["Bassanite"].rgb.push_back(240);
  colorN_["Bassanite"].rgb.push_back(86);
  colorN_["Bassanite"].gray = 140;

  colorN_["Belite"].colorId = 10;
  colorN_["Belite"].altName = "C2S";
  colorN_["Belite"].rgb.push_back(139);
  colorN_["Belite"].rgb.push_back(79);
  colorN_["Belite"].rgb.push_back(19);
  colorN_["Belite"].gray = 200;

  colorN_["C2AS(am)"].colorId = 11;
  colorN_["C2AS(am)"].altName = "C2AS(am)";
  colorN_["C2AS(am)"].rgb.push_back(255);
  colorN_["C2AS(am)"].rgb.push_back(165);
  colorN_["C2AS(am)"].rgb.push_back(0);
  colorN_["C2AS(am)"].gray = 110;

  colorN_["CA2S(am)"].colorId = 12;
  colorN_["CA2S(am)"].altName = "CA2S(am)";
  colorN_["CA2S(am)"].rgb.push_back(255);
  colorN_["CA2S(am)"].rgb.push_back(192);
  colorN_["CA2S(am)"].rgb.push_back(65);
  colorN_["CA2S(am)"].gray = 108;

  colorN_["Calcite"].colorId = 13;
  colorN_["Calcite"].altName = "Limestone, CaCO3, Aragonite, Vaterite";
  colorN_["Calcite"].rgb.push_back(0);
  colorN_["Calcite"].rgb.push_back(204);
  colorN_["Calcite"].rgb.push_back(0);
  colorN_["Calcite"].gray = 121;

  colorN_["CaO"].colorId = 14;
  colorN_["CaO"].altName = "Free lime";
  colorN_["CaO"].rgb.push_back(0);
  colorN_["CaO"].rgb.push_back(230);
  colorN_["CaO"].rgb.push_back(0);
  colorN_["CaO"].gray = 123;

  colorN_["CSHQ"].colorId = 15;
  colorN_["CSHQ"].altName = "CSH, C-S-H";
  colorN_["CSHQ"].rgb.push_back(245);
  colorN_["CSHQ"].rgb.push_back(222);
  colorN_["CSHQ"].rgb.push_back(179);
  colorN_["CSHQ"].gray = 159;

  colorN_["Diopside"].colorId = 16;
  colorN_["Diopside"].altName = "Pyroxene";
  colorN_["Diopside"].rgb.push_back(150);
  colorN_["Diopside"].rgb.push_back(150);
  colorN_["Diopside"].rgb.push_back(0);
  colorN_["Diopside"].gray = 157;

  colorN_["Ferrite"].colorId = 17;
  colorN_["Ferrite"].altName = "C4AF";
  colorN_["Ferrite"].rgb.push_back(253);
  colorN_["Ferrite"].rgb.push_back(253);
  colorN_["Ferrite"].rgb.push_back(253);
  colorN_["Ferrite"].gray = 245;

  colorN_["Forsterite"].colorId = 18;
  colorN_["Forsterite"].altName = "Olivine";
  colorN_["Forsterite"].rgb.push_back(127);
  colorN_["Forsterite"].rgb.push_back(127);
  colorN_["Forsterite"].rgb.push_back(0);
  colorN_["Forsterite"].gray = 165;

  colorN_["Goethite"].colorId = 19;
  colorN_["Goethite"].altName = "Goethite";
  colorN_["Goethite"].rgb.push_back(210);
  colorN_["Goethite"].rgb.push_back(210);
  colorN_["Goethite"].rgb.push_back(210);
  colorN_["Goethite"].gray = 200;

  colorN_["Gypsum"].colorId = 20;
  colorN_["Gypsum"].altName = "Dihydrate";
  colorN_["Gypsum"].rgb.push_back(255);
  colorN_["Gypsum"].rgb.push_back(255);
  colorN_["Gypsum"].rgb.push_back(0);
  colorN_["Gypsum"].gray = 112;

  colorN_["Hydrotalcite"].colorId = 21;
  colorN_["Hydrotalcite"].altName = "Hydrotalcite";
  colorN_["Hydrotalcite"].rgb.push_back(0);
  colorN_["Hydrotalcite"].rgb.push_back(200);
  colorN_["Hydrotalcite"].rgb.push_back(200);
  colorN_["Hydrotalcite"].gray = 109;

  colorN_["K6A2S(am)"].colorId = 22;
  colorN_["K6A2S(am)"].altName = "K6A2S(am)";
  colorN_["K6A2S(am)"].rgb.push_back(255);
  colorN_["K6A2S(am)"].rgb.push_back(170);
  colorN_["K6A2S(am)"].rgb.push_back(128);
  colorN_["K6A2S(am)"].gray = 115;

  colorN_["Monosulfate"].colorId = 23;
  colorN_["Monosulfate"].altName = "Sulfoaluminate";
  colorN_["Monosulfate"].rgb.push_back(152);
  colorN_["Monosulfate"].rgb.push_back(93);
  colorN_["Monosulfate"].rgb.push_back(175);
  colorN_["Monosulfate"].gray = 106;

  colorN_["Mullite"].colorId = 24;
  colorN_["Mullite"].altName = "Mullite";
  colorN_["Mullite"].rgb.push_back(178);
  colorN_["Mullite"].rgb.push_back(34);
  colorN_["Mullite"].rgb.push_back(34);
  colorN_["Mullite"].gray = 128;

  colorN_["Portlandite"].colorId = 25;
  colorN_["Portlandite"].altName = "CH, Ca(OH)2";
  colorN_["Portlandite"].rgb.push_back(7);
  colorN_["Portlandite"].rgb.push_back(72);
  colorN_["Portlandite"].rgb.push_back(142);
  colorN_["Portlandite"].gray = 186;

  colorN_["Pyrite"].colorId = 26;
  colorN_["Pyrite"].altName = "FeS";
  colorN_["Pyrite"].rgb.push_back(212);
  colorN_["Pyrite"].rgb.push_back(175);
  colorN_["Pyrite"].rgb.push_back(55);
  colorN_["Pyrite"].gray = 235;

  colorN_["Pyrrhotite"].colorId = 27;
  colorN_["Pyrrhotite"].altName = "Pyrrhotite";
  colorN_["Pyrrhotite"].rgb.push_back(49);
  colorN_["Pyrrhotite"].rgb.push_back(142);
  colorN_["Pyrrhotite"].rgb.push_back(7);
  colorN_["Pyrrhotite"].gray = 240;

  colorN_["Quartz"].colorId = 28;
  colorN_["Quartz"].altName = "Silica";
  colorN_["Quartz"].rgb.push_back(32);
  colorN_["Quartz"].rgb.push_back(141);
  colorN_["Quartz"].rgb.push_back(142);
  colorN_["Quartz"].gray = 100;

  colorN_["SilicaAm"].colorId = 29;
  colorN_["SilicaAm"].altName = "Amorphous silica";
  colorN_["SilicaAm"].rgb.push_back(40);
  colorN_["SilicaAm"].rgb.push_back(173);
  colorN_["SilicaAm"].rgb.push_back(175);
  colorN_["SilicaAm"].gray = 100;

  colorN_["Sodalite"].colorId = 30;
  colorN_["Sodalite"].altName = "Sodalite";
  colorN_["Sodalite"].rgb.push_back(100);
  colorN_["Sodalite"].rgb.push_back(100);
  colorN_["Sodalite"].rgb.push_back(255);
  colorN_["Sodalite"].gray = 100;

  colorN_["Syngenite"].colorId = 31;
  colorN_["Syngenite"].altName = "Syngenite";
  colorN_["Syngenite"].rgb.push_back(255);
  colorN_["Syngenite"].rgb.push_back(192);
  colorN_["Syngenite"].rgb.push_back(203);
  colorN_["Syngenite"].gray = 210;

  colorN_["Thenardite"].colorId = 32;
  colorN_["Thenardite"].altName = "Na2SO4";
  colorN_["Thenardite"].rgb.push_back(255);
  colorN_["Thenardite"].rgb.push_back(20);
  colorN_["Thenardite"].rgb.push_back(0);
  colorN_["Thenardite"].gray = 95;

  colorN_["Troilite"].colorId = 33;
  colorN_["Troilite"].altName = "Troilite";
  colorN_["Troilite"].rgb.push_back(255);
  colorN_["Troilite"].rgb.push_back(178);
  colorN_["Troilite"].rgb.push_back(220);
  colorN_["Troilite"].gray = 232;

  colorN_["Zeolite"].colorId = 34;
  colorN_["Zeolite"].altName = "Zeolite";
  colorN_["Zeolite"].rgb.push_back(130);
  colorN_["Zeolite"].rgb.push_back(130);
  colorN_["Zeolite"].rgb.push_back(255);
  colorN_["Zeolite"].gray = 232;

  colorN_["Dolomite"].colorId = 35;
  colorN_["Dolomite"].altName = "Dolomite";
  colorN_["Dolomite"].rgb.push_back(255);
  colorN_["Dolomite"].rgb.push_back(215);
  colorN_["Dolomite"].rgb.push_back(0);
  colorN_["Dolomite"].gray = 150;

  colorN_["Brucite"].colorId = 36;
  colorN_["Brucite"].altName = "Mg(OH)2";
  colorN_["Brucite"].rgb.push_back(26);
  colorN_["Brucite"].rgb.push_back(100);
  colorN_["Brucite"].rgb.push_back(26);
  colorN_["Brucite"].gray = 83;

  colorN_["Periclase"].colorId = 37;
  colorN_["Periclase"].altName = "MgO";
  colorN_["Periclase"].rgb.push_back(255);
  colorN_["Periclase"].rgb.push_back(128);
  colorN_["Periclase"].rgb.push_back(128);
  colorN_["Periclase"].gray = 220; // as Alite

  // *** ini for PC-FlyAsh-200

  colorN_["C3AH6"].colorId = 38;
  colorN_["C3AH6"].altName = "C3AH6";
  colorN_["C3AH6"].rgb.push_back(244);
  colorN_["C3AH6"].rgb.push_back(70);
  colorN_["C3AH6"].rgb.push_back(203);
  colorN_["C3AH6"].gray = 106; // as AFm

  colorN_["C4AH11"].colorId = 39;
  colorN_["C4AH11"].altName = "C4AH11";
  colorN_["C4AH11"].rgb.push_back(244);
  colorN_["C4AH11"].rgb.push_back(70);
  colorN_["C4AH11"].rgb.push_back(203);
  colorN_["C4AH11"].gray = 106; // as AFm

  colorN_["C4AH13"].colorId = 40;
  colorN_["C4AH13"].altName = "C4AH13";
  colorN_["C4AH13"].rgb.push_back(244);
  colorN_["C4AH13"].rgb.push_back(70);
  colorN_["C4AH13"].rgb.push_back(203);
  colorN_["C4AH13"].gray = 106; // as AFm

  colorN_["C4AH19"].colorId = 41;
  colorN_["C4AH19"].altName = "C4AH19";
  colorN_["C4AH19"].rgb.push_back(244);
  colorN_["C4AH19"].rgb.push_back(70);
  colorN_["C4AH19"].rgb.push_back(203);
  colorN_["C4AH19"].gray = 106; // as AFm

  colorN_["C4Ac0.5H105"].colorId = 42;
  colorN_["C4Ac0.5H105"].altName = "C4Ac0.5H105, (DC)hemicarb10.5";
  colorN_["C4Ac0.5H105"].rgb.push_back(250);
  colorN_["C4Ac0.5H105"].rgb.push_back(198);
  colorN_["C4Ac0.5H105"].rgb.push_back(220);
  colorN_["C4Ac0.5H105"].gray = 108; // as AFm-c

  colorN_["C4Ac0.5H12"].colorId = 43;
  colorN_["C4Ac0.5H12"].altName = "C4Ac0.5H12, (DC)hemicarb";
  colorN_["C4Ac0.5H12"].rgb.push_back(250);
  colorN_["C4Ac0.5H12"].rgb.push_back(198);
  colorN_["C4Ac0.5H12"].rgb.push_back(220);
  colorN_["C4Ac0.5H12"].gray = 108; // as AFm-c

  colorN_["C4Ac0.5H9"].colorId = 44;
  colorN_["C4Ac0.5H9"].altName = "C4Ac0.5H9, (DC)hemicarb9";
  colorN_["C4Ac0.5H9"].rgb.push_back(250);
  colorN_["C4Ac0.5H9"].rgb.push_back(198);
  colorN_["C4Ac0.5H9"].rgb.push_back(220);
  colorN_["C4Ac0.5H9"].gray = 108; // as AFm-c

  colorN_["C4AcH11"].colorId = 45;
  colorN_["C4AcH11"].altName = "C4AcH11, (DC)monocarb";
  colorN_["C4AcH11"].rgb.push_back(250);
  colorN_["C4AcH11"].rgb.push_back(198);
  colorN_["C4AcH11"].rgb.push_back(220);
  colorN_["C4AcH11"].gray = 108; // as AFm-c

  colorN_["C4AcH9"].colorId = 46;
  colorN_["C4AcH9"].altName = "C4AcH9, monocarb9";
  colorN_["C4AcH9"].rgb.push_back(250);
  colorN_["C4AcH9"].rgb.push_back(198);
  colorN_["C4AcH9"].rgb.push_back(220);
  colorN_["C4AcH9"].gray = 108; // as AFm-c

  colorN_["C6AsH13"].colorId = 47;
  colorN_["C6AsH13"].altName = "Ettringite, C6AsH13, (DC)ettr13";
  colorN_["C6AsH13"].rgb.push_back(127);
  colorN_["C6AsH13"].rgb.push_back(0);
  colorN_["C6AsH13"].rgb.push_back(255);
  colorN_["C6AsH13"].gray = 113; // as AFt

  colorN_["C6AsH9"].colorId = 48;
  colorN_["C6AsH9"].altName = "Ettringite, C6AsH9, (DC)ettr9";
  colorN_["C6AsH9"].rgb.push_back(127);
  colorN_["C6AsH9"].rgb.push_back(0);
  colorN_["C6AsH9"].rgb.push_back(255);
  colorN_["C6AsH9"].gray = 113; // as AFt

  colorN_["SO4_CO3_AFt"].colorId = 49;
  colorN_["SO4_CO3_AFt"].altName =
      "Ettringite, SO4_CO3_AFt, (DC)tricarb03, (DC)ettr03_ss";
  colorN_["SO4_CO3_AFt"].rgb.push_back(127);
  colorN_["SO4_CO3_AFt"].rgb.push_back(0);
  colorN_["SO4_CO3_AFt"].rgb.push_back(255);
  colorN_["SO4_CO3_AFt"].gray = 113; // as AFt

  colorN_["ettr"].colorId = 50;
  colorN_["ettr"].altName = "Ettringite, ettr, (DC)ettr, (DC)ettr30";
  colorN_["ettr"].rgb.push_back(127);
  colorN_["ettr"].rgb.push_back(0);
  colorN_["ettr"].rgb.push_back(255);
  colorN_["ettr"].gray = 113; // as AFt

  colorN_["ettr-AlFe"].colorId = 51;
  colorN_["ettr-AlFe"].altName =
      "Ettringite, ettr-AlFe, (DC)ettr05, (DC)Fe-ettr05";
  colorN_["ettr-AlFe"].rgb.push_back(127);
  colorN_["ettr-AlFe"].rgb.push_back(0);
  colorN_["ettr-AlFe"].rgb.push_back(255);
  colorN_["ettr-AlFe"].gray = 113; // as AFt

  colorN_["C4AsH105"].colorId = 52;
  colorN_["C4AsH105"].altName = "Sulfoaluminate, C4AsH105, (DC)monosulf10.5";
  colorN_["C4AsH105"].rgb.push_back(152);
  colorN_["C4AsH105"].rgb.push_back(93);
  colorN_["C4AsH105"].rgb.push_back(175);
  colorN_["C4AsH105"].gray = 106; // Monosulfate

  colorN_["C4AsH12"].colorId = 53;
  colorN_["C4AsH12"].altName = "Sulfoaluminate, C4AsH12, (DC)monosulf12";
  colorN_["C4AsH12"].rgb.push_back(152);
  colorN_["C4AsH12"].rgb.push_back(93);
  colorN_["C4AsH12"].rgb.push_back(175);
  colorN_["C4AsH12"].gray = 106; // Monosulfate

  colorN_["C4AsH14"].colorId = 54;
  colorN_["C4AsH14"].altName = "Sulfoaluminate, C4AsH14, (DC)monosulf14";
  colorN_["C4AsH14"].rgb.push_back(152);
  colorN_["C4AsH14"].rgb.push_back(93);
  colorN_["C4AsH14"].rgb.push_back(175);
  colorN_["C4AsH14"].gray = 106; // Monosulfate

  colorN_["C4AsH16"].colorId = 55;
  colorN_["C4AsH16"].altName = "Sulfoaluminate, C4AsH16, (DC)monosulf16";
  colorN_["C4AsH16"].rgb.push_back(152);
  colorN_["C4AsH16"].rgb.push_back(93);
  colorN_["C4AsH16"].rgb.push_back(175);
  colorN_["C4AsH16"].gray = 106; // Monosulfate

  colorN_["C4AsH9"].colorId = 56;
  colorN_["C4AsH9"].altName = "Sulfoaluminate, C4AsH9, (DC)monosulf9";
  colorN_["C4AsH9"].rgb.push_back(152);
  colorN_["C4AsH9"].rgb.push_back(93);
  colorN_["C4AsH9"].rgb.push_back(175);
  colorN_["C4AsH9"].gray = 106; // Monosulfate

  colorN_["monosulf-AlFe"].colorId = 57;
  colorN_["monosulf-AlFe"].altName =
      "Sulfoaluminate, monosulf-AlFe, (DC)monosulf1205, (DC)Fe-monosulf05";
  colorN_["monosulf-AlFe"].rgb.push_back(152);
  colorN_["monosulf-AlFe"].rgb.push_back(93);
  colorN_["monosulf-AlFe"].rgb.push_back(175);
  colorN_["monosulf-AlFe"].gray = 106; // Monosulfate

  // *** end for PC-FlyAsh-200

  colorN_["DAMAGE"].colorId = 58; // always last microphase
  colorN_["DAMAGE"].altName = "DAMAGE";
  colorN_["DAMAGE"].rgb.push_back(255);
  colorN_["DAMAGE"].rgb.push_back(0);
  colorN_["DAMAGE"].rgb.push_back(255);
  colorN_["DAMAGE"].gray = 255;

  for (auto &phase : colorN_) {
    // std::clog << "   " << phase.first << " red = " << (phase.second).rgb[0] <<
    // endl; std::clog.flush();
    (phase.second)
        .rgbf.push_back(static_cast<float>((phase.second).rgb[0]) / 255.0);
    (phase.second)
        .rgbf.push_back(static_cast<float>((phase.second).rgb[1]) / 255.0);
    (phase.second)
        .rgbf.push_back(static_cast<float>((phase.second).rgb[2]) / 255.0);
    (phase.second).grayf = static_cast<float>((phase.second).gray) / 255.0;
  }

  // std::clog << "Made it past iterator" << endl;
  // std::clog.flush();

  /*
  colorN_[""].colorId = ;
  colorN_[""].altName = "";
  colorN_[""].rgb.push_back(255);
  colorN_[""].rgb.push_back();
  colorN_[""].rgb.push_back();
  colorN_[""].gray = ;
  */
}

//*@******************************************
//*@******************************************

void ChemicalSystem::checkChemSys(void) {
  int i, j, size, size_sec;

  std::clog << "" << endl;
  std::clog << "numMicroPhases_ " << numMicroPhases_ << endl;
  std::clog << "nnumICs_/numDCs_ " << numICs_ << " / " << numDCs_ << endl;
  std::clog << "numGEMPhases_ " << numGEMPhases_ << endl;
  std::clog << "numSolutionPhases_ " << numSolutionPhases_ << endl;
  std::clog << " " << endl;
  std::clog << "****************" << endl;
  std::clog << "vectors" << endl;
  size = microPhaseName_.size();
  std::clog << "microPhaseName_.size " << microPhaseName_.size() << endl;
  for (i = 0; i < size; i++) {
    std::clog << "   microPhaseName_[" << i << "] " << microPhaseName_[i]
              << endl;
  }
  std::clog << " " << endl;
  size = ICName_.size();
  std::clog << "ICName_.size " << ICName_.size() << endl;
  for (i = 0; i < size; i++) {
    std::clog << "   ICName_[" << i << "] " << ICName_[i] << endl;
  }
  size = DCName_.size();
  std::clog << "DCName_.size " << DCName_.size() << endl;
  for (i = 0; i < size; i++) {
    std::clog << "   DCName_[" << i << "] " << DCName_[i] << endl;
  }
  std::clog << " " << endl;
  size = GEMPhaseName_.size();
  std::clog << "GEMPhaseName_.size " << GEMPhaseName_.size() << endl;
  for (i = 0; i < size; i++) {
    std::clog << "   GEMPhaseName_[" << i << "] " << GEMPhaseName_[i] << endl;
  }
  size = microPhaseId_.size();
  std::clog << "microPhaseId_.size " << microPhaseId_.size() << endl;
  for (i = 0; i < size; i++) {
    std::clog << "   microPhaseId_[" << i << "] " << microPhaseId_[i] << endl;
  }

  std::clog << " " << endl;
  std::clog << "****************" << endl;
  std::clog << "maps" << endl;
  vector<int> second;
  // map<int,vector<int> > microPhaseMembers_;
  size = microPhaseMembers_.size();
  std::clog << "microPhaseMembers_.size " << size << endl;
  for (i = 0; i < size; i++) {
    std::clog << " " << endl;
    second = getMicroPhaseMembers(i);
    size_sec = second.size();
    std::clog << "   i/microPhaseName_/second.size " << i << " "
              << microPhaseName_[i] << " " << size_sec << endl;
    for (j = 0; j < size_sec; j++) {
      std::clog << "      second/microPhaseName_ " << second[j] << " "
                << microPhaseName_[second[j]] << endl;
    }
  }
  second.clear();

  std::clog << " " << endl;
  size = microPhaseDCMembers_.size();
  std::clog << "microPhaseDCMembers_.size " << size << endl;
  for (i = 0; i < size; i++) {
    second = getMicroPhaseDCMembers(i);
    size_sec = second.size();
    std::clog << "   second.size " << size_sec << endl;
    for (j = 0; j < size_sec; j++) {
      std::clog << "      second " << second[j] << endl;
    }
  }
  second.clear();

  std::clog << " " << endl;
  size = microPhaseToGEMPhase_.size();
  std::clog << "microPhaseToGEMPhase_.size " << size << endl;
  for (i = 0; i < size; i++) {
    second = getMicroPhaseToGEMPhase(i);
    size_sec = second.size();
    std::clog << "   second.size " << size_sec << endl;
    for (j = 0; j < size_sec; j++) {
      std::clog << "      second " << second[j] << endl;
    }
  }

  std::clog << " " << endl;
  std::clog << "****************" << endl;
  std::clog << "maps" << endl;

  std::clog << "numMicroPhases_ " << numMicroPhases_ << endl;
  size = microPhaseIdLookup_.size();
  if (size == numMicroPhases_) {
    std::clog << "microPhaseIdLookup_.size() OK! " << size << endl;
  } else {
    std::clog << "error -> microPhaseIdLookup_.size() /= numMicroPhases_ : "
              << size << " / " << numMicroPhases_ << endl;
    std::clog << "STOP";
    exit(1);
  }
  for (i = 0; i < size; i++) {
    std::clog << "   " << microPhaseName_[i] << " "
              << getMicroPhaseIdLookup(microPhaseName_[i]) << endl;
  }

  std::clog << " " << endl;
  std::clog << "numICs_" << numICs_ << endl;
  // map<string,int> ICIdLookup_;
  size = ICIdLookup_.size();
  if (size == numICs_) {
    std::clog << "ICIdLookup_.size() OK! " << size << endl;
  } else {
    std::clog << "error -> ICIdLookup_.size() /= numICs_ : " << size << " / "
              << numICs_ << endl;
    std::clog << "STOP";
    exit(1);
  }
  for (i = 0; i < size; i++) {
    std::clog << "   " << ICName_[i] << " " << getICIdLookup(ICName_[i])
              << endl;
  }

  std::clog << " " << endl;
  std::clog << "numDCs_" << numDCs_ << endl;
  // map<string,int> DCIdLookup_;
  size = DCIdLookup_.size();
  if (size == numDCs_) {
    std::clog << "DCIdLookup_.size() OK! " << size << endl;
  } else {
    std::clog << "error -> DCIdLookup_.size() /= numDCs_ : " << size << " / "
              << numDCs_ << endl;
    std::clog << "STOP";
    exit(1);
  }
  for (i = 0; i < size; i++) {
    std::clog << "   " << DCName_[i] << " " << getDCIdLookup(DCName_[i])
              << endl;
  }

  std::clog << " " << endl;
  std::clog << "numGEMPhases_ " << numGEMPhases_ << endl;
  // map<string,int> GEMPhaseIdLookup_
  size = GEMPhaseIdLookup_.size();
  if (size == numGEMPhases_) {
    std::clog << "GEMPhaseIdLookup_.size() OK! " << size << endl;
  } else {
    std::clog << "error -> GEMPhaseIdLookup_.size() /= numGEMPhases_ : " << size
              << " / " << numGEMPhases_ << endl;
    std::clog << "STOP";
    exit(1);
  }
  for (i = 0; i < size; i++) {
    std::clog << "   " << GEMPhaseName_[i] << " "
              << getGEMPhaseIdLookup(GEMPhaseName_[i]) << endl;
  }
}

void ChemicalSystem::writeSatElectrolyteGasConditions(void) {
  int DCId;
  double DCconc;  // mol/kgw units
  double DCmoles; // mol units
  std::clog << endl
            << "ChemicalSystem::writeSatElectrolyteGasConditions" << endl;
  if (isSaturated_) {
    std::clog << "   - saturated : 1 " << endl;
  } else {
    std::clog << "   - saturated : 0 " << endl;
  }

  bool initial = false;
  bool fixed = false;

  if (initialSolutionComposition_.size() > 0)
    initial = true;
  if (fixedSolutionComposition_.size() > 0)
    fixed = true;

  if (initial) {
    std::clog << "   - hydration starts with a given electrolyte composition :"
              << endl;
    std::clog << "      condition - initial" << endl;
    for (const auto &dc : initialSolutionComposition_) {
      DCId = dc.first;
      if (DCId != waterDCId_) {
        DCconc = dc.second;
        std::clog << "        DCId = " << std::setw(3) << std::right << DCId
                  << "   DCName = " << std::setw(15) << std::left
                  << DCName_[DCId] << "   DCconc = " << DCconc << " mol/kgw"
                  << endl;
      }
    }

    // JWB: 2025 December 22
    // Any dissolved species can be initial or fixed, but not both. So any
    // species designated as fixed is automatically included in initial
    for (const auto &dc : fixedSolutionComposition_) {
      DCId = dc.first;
      if (DCId != waterDCId_) {
        DCconc = dc.second;
        std::clog << "        DCId = " << std::setw(3) << std::right << DCId
                  << "   DCName = " << std::setw(15) << std::left
                  << DCName_[DCId] << "   DCconc = " << DCconc << " mol/kgw"
                  << endl;
      }
    }
  }

  if (fixed) {
    std::clog
        << "   - during hydration the electrolyte has a fixed composition :"
        << endl;
    std::clog << "      condition - fixed" << endl;
    for (const auto &dc : fixedSolutionComposition_) {
      DCId = dc.first;
      if (DCId != waterDCId_) {
        DCconc = dc.second;
        std::clog << "        DCId = " << std::setw(3) << std::right << DCId
                  << "   DCName = " << std::setw(15) << std::left
                  << DCName_[DCId] << "   DCconc = " << DCconc << " mol/kgw"
                  << endl;
      }
    }
  }
  if (!fixed && !initial) {
    std::clog
        << "   - hydration starts without any dissolved ionic species (pure "
           "water)"
        << endl;
  }

  if (attackSolutionComposition_.size() > 0) {
    std::clog << "   - after hydration, simulation continues with an attack - "
                 "solution composition being :"
              << endl;
    std::clog << "      condition - attack" << endl;
    for (const auto &dc : attackSolutionComposition_) {
      DCId = dc.first;
      if (DCId != waterDCId_) {
        DCconc = dc.second;
        std::clog << "        DCId = " << DCId
                  << "   DCName = " << DCName_[DCId] << "   DCconc = " << DCconc
                  << " mol/kgw" << endl;
      }
    }
  }

  initial = false;
  fixed = false;
  if (initialGasComposition_.size() > 0)
    initial = true;
  if (fixedGasComposition_.size() > 0)
    fixed = true;

  if (initial) {
    std::clog << "   - hydration starts in an atmosphere having an initial gas "
                 "composition :"
              << endl;
    std::clog << "      gas - initial" << endl;
    for (const auto &dc : initialGasComposition_) {
      DCId = dc.first;
      DCmoles = dc.second;
      std::clog << "        DCId = " << DCId << "   DCName = " << DCName_[DCId]
                << "   DCmoles = " << DCmoles << " mol" << endl;
    }
  }
  if (fixed) {
    std::clog << "   - during hydration the atmosphere has a fixed gas "
                 "composition :"
              << endl;
    std::clog << "      gas - fixed" << endl;
    for (const auto &dc : fixedGasComposition_) {
      DCId = dc.first;
      DCmoles = dc.second;
      std::clog << "        DCId = " << DCId << "   DCName = " << DCName_[DCId]
                << "   DCmoles = " << DCmoles << " mol" << endl;
    }
  }
  if (!fixed && !initial) {
    std::clog << "   - hydration takes place in an inert atmosphere" << endl;
  }
  if (attackGasComposition_.size() > 0) {
    std::clog
        << "   - after hydration, simulation continues with gas attack - gas "
           "composition being :"
        << endl;
    std::clog << "      condition - attack" << endl;
    for (const auto &dc : attackGasComposition_) {
      DCId = dc.first;
      if (DCId != waterDCId_) {
        DCconc = dc.second;
        std::clog << "        DCId = " << DCId
                  << "   DCName = " << DCName_[DCId] << "   DCconc = " << DCconc
                  << " mol/kgw" << endl;
      }
    }
  }

  if (attackSolutionComposition_.size() == 0 &&
      attackGasComposition_.size() == 0) {
    std::clog
        << "   - after hydration, no attack (electyrolyte/gas) takes place"
        << endl;
  }
  return;
}

void ChemicalSystem::applyMeniscusWaterCorrection(const double kelvinRH) {

  if (waterDCId_ < 0)
    return;

  const DATACH *dch = node_->pCSD();
  if (dch == NULL || dch->nTp <= 0 || dch->nPp <= 0)
    return;

  ///
  /// Snapshot before the first write, one value per (T, P) lookup point.
  /// DC_G0 returns the LIVE value, so once a correction has been applied there
  /// is no way back to the baseline; taking it here, once, is what keeps
  /// repeated calls from compounding.
  ///
  /// The `false` argument is not optional: DC_G0 normalises by RT when its
  /// `norm` parameter is left at its default of true, and Set_DC_G0 wants
  /// J/mol.
  ///

  const long int numT = dch->nTp;
  const long int numP = dch->nPp;
  if (waterG0Baseline_.empty()) {
    waterG0Baseline_.resize(numT * numP, 0.0);
    for (long int k = 0; k < numP; k++) {
      for (long int j = 0; j < numT; j++) {
        waterG0Baseline_[k * numT + j] =
            node_->DC_G0(waterDCId_, dch->Pval[k], dch->TKval[j], false);
      }
    }
  }

  ///
  /// ln h is negative, so this LOWERS G0 and makes water more stable, which is
  /// what a concave meniscus does. h >= 1 restores the baseline exactly, so a
  /// saturated run is untouched.
  ///

  double shift = 0.0;
  if (kelvinRH > 0.0 && kelvinRH < 1.0) {
    shift = GASCONSTANT * T_ * log(kelvinRH);
  }

  ///
  /// Set_DC_G0 can write only a lookup grid point, and GEMS interpolates
  /// between grid points in both T and P. Writing the same shift into every
  /// point therefore makes the interpolated value at the run's (T, P) exactly
  /// baseline + shift, wherever the run temperature falls. (It used to write
  /// only the point the run temperature resolved to, so off-grid temperatures
  /// got no correction at all.) Every point is rewritten from its baseline,
  /// so the operation stays absolute, not cumulative.
  ///

  for (long int k = 0; k < numP; k++) {
    for (long int j = 0; j < numT; j++) {
      node_->Set_DC_G0(waterDCId_, dch->Pval[k], dch->TKval[j],
                       waterG0Baseline_[k * numT + j] + shift);
    }
  }
  waterG0Shift_ = shift;

  return;
}

double ChemicalSystem::calcCSHPsi(const int gemId, double &siMoles,
                                  double &waterMoles) {

  ///
  /// psi is expressed on the Allen basis (constants at the top of this file).
  /// Approximation: the run's Ca/Si (about 1.6 in portlandite-saturated
  /// paste) is not rescaled to Allen's 1.7, roughly a 3 % error in V_sCSH.
  ///

  /// Si and H2O held in the CSHQ solid, summed over its end-members.

  const int siId = getICId("Si");
  const int hId = getICId("H");
  siMoles = 0.0;
  waterMoles = 0.0;
  const vector<int> members = getGEMPhaseDCMembers(gemId);
  for (const int dc : members) {
    siMoles += DCMoles_[dc] * getDCStoich(dc, siId);
    waterMoles += 0.5 * DCMoles_[dc] * getDCStoich(dc, hId);
  }
  if (siMoles <= 0.0)
    return (-1.0);

  /// psi = V_w / (V_sCSH + V_w), with liquid water counted as Konigsberger
  /// counts it: aqueous water plus the gel water hidden in the GEMS solid.

  const double waterVm = getDCMolarVolume(waterDCId_); // m3/mol
  const double excessWater =
      std::max(0.0, waterMoles - ALLEN_SOLID_CSH_WATER_PER_SI * siMoles);
  const double liquidWater = (DCMoles_[waterDCId_] + excessWater) * waterVm;
  const double allenSolid = siMoles * ALLEN_SOLID_CSH_VOLUME_PER_SI;
  return (liquidWater / (allenSolid + liquidWater));
}

CSHGelProperties
ChemicalSystem::getCSHGelProperties(const double meniscusDiameter) {

  CSHGelProperties props = {false, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

  std::map<std::string, int>::iterator gp = GEMPhaseIdLookup_.find(CSHGEMName);
  std::map<std::string, int>::iterator mp =
      microPhaseIdLookup_.find(CSHGEMName);
  if (gp == GEMPhaseIdLookup_.end() || mp == microPhaseIdLookup_.end())
    return props;
  const int gemId = gp->second;
  const int microId = mp->second;

  /// GEMS phase volume [m3] and mass [g], both in the per-100-g frame, so
  /// their ratio is a physical density.
  const double solidVolume = GEMPhaseVolume_[gemId];
  const double solidMass = GEMPhaseMass_[gemId];
  if (solidVolume <= 0.0 || solidMass <= 0.0)
    return props;

  /// Before the first equilibration GEMS reports a CSHQ volume and mass
  /// carried over from the input DBR but no CSHQ moles; that is not a
  /// simulation result, so nothing is reported until the solid holds Si.

  double siMoles = 0.0;
  double waterMoles = 0.0;
  const double psi = calcCSHPsi(gemId, siMoles, waterMoles);
  if (psi < 0.0)
    return props;

  const double phi = microPhasePoreVolumeFraction_[microId];
  const double waterVm = getDCMolarVolume(waterDCId_); // m3/mol
  const double waterDensity = DCMolarMass_[waterDCId_] / (waterVm * 1.0e6);

  props.present = true;
  props.gelPorosity = phi;
  props.solidDensity = solidMass / (solidVolume * 1.0e6);
  props.satGelDensity =
      props.solidDensity * (1.0 - phi) + waterDensity * phi;
  props.waterPerSi = waterMoles / siMoles;
  props.psi = psi;

  /// The same envelope, with the gel water GEMS holds inside its solid
  /// (above Allen's 1.8 H2O per Si) counted as pore water, as NMR counts it.
  /// The envelope is solidVolume / (1 - phi) on either basis.
  const double excessWater =
      std::max(0.0, waterMoles - ALLEN_SOLID_CSH_WATER_PER_SI * siMoles);
  props.allenGelPorosity =
      phi + excessWater * waterVm * (1.0 - phi) / solidVolume;

  /// Water fills pores smallest-first, so every CSHQ gel pore finer than the
  /// meniscus is full and every coarser one is empty.

  props.gelPoreSaturation = 1.0;
  if (meniscusDiameter > 0.0) {
    double total = 0.0;
    double filled = 0.0;
    for (const PoreSizeData &row : poreSizeDistribution_[microId]) {
      total += row.volfrac;
      if (row.diam <= meniscusDiameter)
        filled += row.volfrac;
    }
    if (total > 0.0)
      props.gelPoreSaturation = filled / total;
  }

  return props;
}

void ChemicalSystem::setElectrolyteComposition(bool doAttack) {
  int DCId;
  double DCconc = 0.0; // mol/kgw units
  double waterMoles = DCMoles_[waterDCId_];
  double waterMass = 0.001 * waterMoles * waterMolarMass_; // in kg

  if (doAttack) {
    std::clog << "        ChemicalSystem::setElectrolyteComposition - "
                 "doAttack/waterMass : "
              << doAttack << " / " << waterMass << endl;

    if (attackSolutionComposition_.size() > 0) {
      for (const auto &dc : attackSolutionComposition_) {
        DCId = dc.first;
        if (DCId != waterDCId_) {
          DCconc = dc.second;
          DCMoles_[DCId] = DCconc * waterMass;
        }
        std::clog
            << "        ChemicalSystem::setElectrolyteComposition attack - "
               "waterMass/DCconc/DCMoles_/DCId/DCName : "
            << waterMass << " / " << DCconc << " / " << DCMoles_[DCId] << " / "
            << DCId << " / " << DCName_[DCId] << endl;
      }
    } else {
      std::clog << endl
                << "ChemicalSystem::setElectrolyteComposition() error : "
                << endl;
      std::clog << "doAttack is true but attackSolutionComposition_.size() = "
                << attackSolutionComposition_.size() << endl;
      std::clog << endl << "stop program!" << endl;
      exit(0);
    }
  } else if (fixedSolutionComposition_.size() > 0) {
    double chargeAdded = 0.0;
    for (const auto &dc : fixedSolutionComposition_) {
      DCId = dc.first;
      if (DCId != waterDCId_) {
        DCconc = dc.second;
        double targetDCMoles = DCconc * waterMass;
        double currentDCMoles = DCMoles_[DCId];
        double deltaDCMoles = targetDCMoles - currentDCMoles;

        // Set the DC moles to the target value
        DCMoles_[DCId] = targetDCMoles;
        chargeAdded += deltaDCMoles * DCCharge_[DCId];

        // That is the whole correction. GEM_from_MT builds the composition
        // from DCMoles_ and then adds ICMoles_, so the elements must not be
        // added to ICMoles_ as well. Before 6.0.6 they were, which counted
        // every correction twice and held Ca about 6 % above its target.

        // NOTE: We deliberately do NOT constrain DCLowerLimit_ /
        // DCUpperLimit_ around the target here. That was tried in this
        // same session and had a fatal side effect: pinning the DC
        // (even with 5% slack) means the reactant's kinetic dissolution
        // products can't leave the aqueous phase into the "reservoir",
        // because the DC cap forces GEMS to instead reject the extra
        // Ca and effectively suppress dissolution. Alite DOR collapsed
        // to essentially zero in the Garrault fixtures with bounds
        // active. The right semantics for `condition: "fixed"` is
        // "reservoir absorbs / supplies as needed", which resetting
        // DCMoles_ in both directions already does. GEMS then re-partitions
        // the held elements among their complexes, so a single ion can
        // drift from its target, but the total stays within about 0.5 %
        // (Garrault runs, 11 and 22 mM Ca).

        std::clog << "        ChemicalSystem::setElectrolyteComposition fixed  - "
                     "waterMass/DCconc/DCMoles_/deltaDC/DCId/DCName : "
                  << waterMass << " / " << DCconc << " / " << DCMoles_[DCId]
                  << " / " << deltaDCMoles << " / " << DCId << " / "
                  << DCName_[DCId] << endl;
      }
    }
    balanceFixedReset(chargeAdded);
  }
}

void ChemicalSystem::balanceFixedReset(double chargeAdded) {
  if (std::fabs(chargeAdded) < 1.0e-15)
    return;

  const int hId = getDCId("H+");
  const int ohId = getDCId("OH-");
  const bool pHIsFixed = fixedSolutionComposition_.count(hId) > 0 ||
                         fixedSolutionComposition_.count(ohId) > 0;

  // The ions that can leave, and the charge they carry
  vector<int> leavingDCs;
  double available = 0.0;
  for (int dc = 0; dc < numDCs_; dc++) {
    if (DCClassCode_[dc] != 'S' && DCClassCode_[dc] != 'T')
      continue; // not a dissolved species
    if (DCCharge_[dc] * chargeAdded <= 0.0)
      continue; // neutral, or the wrong sign
    if (fixedSolutionComposition_.count(dc) > 0)
      continue;
    if (pHIsFixed && (dc == hId || dc == ohId))
      continue;
    leavingDCs.push_back(dc);
    available += std::fabs(DCCharge_[dc]) * DCMoles_[dc];
  }

  // Every one of them loses the same fraction
  const double surplus = std::fabs(chargeAdded);
  const double fraction =
      (available > 0.0) ? std::min(1.0, surplus / available) : 0.0;
  for (int dc : leavingDCs)
    DCMoles_[dc] *= (1.0 - fraction);

  std::clog << "        ChemicalSystem::balanceFixedReset - "
               "chargeAdded/fraction : "
            << chargeAdded << " / " << fraction << endl;

  const double remainder = surplus - fraction * available;
  if (remainder > 1.0e-6 * surplus) {
    const int balanceId = (chargeAdded > 0.0) ? ohId : hId;
    DCMoles_[balanceId] += remainder;
    std::clog << "        WARNING: ChemicalSystem::balanceFixedReset - too few "
                 "ions to balance the charge; added "
              << remainder << " mol of " << DCName_[balanceId] << endl;
  }
}

void ChemicalSystem::setInitialElectrolyteComposition(void) {
  int DCId;
  double DCconc = 0.0; // mol/kgw units
  double waterMoles = DCMoles_[waterDCId_];
  double waterMass = 0.001 * waterMoles * waterMolarMass_; // in kg

  // Minimum concentration to ensure IC moles stay above IC_FLOOR.
  // IC_FLOOR / waterMass gives the concentration (mol/kg) that would produce
  // exactly IC_FLOOR moles of the corresponding IC. Concentrations below this
  // are overridden to prevent GEMS R-matrix degeneration.
  double minConc = (waterMass > 0.0) ? (IC_FLOOR / waterMass) : 1.0e-4;

  // Track any overrides for UI notification
  std::vector<std::string> overrideMessages;

  std::clog << endl
            << "  ChemicalSystem::setInitialElectrolyteComposition -"
               " initialSolutionComposition_.size() = "
            << initialSolutionComposition_.size()
            << " :  waterMoles = " << waterMoles
            << "  &   waterMass = " << waterMass
            << "  &   minConc = " << minConc << " mol/kg" << endl;
  if (initialSolutionComposition_.size() > 0) {
    for (auto &dc : initialSolutionComposition_) {
      DCId = dc.first;
      if (DCId != waterDCId_) {
        DCconc = dc.second;
        if (DCconc > 0.0 && DCconc < minConc) {
          std::clog << "    WARNING: " << DCName_[DCId]
                    << " concentration " << DCconc
                    << " mol/kg is below minimum " << minConc
                    << " mol/kg (based on IC_FLOOR=" << IC_FLOOR
                    << " mol). Overriding to " << minConc << endl;
          std::ostringstream msg;
          msg << DCName_[DCId] << ": " << DCconc << " -> " << minConc
              << " mol/kg";
          overrideMessages.push_back(msg.str());
          DCconc = minConc;
          dc.second = minConc; // Update the stored value too
        }
        DCMoles_[DCId] = DCconc * waterMass;
        std::clog << "    DCId = " << std::setw(3) << std::right << DCId
                  << " / " << std::setw(15) << std::left << DCName_[DCId]
                  << " :  conc = " << DCconc
                  << "   DCMoles_ = " << DCMoles_[DCId] << endl;
      }
    }
  }
  std::clog << endl
            << "  ChemicalSystem::setInitialElectrolyteComposition -"
               " fixedSolutionComposition_.size() = "
            << fixedSolutionComposition_.size()
            << " :  waterMoles = " << waterMoles
            << "  &   waterMass = " << waterMass << endl;
  if (fixedSolutionComposition_.size() > 0) {
    for (auto &dc : fixedSolutionComposition_) {
      DCId = dc.first;
      if (DCId != waterDCId_) {
        DCconc = dc.second;
        if (DCconc > 0.0 && DCconc < minConc) {
          std::clog << "    WARNING: " << DCName_[DCId]
                    << " (fixed) concentration " << DCconc
                    << " mol/kg is below minimum " << minConc
                    << " mol/kg. Overriding to " << minConc << endl;
          std::ostringstream msg;
          msg << DCName_[DCId] << " (fixed): " << DCconc << " -> " << minConc
              << " mol/kg";
          overrideMessages.push_back(msg.str());
          DCconc = minConc;
          dc.second = minConc;
        }
        DCMoles_[DCId] = DCconc * waterMass;
        std::clog << "    DCId = " << std::setw(3) << std::right << DCId
                  << " / " << std::setw(15) << std::left << DCName_[DCId]
                  << " :  conc = " << DCconc
                  << "   DCMoles_ = " << DCMoles_[DCId] << endl;
      }
    }
  }

  // The requested composition was checked for charge balance when it was read,
  // but raising ions to minConc one at a time breaks it: K+ and SO4-2 at 2:1
  // both end up at minConc. GEMS keeps whatever net charge it is given, which
  // shifts the hydroxide, so balance it here with H+ or OH-.
  if (!overrideMessages.empty()) {
    double netCharge = 0.0;
    for (const auto &dc : initialSolutionComposition_) {
      if (dc.first != waterDCId_)
        netCharge += dc.second * waterMass * DCCharge_[dc.first];
    }
    for (const auto &dc : fixedSolutionComposition_) {
      if (dc.first != waterDCId_)
        netCharge += dc.second * waterMass * DCCharge_[dc.first];
    }
    if (std::fabs(netCharge) > 1.0e-15) {
      const int balanceId = getDCId((netCharge > 0.0) ? "OH-" : "H+");
      DCMoles_[balanceId] += std::fabs(netCharge);
      std::clog << "    Raised concentrations left a net charge of "
                << netCharge << " mol; balanced with " << DCName_[balanceId]
                << endl;
    }
  }

  // Write overrides to a JSON file so the UI can notify the user
  if (!overrideMessages.empty()) {
    std::clog << endl
              << "  *** " << overrideMessages.size()
              << " electrolyte concentration(s) were overridden to ensure "
              << "numerical stability (IC_FLOOR = " << IC_FLOOR << " mol) ***"
              << endl;
    std::ofstream warnFile("concentration_overrides.json", std::ios::out);
    if (warnFile) {
      warnFile << "{\n";
      warnFile << "  \"message\": \"Some electrolyte concentrations were below "
                  "the minimum required for numerical stability and were "
                  "automatically increased.\",\n";
      warnFile << "  \"ic_floor_mol\": " << IC_FLOOR << ",\n";
      warnFile << "  \"min_concentration_mol_per_kg\": " << minConc << ",\n";
      warnFile << "  \"water_mass_kg\": " << waterMass << ",\n";
      warnFile << "  \"overrides\": [\n";
      for (size_t i = 0; i < overrideMessages.size(); ++i) {
        warnFile << "    \"" << overrideMessages[i] << "\"";
        if (i + 1 < overrideMessages.size()) warnFile << ",";
        warnFile << "\n";
      }
      warnFile << "  ]\n";
      warnFile << "}\n";
      warnFile.close();
    }
  }
}

void ChemicalSystem::setGasComposition(bool doAttack) {
  int DCId;
  double DCmoles; // mole units

  if (doAttack) {
    if (attackGasComposition_.size() > 0) {
      for (const auto &dc : attackGasComposition_) {
        DCId = dc.first;
        DCmoles = dc.second;
        DCMoles_[DCId] = DCmoles;
        std::clog << "        ChemicalSystem::setGasComposition attack - "
                     "DCMoles_/DCId/DCName : "
                  << DCMoles_[DCId] << " / " << DCId << " / " << DCName_[DCId]
                  << endl;
      }
    }
  } else if (fixedGasComposition_.size() > 0) {
    for (const auto &dc : fixedGasComposition_) {
      DCId = dc.first;
      DCmoles = dc.second;
      DCMoles_[DCId] = DCmoles;
    }
  }
}

void ChemicalSystem::setInitialGasComposition(void) {
  int DCId;
  double DCmoles; // mole units

  if (initialGasComposition_.size() > 0) {
    for (const auto &dc : initialGasComposition_) {
      DCId = dc.first;
      DCmoles = dc.second;
      DCMoles_[DCId] = DCmoles;
    }
  } else if (fixedGasComposition_.size() > 0) {
    for (const auto &dc : fixedGasComposition_) {
      DCId = dc.first;
      DCmoles = dc.second;
      DCMoles_[DCId] = DCmoles;
    }
  }
}

double ChemicalSystem::calculateCrystalStrain(int growPhId, double poreVolFrac,
                                              double Kp, double Ks) {
  double crystalStrain = -1.0; // 0.0;

  ///
  /// Crystallization pressure only exists if the solution is supersaturated,
  /// which means that \f$\beta > 1\f$.
  ///

  if (microPhaseSI_[growPhId] > 1.0) {

    ///
    /// Estimate the hydrostatic pressure in the pore solution as 1 atmosphere
    /// Unit of pressure for this calculation is MPa
    ///

    double pl = 0.101;

    ///
    /// The assumed largest radius of voxel-scale pores offering entrance
    /// into gel porosity of C-S-H or other nanoporous component.
    /// 500 nm is chosen because it is half the size of a typical lattice
    /// site in THAMES (although the lattice resolution can be varied in
    /// the future if desired, so we may want to revisit this assumption).
    /// Unit of length for this calculation is millimeters.
    ///

    double r = 5.0e-4;

    ///
    /// Thickness of liquid film separating the crystallizing solid and
    /// the pore walls, assumed to be 1 nm.
    /// Unit of length for this calculation is millimeters.
    ///

    double delta = 1.0e-6;

    ///
    /// Crystal-liquid surface energy, assumed to be 100 mJ/m<sup>2</sup>.
    /// Unit of surface energy for this calculation is N/mm.
    ///

    double gamma = 1.0e-4; // N/mm

    ///
    /// Stress-free molar volume of the growing crystal
    /// Units of molar volume for this calcualtion is mm<sup>3</sup>/mol.
    ///
    /// @note This could be loaded up directly from the GEM CSD, rather than
    ///       hardwiring it into the code here.
    ///

    double Vc = 7.070e5;

    ///
    /// The ideal gas constant, with units of (N mm)/(mol K)
    ///

    double Rg = 8.314e3; // gas constant; N.mm/mol.K

    if (verbose_) {
      std::clog
          << "ChemicalSystem::calculateCrystalStrain SI for this phase is: "
          << microPhaseSI_[growPhId] << endl;
      std::clog.flush();
    }

    ///
    /// Calculate the crystal mean curvature in equilibrium with the
    /// solution with this saturation index (Thompson-Freundlich effect)
    ///

    double kcr = Rg * T_ * log(microPhaseSI_[growPhId]) / (Vc * gamma);

    ///
    /// If the portion of the crystal near the wall is a hemispherical cap,
    /// then the mean curvature is 2/r, where r is the radius of curvature
    /// of the crystal.  Therefore, the smallest pore within which the crystal
    /// can fit is delta larger than this.
    ///

    double rcr = (2.0 / kcr) + delta;

    ///
    /// Crystallization pressure associated with this pore size
    ///

    double pa = 2.0 * gamma * (1.0 / (rcr - delta) - 1.0 / (r - delta));

    ///
    /// Strain can be retrieved from the stress via the effective elastic
    /// of the porous medium (poromechanics assumption)
    ///

    crystalStrain =
        (1.0 / (3.0 * Kp) - 1.0 / (3.0 * Ks)) * (poreVolFrac * pa + pl);

    if (verbose_) {
      std::clog << "ChemicalSystem::calculateCrystalStrain crystalStrain = "
                << crystalStrain << endl;
      std::clog.flush();
    }
  }

  return crystalStrain;
}

void ChemicalSystem::updateMicroPhaseMasses(int pid, double val, int called) {
  int DCId = 0;
  if (pid > ELECTROLYTEID) {
    microPhaseMassDissolved_[pid] = microPhaseMass_[pid] - val;
    microPhaseMass_[pid] = val;

    DCId = getMicroPhaseDCMembers(pid, 0);
    double v0 = node_->DC_V0(DCId, P_, T_);
    double dcmm = getDCMolarMass(DCId);
    if (dcmm < 1.0e-9) {
      FloatException fex("ChemicalSystem", "updateKCMicroPhaseMassess",
                         "Divide by zero (dcmm)");
      fex.printException();
      exit(1);
    }
    // setMicroPhaseVolume(pid, (val * v0 / dcmm));
    microPhaseVolume_[pid] = val * v0 / dcmm;
    if (verbose_) {
      if (called == 0) {
        std::clog << "    ChemicalSystem::updateMicroPhaseMassess for pid = "
                  << std::setw(3) << std::right << pid << " : " << std::setw(15)
                  << std::left << microPhaseName_[pid]
                  << " (called = 0) => updated scaledMass = " << val
                  << " and volume = " << microPhaseVolume_[pid] << endl;
      } else {
        std::clog << "    ChemicalSystem::updateMicroPhaseMassess for pid = "
                  << std::setw(3) << std::right << pid << " : " << std::setw(15)
                  << std::left << microPhaseName_[pid]
                  << " (called = 1) => updated scaledMass = " << val
                  << " and volume = " << microPhaseVolume_[pid] << endl;
      }
      std::clog.flush();
    }
  } else {
    std::clog << endl
              << "   error in ChemicalSystem::setKCMicroPhaseMasses : pid = "
              << pid << endl;
    std::clog << endl << "   exit" << endl;
    exit(1);
  }
}

std::vector<float> ChemicalSystem::getRGBf(int pid) {
  std::string mPhName = microPhaseName_[pid];
  std::map<std::string, elemColor>::iterator p = colorN_.find(mPhName);
  if (p != colorN_.end()) {
    return colorN_[mPhName].rgbf;
  } else {
    std::clog << endl
              << "**********************************************" << endl;
    std::clog << endl
              << "   Microphase " << mPhName
              << " has no associated rgb values by default!" << endl;
    std::clog << endl << "   => program stops !" << endl;
    std::clog << endl
              << "Please add in the chemistry file before " << mPhName
              << " close phase definition tag (</phase>)," << endl
              << "the following lines replacing VALUE with convenient integer "
                 "numbers in [0,255]: "
              << endl;
    std::clog << endl << "<display_data>" << endl;
    std::clog << " <red> VALUE </red>" << endl;
    std::clog << " <green> VALUE </green>" << endl;
    std::clog << " <blue> VALUE </blue>" << endl;
    std::clog << " <gray> VALUE </gray>" << endl;
    std::clog << "</display_data>" << endl;
    std::clog << endl
              << "The following microphaseses are defined by default in THAMES "
                 "3.0.0: "
              << endl;
    int i = 0;
    for (const auto &phase : colorN_) {
      std::clog << "   " << std::setw(3) << i << " : " << std::setw(15)
                << std::left << phase.first << std::setw(5) << std::right
                << "rgb:" << std::setw(5) << phase.second.rgb[0] << std::setw(5)
                << phase.second.rgb[1] << std::setw(5) << phase.second.rgb[2]
                << std::setw(10) << "gray:" << std::setw(5) << phase.second.gray
                << endl;
      i++;
    }
    std::clog << endl
              << "After modifying and saving the simparams.json file, please "
                 "restart the program."
              << endl
              << endl;
    exit(0);
  }
}

std::vector<int> ChemicalSystem::getRGB(int pid) {
  std::string mPhName = microPhaseName_[pid];
  std::map<std::string, elemColor>::iterator p = colorN_.find(mPhName);
  if (p != colorN_.end()) {
    return colorN_[mPhName].rgb;
  } else {
    std::clog << endl
              << "**********************************************" << endl;
    std::clog << endl
              << "   Microphase " << mPhName
              << " has no associated rgb values by default!" << endl;
    std::clog << endl << "   => program stops !" << endl;
    std::clog << endl
              << "Please add in the simparams.json file before " << mPhName
              << " close phase definition tag (</phase>)," << endl
              << "the following lines replacing VALUE with convenient integer "
                 "numbers in [0,255]: "
              << endl;
    std::clog << endl << "<display_data>" << endl;
    std::clog << " <red> VALUE </red>" << endl;
    std::clog << " <green> VALUE </green>" << endl;
    std::clog << " <blue> VALUE </blue>" << endl;
    std::clog << " <gray> VALUE </gray>" << endl;
    std::clog << "</display_data>" << endl;
    std::clog << endl
              << "The following microphaseses are defined by default in THAMES "
                 "3.0.0: "
              << endl;
    int i = 0;
    for (const auto &phase : colorN_) {
      std::clog << "   " << std::setw(3) << i << " : " << std::setw(15)
                << std::left << phase.first << std::setw(5) << std::right
                << "rgb:" << std::setw(5) << phase.second.rgb[0] << std::setw(5)
                << phase.second.rgb[1] << std::setw(5) << phase.second.rgb[2]
                << std::setw(10) << "gray:" << std::setw(5) << phase.second.gray
                << endl;
      i++;
    }
    std::clog << endl
              << "After modifying and saving the simparams.json file, please "
                 "restart the program."
              << endl
              << endl;
    exit(0);
  }
}

void ChemicalSystem::writeMicroPhases(void) {
  std::clog << endl;
  std::clog << "Microstructure phase quantities:" << endl;
  std::clog << "Name     Mass (g)     Volume (m3)" << endl;
  std::clog << "----     --------     -----------" << endl;
  int size = microPhaseName_.size();
  for (int i = 1; i < size; i++) {
    std::clog << microPhaseName_[i] << "     " << microPhaseMass_[i] << "     "
              << microPhaseVolume_[i] << endl;
  }
  std::clog << "Void     0.0    " << microVoidVolume_ << endl;
  std::clog << endl;
  std::clog.flush();
}

void ChemicalSystem::writePhaseMoles(void) {
  std::clog << endl;
  std::clog << "Vector of Phases:" << endl;
  for (int i = 0; i < numGEMPhases_; i++) {
    std::clog << "    " << GEMPhaseName_[i] << ": " << GEMPhaseMoles_[i]
              << " mol" << endl;
  }
  std::clog << endl;
  std::clog.flush();
}

void ChemicalSystem::writeDCH0() {
  std::clog << endl;
  std::clog << "Vector of Dependent Components:" << endl;
  for (int i = 0; i < numDCs_; i++) {
    std::clog << "    " << DCName_[i] << ": " << DCH0_[i] << " J/mol" << endl;
  }
  std::clog << endl;
  std::clog.flush();
}

void ChemicalSystem::writeDCMoles() {
  std::clog << endl;
  std::clog << "Vector of Dependent Components:" << endl;
  for (int i = 0; i < numDCs_; i++) {
    std::clog << "    DCId: " << DCIdLookup_[DCName_[i]] << "\t" << DCName_[i]
              << ": " << DCMoles_[i] << " mol"
              << " \tmolarVolume = " << getDCMolarVolume(i)
              << " \tvolume = " << DCMoles_[i] * getDCMolarVolume(i) << endl;
  }
  std::clog << endl;
  std::clog.flush();
}

void ChemicalSystem::writeICMoles(void) {
  std::clog << endl;
  std::clog << "Vector of Independent Components:" << endl;
  for (int i = 0; i < numICs_; i++) {
    std::clog << "    ICId: " << ICIdLookup_[ICName_[i]] << "\t" << ICName_[i]
              << ": " << ICMoles_[i] << " mol" << endl;
  }
  std::clog << endl;
  std::clog.flush();
  return;
}

int ChemicalSystem::getMicroPhaseDCMembers(const int idx, const int jdx) {

  try {
    // return microPhaseDCMembers_[idx][jdx];
    return microPhaseDCMembers_.at(idx).at(jdx);
  } catch (out_of_range &oor) {
    std::clog << endl
              << "   ChemicalSystem::getMicroPhaseDCMembers error :" << endl;
    std::clog << "     Could not find microPhaseDCMembers_ match to indexes "
                 "provided"
              << endl;
    std::clog << "     idx = " << idx << " & jdx = " << jdx << endl;
    if (idx > static_cast<int>(microPhaseDCMembers_.size()) - 1) {
      std::clog << "     microPhaseDCMembers_.size() = "
                << microPhaseDCMembers_.size() << endl;
    } else {
      std::clog << "     microPhaseDCMembers_.size() = "
                << microPhaseDCMembers_.size() << endl;
      std::clog << "     microPhaseDCMembers_[idx].size() = "
                << microPhaseDCMembers_[idx].size() << endl;
    }
    std::clog << endl << "   exit" << endl;
    exit(1);
  }
}

void ChemicalSystem::testDCinSimparamsFile(int cyc) {
  // for test of simparams.json - initial

  for (int i = 0; i < numDCs_; i++) {
    if (DCMoles_[i] > 0 && DCBelongsToSystem_[i] == false) {
      unknownDC_.push_back(i);
    }
  }
  int unknownDC_Size = unknownDC_.size();
  if (unknownDC_Size > 0) {
    bool testNotGas = false;
    std::clog
        << endl
        << endl
        << "    WORNING! ChemicalSystem::calculateState - cyc = " << cyc
        << "  :  GEMS predicts the existence of " << unknownDC_Size
        << " new DC(s) that THAMES doesn't include into simparams.json file :"
        << endl;
    int dcID;
    for (int i = 0; i < unknownDC_Size; i++) {
      dcID = unknownDC_[i];
      std::clog << "       DCId = " << std::setw(3) << std::right << dcID
                << "   DCMoles_[DCId] = " << DCMoles_[dcID]
                << "   DCName_[DCId] = " << std::setw(18) << std::left
                << DCName_[dcID] << "   GEMPhaseName_[DCId] = "
                << GEMPhaseName_[node_->DCtoPh_DBR(dcID)]
                // << "   DCVolume = "
                // << DCMoles_[dcID] * node_->DC_V0(dcID, P_, T_) // check!
                << endl;
      if (GEMPhaseName_[node_->DCtoPh_DBR(dcID)] != "gas_gen")
        testNotGas = true;
    }

    if (testNotGas) {
      std::clog << endl
                << endl
                << "   - before to restart THAMES, please add this "
                   "information to simparams.json file;"
                << endl;
      std::clog
          << "        for \"gemphasename\" = Electrolyte  =>  \"thamesname\" "
             "= ELECTROLYTE."
          << endl;
      std::clog << endl
                << "   - if necessary, add a new THAMES phase as a new "
                   "\"thamesname\" entry;"
                << endl;
      std::clog
          << "        in this case, you have to increase the \"numentries\" "
             "value as well."
          << endl;
      std::clog
          << endl
          << "   - as a THAMES phase you can define a new one, having the "
             "same \"thamesname\" with \"gemphasename\", or add one of the "
             "phases defined by default (unused):"
          << endl;
      vector<string> defaultNames = getDefaultMicroPhNames();
      bool nexist = true;
      int defaultNamesSize = defaultNames.size();
      for (int i = 0; i < defaultNamesSize; i++) {
        nexist = true;
        for (int j = 0; j < numMicroPhases_; j++) {
          if (defaultNames[i] == microPhaseName_[j]) {
            nexist = false;
            break;
          }
        }
        if (nexist)
          std::clog << "          " << defaultNames[i] << endl;
      }

      std::clog << endl
                << "   - have also a look to the <<" << jobRoot_
                << ".report>> file, \"List of Dependent Components\" section"
                << endl;

      std::clog << endl << endl << "stop" << endl;

      exit(0);
    } else {
      unknownDC_.clear();
      std::clog << endl << endl;
    }
  }
  // for test of simparams.json - final
}

// ============================================================================
// GEMS Convergence Accessor Methods (for adaptive time stepping)
// ============================================================================

double ChemicalSystem::getPCI(void) const {
  if (node_ && node_->pMulti()) {
    return node_->pMulti()->GetPM()->PCI;
  }
  return -1.0; // Invalid/unavailable
}

double ChemicalSystem::getDXM(void) const {
  if (node_ && node_->pMulti()) {
    return node_->pMulti()->GetPM()->DXM;
  }
  return -1.0; // Invalid/unavailable
}

long int ChemicalSystem::getDetailedIterations(long int &precLoops,
                                               long int &fiaIter,
                                               long int &ipmIter) const {
  if (node_) {
    return node_->GEM_Iterations(precLoops, fiaIter, ipmIter);
  }
  precLoops = fiaIter = ipmIter = 0;
  return 0;
}

double ChemicalSystem::getConvergenceRatio(void) const {
  double dxm = getDXM();
  if (dxm <= 0.0)
    return -1.0;
  return getPCI() / dxm;
}
