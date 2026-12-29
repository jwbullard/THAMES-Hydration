/**
@file global.h
@brief Declare and assign global variables for THAMES.

*/
#ifndef SRC_THAMESLIB_GLOBAL_H_
#define SRC_THAMESLIB_GLOBAL_H_

// #ifndef DEBUG
// #define DEBUG
// #endif

#include "../version.h"
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#define VOID 0
#define ELECTROLYTE 1
#define ALITE 2
#define BELITE 3
#define ALUMINATE 4
#define FERRITE 5
#define ARCANITE 6
#define THENARDITE 7

#define FIRSTCLINKER 2
#define LASTCLINKER 7

#include "../GEMS3K-standalone/GEMS3K/node.h"
#include "../Resources/include/nlohmann/json.hpp"

using json = nlohmann::json;

/**
@ brief Namespace for setting up global logging to a file
*/
namespace lgf {
inline std::string time_stamp() {
  const std::time_t t = std::time(nullptr);
  std::string str = std::ctime(std::addressof(t));
  str.pop_back();
  return str;
}

struct init_helper {
  explicit init_helper(std::string log_file_name) {

    // note: std:ios:out will overwrite the log file
    //       use std::ios:app to keep appending to the logfile
    fbuf.open(log_file_name, std::ios::app);
    old_buf = std::clog.rdbuf(std::addressof(fbuf));
  }

  ~init_helper() { std::clog.rdbuf(old_buf); }

  // non copyable, non assignable
  init_helper(const init_helper &) = delete;
  init_helper(init_helper &&) = delete;
  init_helper &operator=(const init_helper &) = delete;
  init_helper &operator=(init_helper &&) = delete;

private:
  std::filebuf fbuf;
  std::streambuf *old_buf;
};
} // namespace lgf

// String indicating THAMES version in the input microstructure file
inline const char VERSIONSTRING[] = "#THAMES:Version:";

// String indicating the voxel resolution in micrometers
// for the THAMES input microstructure file
inline const char IMGRESSTRING[] = "#THAMES:Image_Resolution:";

// String indicating the x dimension in voxels
// for the THAMES input microstructure file
inline const char XSIZESTRING[] = "#THAMES:X_Size:";

// String indicating the y dimension in voxels
// for the THAMES input microstructure file
inline const char YSIZESTRING[] = "#THAMES:Y_Size:";

// String indicating the z dimension in voxels
// for the THAMES input microstructure file
inline const char ZSIZESTRING[] = "#THAMES:Z_Size:";

// String indicating the Alite DC name
inline const char AliteDCName[] = "C3S";

// String indicating the Belite DC name
inline const char BeliteDCName[] = "C2S";

// String indicating the Aluminate DC name
inline const char AluminateDCName[] = "C3A";

// String indicating the Ferrite DC name
inline const char FerriteDCName[] = "C4AF";

// String indicating the liquid solution GEM Phase name
// @todo Make this general somehow
inline const char ElectrolyteGEMName[] = "Electrolyte";

// String indicating the liquid water DC name
// @todo Make this general somehow
inline const char WaterDCName[] = "H2O@";

// String indicating the CSH GEM Phase name
// @todo Make this general somehow
inline const char CSHGEMName[] = "CSHQ";

// String indicating the AFt GEM Phase name
// @todo Make this general somehow
//  inline const char AFTDCName[] = "ettringite";
inline const char AFTGEMName[] = "ettr";

// String indicating the AFt DC name
// @todo Make this general somehow
inline const char AFTDCName[] = "ettr";

// String indicating the monosulfate GEM Phase name
// @todo Make this general somehow
inline const char MonosulfGEMName[] = "C4AsH14";

// String indicating the monosulfate DC name
// @todo Make this general somehow
//  inline const char MonosulfGEMName[] = "C4AsH14";
inline const char MonosulfDCName[] = "monosulf14";

// String indicating the monocarboaluminate GEM Phase name
// @todo Make this general somehow
inline const char MonocarbGEMName[] = "C4AcH11";

// String indicating the hydrotalcite GEM Phase name
// @todo Make this general somehow
//  inline const char HydrotalcGEMName[] = "OH-hydrotalcite";
inline const char HydrotalcGEMName[] = "hydrotalc-pyro";

// String indicating a generic kinetic model
inline const char GenericType[] = "Generic";

// String indicating the Parrot Killoh Model
inline const char ParrotKillohType[] = "ParrotKilloh";

// String indicating the Standard Dissolution Model
inline const char StandardType[] = "Standard";

// String indicating the Pozzolanic Reaction Model
inline const char PozzolanicType[] = "Pozzolanic";

// String indicating the Saturating Rate Model (Bullard 2015 / Han 2025 Eq. 7)
inline const char SaturatingRateType[] = "SaturatingRate";

// String for the command to convert between image files (Imagemagick)
inline const std::string ConvertCommand = "magick";

// Flag to indicate exiting the program
inline const int QUIT_PROGRAM = 1;

// Flag to indicate simulation of hydration only
inline const int HYDRATION = 2;

// Flag to indicate simulation of leaching only
inline const int LEACHING = 3;

// Flag to indicate simulation of external sulfate only
inline const int SULFATE_ATTACK = 4;

// Flag to indicate standalone elastic calculation on a microstructure
inline const int ELASTIC_CALC = 5;

// Flag to indicate kinetic equations handled within code (NOT USED)
inline const int INTERNAL_KINETICS = 0;

// Flag to indicate kinetics is done a priori outside the code (NOT USED)
inline const int EXTERNAL_KINETICS = 1;

// Normal return condition flag (NOT USED)
inline const int RETURN_NORMAL = 0;

// Flag to indicate an element is out of bounds (NOT USED)
inline const int DB_EOB = 1;

// Flag to indicate call to GEM failed (NOT USED)
inline const int GEMRUN_ERROR = 1;

// Flag to indicate that a lattice element is out of bounds (NOT USED)
inline const int MESH_EOB = 1;

// Flag to indicate that an array element is out of bounds (NOT USED)
inline const int ARRAY_EOB = 1;

// Flag to indicate that a file could not be opened (NOT USED)
inline const int FILE_OPEN_ERROR = 2;

// Flag to indicate unexpected end of file (NOT USED)
inline const int PREMATURE_EOF = 3;

// Flag to indicate datum is bad or of wrong kind
inline const int INVALID_INPUT = 4;

// Special phase ids that are important and must always be the same value
inline const int VOIDID = 0;
inline const int ELECTROLYTEID = 1;
inline const int FIRST_SOLID = ELECTROLYTEID + 1;
inline const int NUMCLINKERPHASES = 4;
// inline const double thrPorosity = 0.0355255;

// The number of face, edge, and corner neighbors to a cubic lattice site
inline const int NUM_NEAREST_NEIGHBORS = 6;
inline const int NUM_SECONDNEAREST_NEIGHBORS = 12;
inline const int NUM_THIRDNEAREST_NEIGHBORS = 8;

inline const int NN_NNN = NUM_NEAREST_NEIGHBORS + NUM_SECONDNEAREST_NEIGHBORS;

// Reference temperature for kinetic calculations [K]
inline const double REFTEMP = 298.15;

// How close the run temperature must be to a GEMS lookup grid point to use
// that point's data directly rather than interpolate [K]. A rounding
// tolerance; see ChemicalSystem's constructor.
inline const double GEMS_GRID_T_TOLERANCE = 0.01;

// Reference lattice resolution [micrometers]
inline const double REFRES = 4.0;

// Universal physical constants (GASCONSTANT, BOLTZMANNCONSTANT,
// AVOGADROCONSTANT, Pi) live in PhysicalConstants.h so that dependency-free
// modules can consume them without pulling in the rest of global.h.
#include "PhysicalConstants.h"

// Flags for different kinds of probability distributions (NOT USED)
inline const int DELTA = +1;
inline const int UNIFORM = +2;
inline const int GAUSSIAN = +3;
inline const int LOGNORMAL = +4;

//
// Next constant specifies boundary condition configuration
// 0 = periodic boundaries everywhere
// 1 = periodic in y and z, greased in x
// 2 = periodic in x and z, greased in y
// 3 = periodic in x and y, greased in z
//

inline const int BC = 0;

// Growth mode constants
inline const unsigned int DLA = 0;
inline const unsigned int WMC = 1;
inline const unsigned int IWMC = 2;

// Saturation value for colors
inline const int COLORSATVAL = 255;

// Flags for data formats (NOT USED)
inline const int GEMSFORMAT = 0;
inline const int EXTERNALFORMAT = 0;

inline const double ICTHRESH = 1.0e-8;
inline const double limitICTHRESH = 1.0e-3;

/**
@brief Proactive IC floor for checkICMoles() depletion recovery.

ICs that drop below this floor are topped up with their neutral oxides. This is
intentionally higher than ICTHRESH to prevent GEMS R-matrix degeneration caused by near-zero IC moles.

WARNING: 1e-5 mol is approaching the range where added species could introduce
noticeable artifacts in simulation results. Do NOT raise this value further.
If GEMS degeneration problems persist at this floor, a fundamentally different
approach will be needed (e.g., reformulating the system to remove trace ICs,
or using GEMS preconditioner adjustments).
*/
inline const double IC_FLOOR = 1.0e-5;

/// Largest fraction of any dissolved element that a kinetic phase may take up
/// in one time step without GEMS checking the amount. The value 0.5 was chosen
/// by judgment. Limestone results do not depend on it (0.25 to 0.9 tested), but
/// JMAK nucleation does, so it is provisional there.
inline const double MAX_KINETIC_UPTAKE = 0.5;

/// A kinetic phase starts a time step at equilibrium if its saturation index is
/// this close to 1
inline const double AT_EQUILIBRIUM = 0.01;

// Pi now lives in PhysicalConstants.h (included above).

inline const double S_PER_MINUTE = 60.0;
inline const double S_PER_H = 3600.0;
inline const double S_PER_DAY = 86400.0;
inline const double S_PER_YEAR = 3.15360000e7;
inline const double H_PER_DAY = 24.0;
inline const double DAY_PER_YEAR = 365.0;

inline int AggregateId;

#endif // SRC_THAMESLIB_GLOBAL_H_
