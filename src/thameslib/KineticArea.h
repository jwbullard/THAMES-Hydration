/**
@file KineticArea.h
@brief Surface area to use in area-based kinetic rate laws.

Lattice::getSurfaceArea returns zero in two different situations, and the
rate laws must treat them differently:

  - The phase has no voxels yet. It has no surface to grow on, so a nominal
    area lets a supersaturated kinetic phase start to precipitate. Phases
    with a nucleation block do not need this; they enter by nucleation.
  - The phase has voxels, but none of them touches water. Its rate is zero
    until something exposes it again. Giving it the nominal area requests
    dissolution that cannot happen, usually at a rate far above that of the
    last exposed surface.

Header only, with no THAMES dependencies, so it can be unit tested on its
own (unit_tests/test_kinetic_area.cc).
*/

#ifndef SRC_THAMESLIB_KINETICAREA_H_
#define SRC_THAMESLIB_KINETICAREA_H_

namespace kinetic_area {

/// Areas at or below this are treated as zero [m2 per 100 g of total solid]
constexpr double ZERO_AREA = 1.0e-9;

/// Area given to a phase that has no voxels [m2 per 100 g of total solid].
/// A placeholder until classical nucleation replaces it. The value has no
/// physical basis, but unlike one voxel's area it does not depend on the
/// system size.
constexpr double NOMINAL_AREA = 1.0;

/**
@brief Area for the rate law of a phase.

@param area exposed area from the lattice [m2 per 100 g of total solid]
@param numVoxels number of voxels the phase occupies
@return area, 0 if the phase is fully buried, or NOMINAL_AREA if it has no
voxels [m2 per 100 g of total solid]
*/
inline double effectiveArea(double area, int numVoxels) {
  if (area > ZERO_AREA) {
    return area;
  }
  return (numVoxels > 0) ? 0.0 : NOMINAL_AREA;
}

} // namespace kinetic_area

#endif // SRC_THAMESLIB_KINETICAREA_H_
