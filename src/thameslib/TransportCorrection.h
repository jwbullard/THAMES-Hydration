/**
@file TransportCorrection.h
@brief Series-resistance rate math for shell-diffusion-limited kinetics.

Free functions in namespace `transport`. Consumed by the concrete kinetic
models (Standard / SaturatingRate / Pozzolanic) to compute an effective
rate that combines the surface-reaction kinetic law with a Fickian
diffusion resistance through the product shell.

Framework landed 2026-07-30 (Session 55). Design conversation preserved
verbatim at `docs/transport_kinetics_brainstorm.md`. Opt-in per phase
via a `transport` sub-block under `kinetic_data`; absent that block,
kinetic models fall back to their prior no-shell rate calculation.

Pieces exposed by this header:
  - `shellCorrectionFactor`: called by the kinetic models through
    `KineticModel::shellFactor`. Averages over the shell-thickness bins.
  - `solveSurfaceSI`: saturation index at the surface under one shell
    thickness, from the balance between reaction and diffusion.
  - `pickDEff`: returns the block's `dEff` whatever the shell is made of.
    Different diffusivities for different products are not implemented.

C_eq caveat for readers coming in cold.
`KineticModel::calcEquilibriumConcentration` computes C_eq
from the reactant's own saturation index via C_eq = C_bulk / SI^(1/stoich). Numerically physical values (mM to
hundreds of mM for typical species) depend on the equilibrium
constant being physically correct. Pre-Session-56, ln K(C3S) was
off by ~26 units, S(Alite) was ~1e-14 in a real paste, and C_eq
came out ~1e14 mol/m³ — an artifact, not a formulation error.
The S56 / S57 ln K corrections restored physical C_eq values;
future clinker phases migrating from PK to SR/Standard need the
same K audit before their transport blocks will behave sensibly.

No THAMES dependencies. Header-only from the model perspective; only
this file's translation unit pulls in <cmath>.
*/

#ifndef SRC_THAMESLIB_TRANSPORTCORRECTION_H_
#define SRC_THAMESLIB_TRANSPORTCORRECTION_H_

#include <functional>

#include "TransportParameters.h"
#include "TransportStats.h"

namespace transport {

/**
@brief Kinetic-only surface reaction rate for logging / calibration.

Returns k · area · driving_force. Trivial wrapper — its purpose is
to make the "r_kinetic" contribution to the series resistance visible
in verbose logs, so calibration can distinguish "wrong k" from
"wrong D_eff" when the effective rate deviates from measurement.

Units are the caller's responsibility (typically mol / s in SI).
*/
double kineticRate(double k, double area, double driving_force);

/**
@brief Fickian diffusion rate through a shell of thickness delta.

Returns dEff · area · deltaC / delta. Complementary to kineticRate;
exposed for the same calibration-transparency reason.

Units are the caller's responsibility (mol / s if deltaC is in
mol/m^3, area is m^2, delta is m, dEff is m^2/s).
*/
double diffusionRate(double dEff, double area, double deltaC, double delta);

/**
@brief Saturation index of the solution at the surface, under a shell.

Solves  stoich * r(SI_surf) = dEff * (C_surf - C_bulk) / delta,  where
SI_surf = SI * (C_surf / C_bulk)^stoich. The result lies between SI and 1.

@param rateAt  rate law: saturation index -> rate [mol/m2/s], positive for
               dissolution and negative for growth
@param SI      saturation index in the pore solution
@param C_bulk  concentration of the limiting ion in the pore solution [mol/m3]
@param dEff    diffusivity through the shell [m2/s]
@param delta   shell thickness [m]
@param stoich  moles of the limiting ion per mole of solid
*/
double solveSurfaceSI(const std::function<double(double)> &rateAt, double SI,
                      double C_bulk, double dEff, double delta, double stoich);

/**
@brief Pick D_eff for a specific shell composition.

Looks up the phase pair (reactant, shell) in the transport
parameters and returns the corresponding effective diffusivity.

CURRENT IMPLEMENTATION: returns the block's global `dEff`
regardless of shell composition (shellPhaseId argument unused).
The per-shell-phase D_eff map that would let e.g. Ca+2 through
C-S-H and Ca+2 through AFm get different values is a deferred
refinement — the calling loop in `shellCorrectionFactor` already
passes `bin.dominantShellPhaseId` through, so wiring a real map
here is the only remaining step.

@param shellPhaseId  microstructure phase id of the dominant shell
                     traversed in the walk (from ShellBin); currently
                     ignored, but preserved in the API so the future
                     per-shell-phase lookup does not need a call-site
                     change.
@param params        the phase's transport parameters
@return effective diffusivity for that (reactant, shell) pair
*/
double pickDEff(int shellPhaseId, const TransportParameters &params);

/**
@brief Factor between 0 and 1 by which the shell slows the reaction.

For each bin of shell thickness, finds the saturation index at the surface and
takes the rate there divided by the rate without a shell. The factor is the
average over the bins, weighted by their share of the surface sites. Bare
sites (thickness 0) count as 1.

@param rateAt  rate law, as in solveSurfaceSI
@param SI      saturation index in the pore solution
@param C_bulk  concentration of the limiting ion in the pore solution [mol/m3]
@param stats   shell thicknesses over the surface of the phase
@param params  transport parameters of the phase
@return the factor; 1 if there is no shell or no driving force
*/
double shellCorrectionFactor(const std::function<double(double)> &rateAt,
                             double SI, double C_bulk, const ShellStats &stats,
                             const TransportParameters &params);

}  // namespace transport

#endif  // SRC_THAMESLIB_TRANSPORTCORRECTION_H_
