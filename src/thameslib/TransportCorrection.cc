/**
@file TransportCorrection.cc
@brief Series-resistance rate math implementations.

`shellCorrectionFactor` balances the surface reaction against diffusion
through the shell, using each model's full rate law. See the header.
*/

#include "TransportCorrection.h"

#include <algorithm>
#include <cmath>

#include "TransportParameters.h"

namespace transport {

double kineticRate(double k, double area, double driving_force) {
  return k * area * driving_force;
}

double diffusionRate(double dEff, double area, double deltaC,
                     double delta) {
  if (delta <= 0.0) return 0.0;
  return dEff * area * deltaC / delta;
}

double pickDEff(int /*shellPhaseId*/, const TransportParameters &params) {
  // Global-dEff fallback. A per-shell-phase D_eff map (e.g.
  // Ca+2 through C-S-H vs Ca+2 through AFm) is a deferred
  // refinement — the caller in shellCorrectionFactor already
  // passes bin.dominantShellPhaseId through, so wiring a real
  // map here is the only remaining step. See the header for the
  // API contract that will not need to change.
  return params.dEff;
}

double solveSurfaceSI(const std::function<double(double)> &rateAt, double SI,
                      double C_bulk, double dEff, double delta,
                      double stoich) {
  if (delta <= 0.0) return SI;  // no shell: surface and pore solution agree

  // The unknown is x = ln(C_surf / C_bulk). It is 0 if the shell has no effect
  // and xEq if the solution at the surface is at equilibrium. The answer is
  // between them, because moving toward equilibrium slows the reaction and
  // speeds up diffusion.
  const double xEq = -std::log(SI) / stoich;
  auto siAt = [&](double x) { return SI * std::exp(stoich * x); };

  // Ions released by the surface minus ions carried away [mol/m2/s]
  auto excess = [&](double x) {
    return stoich * rateAt(siAt(x)) - dEff * C_bulk * std::expm1(x) / delta;
  };

  // Halve the interval until it is negligible. bulkEnd is the end toward the
  // pore solution, where the surface still releases (or takes up) too much.
  double bulkEnd = 0.0, eqEnd = xEq;
  const double sign = (SI < 1.0) ? 1.0 : -1.0;
  for (int i = 0; i < 50; ++i) {
    const double mid = 0.5 * (bulkEnd + eqEnd);
    if (sign * excess(mid) > 0.0)
      bulkEnd = mid;
    else
      eqEnd = mid;
  }
  return siAt(0.5 * (bulkEnd + eqEnd));
}

double shellCorrectionFactor(const std::function<double(double)> &rateAt,
                             double SI, double C_bulk, const ShellStats &stats,
                             const TransportParameters &params) {
  // No correction without a shell, a driving force, or a concentration.
  if (stats.numSitesReached <= 0 || SI <= 0.0 || C_bulk <= 0.0) return 1.0;
  const double stoich = (params.stoich > 0.0) ? params.stoich : 1.0;
  const double rateNoShell = rateAt(SI);
  if (rateNoShell == 0.0) return 1.0;

  double factor = 0.0;
  double weightSum = 0.0;
  for (const ShellBin &bin : stats.bins) {
    if (bin.siteFraction <= 0.0) continue;  // empty bin
    const double dEff = pickDEff(bin.dominantShellPhaseId, params);
    // A shell with no diffusivity given cannot be evaluated
    if (bin.deltaRep > 0.0 && dEff <= 0.0) continue;

    // At steady state, the surface releases ions as fast as the shell carries
    // them away:
    //
    //   stoich * r(SI_surf) = D_eff * (C_surf - C_bulk) / δ
    //
    //   r       reaction rate of the surface   [mol of solid/m2/s]
    //   stoich  ions released per mole of solid
    //   D_eff   diffusivity through the shell  [m2/s]
    //   δ       shell thickness                [m]
    //   C       concentration of the ion       [mol/m3]
    //
    // The Damkohler number Da compares the two sides: how fast the surface can
    // react, compared with how fast ions can diffuse through the shell.
    //
    //   Da = (surface reaction rate) / (diffusion rate)
    //      = stoich * k * δ / (D_eff * C_eq)
    //
    // where k is the rate constant [mol/m2/s] and C_eq is the equilibrium
    // concentration. Da has no units. Small Da: diffusion keeps up and the
    // shell hardly matters. Large Da: diffusion limits the rate. If the rate
    // were simply r = k * (1 - C/C_eq), the factor would be 1 / (1 + Da). The
    // rate laws in THAMES are not that simple, so the balance is solved here
    // with the full rate law and Da is not calculated.
    const double surfaceSI =
        solveSurfaceSI(rateAt, SI, C_bulk, dEff, bin.deltaRep, stoich);
    factor += bin.siteFraction * rateAt(surfaceSI) / rateNoShell;
    weightSum += bin.siteFraction;
  }
  return (weightSum > 0.0) ? factor / weightSum : 1.0;
}

}  // namespace transport
