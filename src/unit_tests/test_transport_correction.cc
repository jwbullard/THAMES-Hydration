// Standalone unit test for TransportCorrection.
// Compile with build_and_run.sh — no THAMES dependencies needed.

#include "TransportCorrection.h"

#include <cmath>
#include <cstdio>
#include <vector>

namespace {

int gFailed = 0;

void expectNear(double actual, double expected, double tol,
                const char *tag) {
  const bool ok = std::fabs(actual - expected) <= tol;
  std::printf("%-55s actual=%.6e expected=%.6e tol=%.2e %s\n",
              tag, actual, expected, tol, ok ? "PASS" : "FAIL");
  if (!ok) ++gFailed;
}

void expect(bool cond, const char *tag) {
  std::printf("%-55s %s\n", tag, cond ? "PASS" : "FAIL");
  if (!cond) ++gFailed;
}

// --- kineticRate: r = k·A·f ---
void testKineticRate() {
  std::printf("\n--- kineticRate ---\n");
  expectNear(transport::kineticRate(1e-6, 1.0, 0.5), 5e-7, 1e-18,
             "1e-6 · 1 · 0.5 = 5e-7");
  expectNear(transport::kineticRate(0.0, 100.0, 0.5), 0.0, 1e-30,
             "k=0 → 0");
  expectNear(transport::kineticRate(1e-6, 0.0, 0.5), 0.0, 1e-30,
             "A=0 → 0");
}

// --- diffusionRate: r = D·A·ΔC/δ ---
void testDiffusionRate() {
  std::printf("\n--- diffusionRate ---\n");
  expectNear(transport::diffusionRate(1e-13, 1.0, 10.0, 1e-6),
             1e-13 * 10.0 / 1e-6, 1e-18,
             "1e-13 · 1 · 10 / 1e-6 = 1e-6");
  expectNear(transport::diffusionRate(1e-13, 1.0, 10.0, 0.0), 0.0, 1e-30,
             "δ=0 guard → 0 (no divide-by-zero)");
  expectNear(transport::diffusionRate(0.0, 1.0, 10.0, 1e-6), 0.0, 1e-30,
             "D=0 → 0");
}

// --- pickDEff (Phase 2 stub: always returns block's global dEff) ---
void testPickDEffStub() {
  std::printf("\n--- pickDEff (Phase 2 stub) ---\n");
  TransportParameters params;
  params.dEff = 3.14e-13;
  expectNear(transport::pickDEff(42, params), 3.14e-13, 1e-30,
             "Phase-2 stub returns block dEff regardless of shell id");
  expectNear(transport::pickDEff(-1, params), 3.14e-13, 1e-30,
             "even for unmapped shell id -1");
}

transport::ShellBin makeBin(double delta, double fraction) {
  transport::ShellBin bin;
  bin.deltaRep = delta;
  bin.siteFraction = fraction;
  bin.dominantShellPhaseId = delta > 0.0 ? 3 : -1;
  return bin;
}

transport::ShellStats makeStats(std::vector<transport::ShellBin> bins) {
  transport::ShellStats s;
  s.numSitesReached = 100;
  s.bins = bins;
  return s;
}

// Simple law r = k (1 - C/C_eq), for which the factor is exactly 1/(1 + Da)
void testSimpleLaw() {
  std::printf("\n--- simple rate law: factor = 1/(1+Da) ---\n");
  TransportParameters params;
  params.dEff = 1.0;
  const double Ceq = 10.0;
  auto law = [](double SI) { return 1.0 - SI; };  // k = 1, stoich = 1
  auto factor = [&](double SI, const transport::ShellStats &s) {
    return transport::shellCorrectionFactor(law, SI, SI * Ceq, s, params);
  };

  expectNear(factor(0.3, makeStats({makeBin(0.0, 1.0)})), 1.0, 1e-12,
             "bare surface");
  expectNear(factor(0.3, makeStats({makeBin(1.0, 1.0)})), 1.0 / 1.1, 1e-9,
             "dissolution, Da = 0.1");
  expectNear(factor(3.0, makeStats({makeBin(1.0, 1.0)})), 1.0 / 1.1, 1e-9,
             "growth, Da = 0.1");
  expectNear(factor(0.3, makeStats({makeBin(1000.0, 1.0)})), 1.0 / 101.0, 1e-9,
             "dissolution, Da = 100");
  expectNear(factor(0.3, makeStats({makeBin(0.1, 0.5), makeBin(10.0, 0.5)})),
             0.5 / 1.01 + 0.5 / 2.0, 1e-9, "two bins, Da = 0.01 and 1");
  expectNear(factor(0.3, makeStats({makeBin(0.0, 0.5), makeBin(10.0, 0.5)})),
             0.75, 1e-9, "half the surface bare");

  transport::ShellStats none = makeStats({makeBin(0.0, 0.0)});
  none.numSitesReached = 0;
  expectNear(factor(0.3, none), 1.0, 1e-12, "no sites reached");
  expectNear(factor(1.0, makeStats({makeBin(1.0, 1.0)})), 1.0, 1e-12,
             "equilibrium");
  expectNear(transport::shellCorrectionFactor(
                 law, 0.3, 0.0, makeStats({makeBin(1.0, 1.0)}), params),
             1.0, 1e-12, "none of the ion in solution");
}

// Alite in a paste, with the Saturating Rate law. Expected values were found
// separately by solving the same balance for the concentration.
void testAlite() {
  std::printf("\n--- alite, Saturating Rate law ---\n");
  auto law = [](double SI) {
    return 1.253e-4 * (1.0 - std::exp(-std::pow(-0.0475 * std::log(SI), 3.73)));
  };
  TransportParameters params;
  params.dEff = 1e-13;
  const double microns[] = {0.5, 1.0, 5.0, 20.0};
  const double three[] = {0.554, 0.419, 0.176, 0.069};
  const double one[] = {0.758, 0.634, 0.327, 0.147};
  for (int i = 0; i < 4; ++i) {
    const auto s = makeStats({makeBin(microns[i] * 1e-6, 1.0)});
    params.stoich = 3.0;
    expectNear(transport::shellCorrectionFactor(law, 0.0043, 22.0, s, params),
               three[i], 1e-3, "3 Ca per alite");
    // Same C_eq (135 mol/m3), one calcium ion per mole of solid released
    const double Ceq = 22.0 / std::pow(0.0043, 1.0 / 3.0);
    auto law1 = [&](double x) { return law(x * x * x); };
    params.stoich = 1.0;
    expectNear(transport::shellCorrectionFactor(law1, 22.0 / Ceq, 22.0, s, params),
               one[i], 1e-3, "1 Ca per alite");
  }
}

// The solution at the surface must satisfy the balance
void testBalance() {
  std::printf("\n--- reaction and diffusion balance at the surface ---\n");
  const double C = 5.0, D = 1e-9, delta = 1e-4, stoich = 2.0;
  auto law = [](double SI) {
    return SI < 1.0 ? 1e-4 * std::pow(1.0 - SI * SI, 3.0)
                    : -1e-4 * std::pow(SI * SI - 1.0, 3.0);
  };
  for (double SI : {1e-12, 0.05, 0.9, 1.1, 5.0}) {
    const double x = transport::solveSurfaceSI(law, SI, C, D, delta, stoich);
    const double Csurf = C * std::pow(x / SI, 1.0 / stoich);
    const double release = stoich * law(x);
    const double carried = D * (Csurf - C) / delta;
    std::printf("SI = %g, at the surface %g\n", SI, x);
    expect(SI < 1.0 ? (x > SI && x < 1.0) : (x < SI && x > 1.0),
           "between the pore solution and equilibrium");
    expectNear(release / carried, 1.0, 1e-6, "release = transport");
  }
}

}  // namespace

int main() {
  std::printf("=== test_transport_correction ===\n");

  testKineticRate();
  testDiffusionRate();
  testPickDEffStub();
  testSimpleLaw();
  testAlite();
  testBalance();

  std::printf("\n%d probe(s) failed\n", gFailed);
  return gFailed == 0 ? 0 : 1;
}
