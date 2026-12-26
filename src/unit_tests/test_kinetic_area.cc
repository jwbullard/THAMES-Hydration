// Standalone unit test for KineticArea.h: the area used in the rate laws for
// exposed, fully buried, and absent phases. Header only; no THAMES
// dependencies. Compile with build_and_run.sh.

#include "KineticArea.h"

#include <cstdio>

namespace {

int gFailed = 0;

void expectEqual(double actual, double expected, const char *tag) {
  const bool ok = actual == expected;
  std::printf("%-62s actual=%.9g expected=%.9g %s\n", tag, actual, expected,
              ok ? "PASS" : "FAIL");
  if (!ok)
    ++gFailed;
}

} // namespace

int main() {
  using kinetic_area::effectiveArea;

  expectEqual(effectiveArea(0.22, 500), 0.22, "exposed phase keeps its area");
  expectEqual(effectiveArea(6.0e-5, 1), 6.0e-5,
              "a single exposed voxel face keeps its area");
  expectEqual(effectiveArea(0.0, 500), 0.0, "fully buried phase has no area");
  expectEqual(effectiveArea(1.0e-12, 1), 0.0,
              "round-off area on a buried phase counts as zero");
  expectEqual(effectiveArea(0.0, 0), 1.0,
              "phase with no voxels gets the nominal area");

  std::printf("\n%s\n", gFailed == 0 ? "ALL PASS" : "FAILURES");
  return gFailed == 0 ? 0 : 1;
}
