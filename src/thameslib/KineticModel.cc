/**
@file  KineticModel.cc
@brief Method definitions for the KineticModel class.

*/
#include "KineticModel.h"

#include <cmath>

#include "TransportCorrection.h"

using std::cout;
using std::endl;

KineticModel::KineticModel() {
  ///
  /// Clear out the vectors so they can be populated with values from the
  /// JSON input file
  ///

  numPhases_ = 0;
  name_ = "";
  microPhaseId_ = 0;
  DCId_ = 0;
  GEMPhaseId_ = 0;
  activationEnergy_ = 0.0;
  scaledMass_ = 0.0;
  initScaledMass_ = 0.0;
  ICName_.clear();
  DCName_.clear();
  specificSurfaceArea_ = refSpecificSurfaceArea_ = 0.0;
  degreeOfReaction_ = lossOnIgnition_ = 0.0;
  rh_ = rhFactor_ = 1.0;

  ///
  /// The default is to not have sulfate attack or leaching, so we set the
  /// default time for initiating these simulations to an absurdly large value:
  /// 10 billion hours or 114K years
  ///

  sulfateAttackTime_ = 1.0e10;
  leachTime_ = 1.0e10;

  return;
}

void KineticModel::setKineticDCMoles() {

#ifdef DEBUG
  std::clog << "KineticModel::setKineMicDCmoles" << endl;
  std::clog.flush();
#endif

  try {
    if (chemSys_->getDCMolarMass(DCId_) <= 0.0) {
      throw FloatException("KineticModel", "setKineticDCmoles",
                           "Divide by zero error");
    }
    chemSys_->setDCMoles(DCId_,
                         (scaledMass_ / chemSys_->getDCMolarMass(DCId_)));
  } catch (EOBException eex) {
    eex.printException();
    exit(1);
  } catch (FloatException fex) {
    fex.printException();
    exit(1);
  } catch (out_of_range &oor) {
    EOBException ex("KineticModel", "setKineticDCMoles", oor.what(), 0, 0);
    ex.printException();
    exit(1);
  }
  return;
}

void KineticModel::zeroKineticDCMoles() {
  try {
    chemSys_->setDCMoles(DCId_, 0.0);
  } catch (EOBException eex) {
    eex.printException();
    exit(1);
  }
  return;
}

void KineticModel::setTransport(const KineticData &kineticData) {
  transport_ = kineticData.transport;
  limitingDCId_ = -1;
  if (!transport_.has_value() || transport_->limitingDCName.empty()) return;
  limitingDCId_ = chemSys_->getDCIdOrMinusOne(transport_->limitingDCName);
  if (limitingDCId_ < 0) {
    std::clog << "  WARNING: " << modelName_ << "[" << name_
              << "] transport block names limitingDC='"
              << transport_->limitingDCName
              << "' which is not in the current DC database. "
                 "Shell correction disabled for this phase."
              << std::endl;
  }
}

void KineticModel::measureShell() {
  if (!transport_.has_value() || limitingDCId_ < 0) return;
  shell_ = lattice_->computeShellStats(
      microPhaseId_, transport_->normalRadiusVoxels, transport_->maxWalkSteps,
      transport_->numShellBins);
}

void KineticModel::calcEquilibriumConcentration(double SI) {
  shellCeq_ = 0.0;
  if (!transport_.has_value() || limitingDCId_ < 0 || SI <= 0.0) return;

  // Volume of water [m3], so that concentrations are in mol/m3
  const double waterVolume =
      chemSys_->getDCMoles("H2O@") * chemSys_->getDCMolarVolume("H2O@");
  if (waterVolume <= 0.0) return;

  const double stoich = (transport_->stoich > 0.0) ? transport_->stoich : 1.0;
  const double bulk = chemSys_->getDCMoles(limitingDCId_) / waterVolume;
  shellCeq_ = bulk / std::pow(SI, 1.0 / stoich);
}

double KineticModel::shellFactor(double SI) const {
  if (shellCeq_ <= 0.0 || SI <= 0.0) return 1.0;
  const double stoich = (transport_->stoich > 0.0) ? transport_->stoich : 1.0;
  const double bulk = shellCeq_ * std::pow(SI, 1.0 / stoich);
  return transport::shellCorrectionFactor(
      [this](double x) { return surfaceRate(x); }, SI, bulk, shell_,
      *transport_);
}
