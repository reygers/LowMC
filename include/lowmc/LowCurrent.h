#pragma once

#include <vector>

#include "lowmc/ChargedParticle.h"
#include "lowmc/FourVector.h"

namespace lowmc {

inline constexpr double FineStructureConstant = 1.0 / 137.035999084;

struct ChargeConservationDiagnostic {
    double netCharge = 0.0;
    bool conserved = true;
};

// The real-photon path and the default dielectron path use the strict
// leading-power Low current.  LichardEq2_8 is an opt-in finite-M external-leg
// current for timelike virtual photons.
enum class VirtualCurrentModel {
    LeadingLow,
    LichardEq2_8,
};

enum class RealPhotonIntensityModel {
    CovariantLow,
    HaissinskiTransverse,
};

class LowCurrent {
public:
    explicit LowCurrent(std::vector<ChargedParticle> particles);
    LowCurrent(
        std::vector<ChargedParticle> particles,
        RealPhotonIntensityModel realPhotonModel);

    [[nodiscard]] const std::vector<ChargedParticle>& particles() const;

    [[nodiscard]] FourVector current(const FourVector& photonMomentum) const;
    [[nodiscard]] FourVector current(
        const FourVector& photonMomentum,
        VirtualCurrentModel model) const;
    [[nodiscard]] double intensity(const FourVector& photonMomentum) const;
    [[nodiscard]] double intensity(
        const FourVector& photonMomentum,
        VirtualCurrentModel model) const;
    [[nodiscard]] double intensityPairSum(const FourVector& photonMomentum) const;
    // Real-photon intensity in the input frame, using the configured model.
    [[nodiscard]] double realPhotonIntensity(const FourVector& photonMomentum) const;

    [[nodiscard]] ChargeConservationDiagnostic chargeConservation(
        double tolerance = 1.0e-12) const;

private:
    std::vector<ChargedParticle> particles_;
    RealPhotonIntensityModel realPhotonModel_;
};

[[nodiscard]] double lowPhotonDensity(
    const LowCurrent& current,
    const FourVector& photonMomentum,
    double alpha = FineStructureConstant);

}  // namespace lowmc
