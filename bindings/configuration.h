#pragma once

#include "lowmc/Dielectron.h"
#include "lowmc/EventYield.h"

#include <stdexcept>
#include <string>

namespace lowmc::bindings {

inline RealPhotonIntensityModel photonModel(const std::string& model) {
    if (model == "haissinski") {
        return RealPhotonIntensityModel::HaissinskiTransverse;
    }
    if (model != "covariant-low") {
        throw std::invalid_argument("model must be 'covariant-low' or 'haissinski'");
    }
    return RealPhotonIntensityModel::CovariantLow;
}

inline VirtualCurrentModel virtualModel(const std::string& current) {
    if (current == "lichard") {
        return VirtualCurrentModel::LichardEq2_8;
    }
    if (current != "leading-low") {
        throw std::invalid_argument("current must be 'leading-low' or 'lichard'");
    }
    return VirtualCurrentModel::LeadingLow;
}

inline DielectronKinematicProposal dielectronProposal(const std::string& proposal, double qtMin) {
    if (proposal == "uniform-squared" || (proposal == "auto" && qtMin == 0.0)) {
        return DielectronKinematicProposal::UniformMassSquaredQT2;
    }
    if (proposal == "logarithmic" || proposal == "auto") {
        return DielectronKinematicProposal::LogMassLogQT;
    }
    throw std::invalid_argument("proposal must be 'auto', 'logarithmic', or 'uniform-squared'");
}

inline GridAdaptiveRefinementScore refinementScore(const std::string& score) {
    if (score == "variance") {
        return GridAdaptiveRefinementScore::Variance;
    }
    if (score != "target-mass") {
        throw std::invalid_argument("refinement_score must be 'target-mass' or 'variance'");
    }
    return GridAdaptiveRefinementScore::TargetMass;
}

inline EventYieldEstimate integratePhotonYield(
    const LowCurrent& current, const PhotonPhaseSpace& phaseSpace,
    const AdaptiveEventYieldIntegrationConfig& config, const std::string& method) {
    if (method == "factorized") {
        return estimateFactorizedAdaptiveEventYield(current, phaseSpace, config);
    }
    if (method == "adaptive") {
        return estimateAdaptiveEventYield(current, phaseSpace, config);
    }
    throw std::invalid_argument("method must be 'factorized' or 'adaptive'");
}

}  // namespace lowmc::bindings
