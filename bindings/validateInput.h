#pragma once

#include "lowmc/ChargedParticle.h"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace lowmc::bindings {

inline void validateInput(
    const std::vector<ChargedParticle>& particles,
    int samples,
    bool requireBalancedCharge = true) {
    if (samples <= 0) {
        throw std::invalid_argument("samples must be positive");
    }
    double signedCharge = 0.0;
    for (const auto& particle : particles) {
        const auto& p = particle.momentum;
        const double spatialMomentum = std::hypot(p.px, p.py, p.pz);
        if (!std::isfinite(particle.charge) || !std::isfinite(p.E) ||
            !std::isfinite(spatialMomentum) || p.E <= 0.0 ||
            spatialMomentum > p.E * (1.0 + 1.0e-12)) {
            throw std::invalid_argument("invalid charged particle energy, momentum, or charge");
        }
        signedCharge += particle.charge * signValue(particle.inOutSign);
    }
    if (!std::isfinite(signedCharge) ||
        (requireBalancedCharge && std::abs(signedCharge) > 1.0e-12)) {
        throw std::invalid_argument("incoming and outgoing charges must balance");
    }
}

}  // namespace lowmc::bindings
