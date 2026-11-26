#include "lowmc/Dielectron.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>

namespace lowmc {
namespace {

double pi() {
    return std::acos(-1.0);
}

void validateUnit(double value, const char* name) {
    if (!std::isfinite(value) || value < 0.0 || value >= 1.0) {
        throw std::invalid_argument(std::string(name) + " must be in [0, 1)");
    }
}

void validateConstants(double electronMass, double alpha) {
    if (!std::isfinite(electronMass) || electronMass <= 0.0) {
        throw std::invalid_argument("electron mass must be positive and finite");
    }
    if (!std::isfinite(alpha) || alpha <= 0.0) {
        throw std::invalid_argument("fine-structure constant must be positive and finite");
    }
}

FourVector boostFromRestFrame(const FourVector& rest, const FourVector& parent) {
    const double inverseEnergy = 1.0 / parent.E;
    const double bx = parent.px * inverseEnergy;
    const double by = parent.py * inverseEnergy;
    const double bz = parent.pz * inverseEnergy;
    const double beta2 = bx * bx + by * by + bz * bz;
    if (!(beta2 > 0.0)) {
        return rest;
    }

    const double gamma = parent.E / std::sqrt(parent.mass2());
    const double betaDotP = bx * rest.px + by * rest.py + bz * rest.pz;
    const double spatialScale =
        ((gamma - 1.0) * betaDotP / beta2) + gamma * rest.E;
    return FourVector{
        gamma * (rest.E + betaDotP),
        rest.px + spatialScale * bx,
        rest.py + spatialScale * by,
        rest.pz + spatialScale * bz,
    };
}

FourVector boostToRestFrame(const FourVector& vector, const FourVector& parent) {
    const double inverseEnergy = 1.0 / parent.E;
    const double bx = parent.px * inverseEnergy;
    const double by = parent.py * inverseEnergy;
    const double bz = parent.pz * inverseEnergy;
    const double beta2 = bx * bx + by * by + bz * bz;
    if (!(beta2 > 0.0)) {
        return vector;
    }

    const double gamma = parent.E / std::sqrt(parent.mass2());
    const double betaDotP = bx * vector.px + by * vector.py + bz * vector.pz;
    const double spatialScale =
        ((gamma - 1.0) * betaDotP / beta2) - gamma * vector.E;
    return FourVector{
        gamma * (vector.E - betaDotP),
        vector.px + spatialScale * bx,
        vector.py + spatialScale * by,
        vector.pz + spatialScale * bz,
    };
}

WeightedDielectronSample makeWeightedDielectronAtKinematics(
    const LowCurrent& current,
    double mass,
    double qT,
    double rapidity,
    double phi,
    double proposalDensity,
    double unitDecayCosTheta,
    double unitDecayPhi,
    double electronMass,
    double alpha,
    VirtualCurrentModel virtualCurrentModel) {
    const FourVector virtualPhoton =
        virtualPhotonMomentumFromMassQTRapidityPhi(mass, qT, rapidity, phi);

    const double leptonEnergy = 0.5 * mass;
    const double leptonMomentum =
        0.5 * std::sqrt(std::max(0.0, mass * mass - 4.0 * electronMass * electronMass));
    const double cosTheta = 2.0 * unitDecayCosTheta - 1.0;
    const double sinTheta = std::sqrt(std::max(0.0, 1.0 - cosTheta * cosTheta));
    const double decayPhi = 2.0 * pi() * unitDecayPhi;
    const double nx = sinTheta * std::cos(decayPhi);
    const double ny = sinTheta * std::sin(decayPhi);
    const double nz = cosTheta;
    const FourVector electronRest{
        leptonEnergy,
        leptonMomentum * nx,
        leptonMomentum * ny,
        leptonMomentum * nz,
    };
    const FourVector positronRest{
        leptonEnergy,
        -leptonMomentum * nx,
        -leptonMomentum * ny,
        -leptonMomentum * nz,
    };

    const FourVector currentRest = boostToRestFrame(
        current.current(virtualPhoton, virtualCurrentModel), virtualPhoton);
    const double currentSpatial2 = currentRest.px * currentRest.px +
        currentRest.py * currentRest.py + currentRest.pz * currentRest.pz;
    const double beta2 = std::max(0.0, 1.0 -
        4.0 * electronMass * electronMass / (mass * mass));
    double decayAngularWeight = 1.0;
    if (currentSpatial2 > 0.0) {
        const double projection =
            (currentRest.px * nx + currentRest.py * ny + currentRest.pz * nz);
        const double cos2ToCurrent = projection * projection / currentSpatial2;
        decayAngularWeight =
            (1.0 - beta2 * cos2ToCurrent) / (1.0 - beta2 / 3.0);
    }

    const double productionDensity =
        lowVirtualPhotonDensity(current, virtualPhoton, virtualCurrentModel, alpha);
    const double conversionDensity =
        krollWadaConversionDensityDMass2(mass, electronMass, alpha);
    const double weight =
        productionDensity * conversionDensity * decayAngularWeight / proposalDensity;

    return WeightedDielectronSample{
        Dielectron{
            boostFromRestFrame(electronRest, virtualPhoton),
            boostFromRestFrame(positronRest, virtualPhoton),
            weight,
        },
        virtualPhoton,
        mass,
        qT,
        rapidity,
        phi,
        proposalDensity,
        productionDensity,
        conversionDensity,
        decayAngularWeight,
    };
}

}  // namespace

DielectronPhaseSpaceValidation validateDielectronPhaseSpace(
    const DielectronPhaseSpace& phaseSpace,
    double electronMass) {
    if (!std::isfinite(electronMass) || electronMass <= 0.0 ||
        !std::isfinite(phaseSpace.massMin) ||
        !std::isfinite(phaseSpace.massMax) ||
        !std::isfinite(phaseSpace.qTMin) ||
        !std::isfinite(phaseSpace.qTMax) ||
        !std::isfinite(phaseSpace.rapidityMin) ||
        !std::isfinite(phaseSpace.rapidityMax) ||
        !std::isfinite(phaseSpace.phiMin) ||
        !std::isfinite(phaseSpace.phiMax)) {
        return {DielectronPhaseSpaceValidationError::NonFiniteBound};
    }
    if (phaseSpace.massMin < 2.0 * electronMass) {
        return {DielectronPhaseSpaceValidationError::BelowPairThreshold};
    }
    if (phaseSpace.massMax <= phaseSpace.massMin) {
        return {DielectronPhaseSpaceValidationError::EmptyMassRange};
    }
    if (phaseSpace.qTMin < 0.0) {
        return {DielectronPhaseSpaceValidationError::NegativeQTMin};
    }
    if (phaseSpace.qTMax <= phaseSpace.qTMin) {
        return {DielectronPhaseSpaceValidationError::EmptyQTRange};
    }
    if (phaseSpace.rapidityMax <= phaseSpace.rapidityMin) {
        return {DielectronPhaseSpaceValidationError::EmptyRapidityRange};
    }
    if (phaseSpace.phiMax <= phaseSpace.phiMin) {
        return {DielectronPhaseSpaceValidationError::EmptyPhiRange};
    }
    return {};
}

FourVector virtualPhotonMomentumFromMassQTRapidityPhi(
    double mass,
    double qT,
    double rapidity,
    double phi) {
    if (!std::isfinite(mass) || mass <= 0.0 || !std::isfinite(qT) || qT < 0.0 ||
        !std::isfinite(rapidity) || !std::isfinite(phi)) {
        throw std::invalid_argument("invalid virtual-photon kinematics");
    }
    const double transverseMass = std::hypot(mass, qT);
    const FourVector momentum{
        transverseMass * std::cosh(rapidity),
        qT * std::cos(phi),
        qT * std::sin(phi),
        transverseMass * std::sinh(rapidity),
    };
    if (!std::isfinite(momentum.E) || !std::isfinite(momentum.px) ||
        !std::isfinite(momentum.py) || !std::isfinite(momentum.pz) ||
        !std::isfinite(momentum.mass2()) || momentum.mass2() <= 0.0) {
        throw std::invalid_argument("virtual-photon kinematics overflowed");
    }
    return momentum;
}

double krollWadaConversionDensityDMass2(
    double mass,
    double electronMass,
    double alpha) {
    validateConstants(electronMass, alpha);
    if (!std::isfinite(mass) || mass < 2.0 * electronMass) {
        throw std::invalid_argument("pair mass must be finite and at or above threshold");
    }
    const double mass2 = mass * mass;
    const double massRatio = electronMass * electronMass / mass2;
    const double beta = std::sqrt(std::max(0.0, 1.0 - 4.0 * massRatio));
    return alpha / (3.0 * pi() * mass2) * beta * (1.0 + 2.0 * massRatio);
}

double lowVirtualPhotonDensity(
    const LowCurrent& current,
    const FourVector& virtualPhotonMomentum,
    double alpha) {
    return lowVirtualPhotonDensity(
        current,
        virtualPhotonMomentum,
        VirtualCurrentModel::LeadingLow,
        alpha);
}

double lowVirtualPhotonDensity(
    const LowCurrent& current,
    const FourVector& virtualPhotonMomentum,
    VirtualCurrentModel model,
    double alpha) {
    if (!std::isfinite(virtualPhotonMomentum.mass2()) ||
        virtualPhotonMomentum.mass2() <= 0.0) {
        throw std::invalid_argument("virtual-photon momentum must be timelike");
    }
    if (!std::isfinite(alpha) || alpha <= 0.0) {
        throw std::invalid_argument("fine-structure constant must be positive and finite");
    }
    const double twoPi = 2.0 * pi();
    return alpha / (twoPi * twoPi) *
        current.intensity(virtualPhotonMomentum, model);
}

WeightedDielectronSample makeWeightedDielectronSample(
    const LowCurrent& current,
    const DielectronPhaseSpace& phaseSpace,
    double unitMass,
    double unitQT,
    double unitRapidity,
    double unitPhi,
    double unitDecayCosTheta,
    double unitDecayPhi,
    double electronMass,
    double alpha,
    VirtualCurrentModel virtualCurrentModel) {
    validateConstants(electronMass, alpha);
    if (!validateDielectronPhaseSpace(phaseSpace, electronMass).valid()) {
        throw std::invalid_argument("invalid dielectron phase space");
    }
    validateUnit(unitMass, "mass unit value");
    validateUnit(unitQT, "qT unit value");
    validateUnit(unitRapidity, "rapidity unit value");
    validateUnit(unitPhi, "phi unit value");
    validateUnit(unitDecayCosTheta, "decay cos(theta) unit value");
    validateUnit(unitDecayPhi, "decay phi unit value");
    if (phaseSpace.qTMin <= 0.0) {
        throw std::invalid_argument(
            "logarithmic dielectron qT sampling requires qTMin > 0");
    }

    const double logMassRange = std::log(phaseSpace.massMax / phaseSpace.massMin);
    const double mass = phaseSpace.massMin * std::exp(unitMass * logMassRange);
    const double logQTRange = std::log(phaseSpace.qTMax / phaseSpace.qTMin);
    const double qT = phaseSpace.qTMin * std::exp(unitQT * logQTRange);
    const double rapidity = phaseSpace.rapidityMin +
        unitRapidity * (phaseSpace.rapidityMax - phaseSpace.rapidityMin);
    const double phi = phaseSpace.phiMin +
        unitPhi * (phaseSpace.phiMax - phaseSpace.phiMin);
    const double massProposalDensity = 1.0 / (2.0 * mass * mass * logMassRange);
    const double qTProposalDensity = 1.0 / (qT * qT * logQTRange);
    const double rapidityPhiProposalDensity =
        1.0 / ((phaseSpace.rapidityMax - phaseSpace.rapidityMin) *
               (phaseSpace.phiMax - phaseSpace.phiMin));
    const double proposalDensity =
        massProposalDensity * qTProposalDensity * rapidityPhiProposalDensity;
    return makeWeightedDielectronAtKinematics(
        current,
        mass,
        qT,
        rapidity,
        phi,
        proposalDensity,
        unitDecayCosTheta,
        unitDecayPhi,
        electronMass,
        alpha,
        virtualCurrentModel);
}

WeightedDielectronSample makeUniformMassSquaredQT2DielectronSample(
    const LowCurrent& current,
    const DielectronPhaseSpace& phaseSpace,
    double unitMassSquared,
    double unitQT2,
    double unitRapidity,
    double unitPhi,
    double unitDecayCosTheta,
    double unitDecayPhi,
    double electronMass,
    double alpha,
    VirtualCurrentModel virtualCurrentModel) {
    validateConstants(electronMass, alpha);
    if (!validateDielectronPhaseSpace(phaseSpace, electronMass).valid()) {
        throw std::invalid_argument("invalid dielectron phase space");
    }
    validateUnit(unitMassSquared, "mass-squared unit value");
    validateUnit(unitQT2, "qT-squared unit value");
    validateUnit(unitRapidity, "rapidity unit value");
    validateUnit(unitPhi, "phi unit value");
    validateUnit(unitDecayCosTheta, "decay cos(theta) unit value");
    validateUnit(unitDecayPhi, "decay phi unit value");

    const double massMin2 = phaseSpace.massMin * phaseSpace.massMin;
    const double massMax2 = phaseSpace.massMax * phaseSpace.massMax;
    const double mass2 = massMin2 + unitMassSquared * (massMax2 - massMin2);
    const double mass = std::sqrt(mass2);
    const double qTMin2 = phaseSpace.qTMin * phaseSpace.qTMin;
    const double qTMax2 = phaseSpace.qTMax * phaseSpace.qTMax;
    const double qT2 = qTMin2 + unitQT2 * (qTMax2 - qTMin2);
    const double qT = std::sqrt(qT2);
    const double rapidity = phaseSpace.rapidityMin +
        unitRapidity * (phaseSpace.rapidityMax - phaseSpace.rapidityMin);
    const double phi = phaseSpace.phiMin +
        unitPhi * (phaseSpace.phiMax - phaseSpace.phiMin);

    const double massProposalDensity = 1.0 / (massMax2 - massMin2);
    const double qTProposalDensity = 2.0 / (qTMax2 - qTMin2);
    const double rapidityPhiProposalDensity =
        1.0 / ((phaseSpace.rapidityMax - phaseSpace.rapidityMin) *
               (phaseSpace.phiMax - phaseSpace.phiMin));
    const double proposalDensity =
        massProposalDensity * qTProposalDensity * rapidityPhiProposalDensity;
    return makeWeightedDielectronAtKinematics(
        current,
        mass,
        qT,
        rapidity,
        phi,
        proposalDensity,
        unitDecayCosTheta,
        unitDecayPhi,
        electronMass,
        alpha,
        virtualCurrentModel);
}

WeightedDielectronGenerationResult generateWeightedDielectrons(
    const std::vector<ChargedParticle>& selectedParticles,
    const WeightedDielectronGeneratorConfig& config,
    double electronMass,
    double alpha) {
    validateConstants(electronMass, alpha);
    if (!validateDielectronPhaseSpace(config.phaseSpace, electronMass).valid()) {
        throw std::invalid_argument("invalid dielectron phase space");
    }
    if (config.samples < 0) {
        throw std::invalid_argument("dielectron sample count must be non-negative");
    }
    if (config.oversamplingFactor <= 0) {
        throw std::invalid_argument("dielectron oversampling factor must be positive");
    }
    if (config.samples > 0 &&
        config.samples > std::numeric_limits<int>::max() / config.oversamplingFactor) {
        throw std::invalid_argument("dielectron oversampled sample count is too large");
    }

    const int totalSamples = config.samples * config.oversamplingFactor;
    const double inverseOversampling = 1.0 / static_cast<double>(config.oversamplingFactor);
    const LowCurrent current(selectedParticles);
    WeightedDielectronGenerationResult result;
    result.chargeConservation = current.chargeConservation();
    result.samples.reserve(static_cast<std::size_t>(totalSamples));

    std::mt19937_64 rng(config.seed);
    std::vector<double> weights;
    weights.reserve(static_cast<std::size_t>(totalSamples));
    for (int index = 0; index < totalSamples; ++index) {
        auto unit = [&rng]() { return std::generate_canonical<double, 53>(rng); };
        const double unitMass = unit();
        const double unitQT = unit();
        const double unitRapidity = unit();
        const double unitPhi = unit();
        const double unitDecayCosTheta = unit();
        const double unitDecayPhi = unit();
        WeightedDielectronSample sample;
        if (config.kinematicProposal ==
            DielectronKinematicProposal::UniformMassSquaredQT2) {
            sample = makeUniformMassSquaredQT2DielectronSample(
                current,
                config.phaseSpace,
                unitMass,
                unitQT,
                unitRapidity,
                unitPhi,
                unitDecayCosTheta,
                unitDecayPhi,
                electronMass,
                alpha,
                config.virtualCurrentModel);
        } else {
            sample = makeWeightedDielectronSample(
                current,
                config.phaseSpace,
                unitMass,
                unitQT,
                unitRapidity,
                unitPhi,
                unitDecayCosTheta,
                unitDecayPhi,
                electronMass,
                alpha,
                config.virtualCurrentModel);
        }
        sample.dielectron.weight *= inverseOversampling;
        weights.push_back(sample.dielectron.weight);
        result.samples.push_back(sample);
    }
    result.weightSummary = summarizeWeights(weights);
    return result;
}

DielectronEventRecordSample sampleDielectronEventRecord(
    const LowCurrent& current,
    const DielectronEventRecordConfig& config) {
    const auto& space = config.phaseSpace;
    if (!validateDielectronPhaseSpace(space).valid() ||
        !std::isfinite(config.enhancementFactor) || config.enhancementFactor < 1.0 ||
        config.maxProposals <= 0) {
        throw std::invalid_argument("invalid dielectron event-record configuration");
    }
    if (!current.chargeConservation().conserved) {
        throw std::invalid_argument("dielectron event-record current must conserve charge");
    }

    const double sMin = space.massMin * space.massMin;
    const double sMax = space.massMax * space.massMax;
    const double maxRapidity = std::max(std::abs(space.rapidityMin), std::abs(space.rapidityMax));
    const double maxEnergy = std::hypot(space.massMax, space.qTMax) * std::cosh(maxRapidity);
    const double maxMomentum = std::hypot(space.qTMax, maxEnergy * std::tanh(maxRapidity));
    const double maxLightConeEnergy = maxEnergy + maxMomentum;
    if (!std::isfinite(maxLightConeEnergy)) {
        throw std::invalid_argument("dielectron event-record phase space overflows");
    }

    // In the pair rest frame each leg's transverse current is bounded by
    // |Q|/M times the ratio of p.q to |p.q + eta*M^2/2|. For a
    // future-directed causal leg, |p*| <= p*.E in that frame.
    double currentBound = 0.0;
    for (const auto& leg : current.particles()) {
        const auto& p = leg.momentum;
        const double momentum = std::hypot(p.px, p.py, p.pz);
        if (!std::isfinite(leg.charge) || !std::isfinite(p.E) ||
            !std::isfinite(momentum) || p.E <= 0.0 || momentum > p.E * (1.0 + 1e-12)) {
            throw std::invalid_argument("invalid charged leg for dielectron event-record sampling");
        }
        const double mass2 = (p.E - momentum) * (p.E + momentum);
        // p.q >= E*M^2/(q.E + |q|), with a correction for rounding of
        // nominally lightlike legs. For timelike legs p.q >= m*M as well.
        const double dotOverMass2 = std::max(
            p.E / maxLightConeEnergy -
                std::max(0.0, momentum - p.E) * maxMomentum / sMin,
            std::sqrt(std::max(0.0, mass2)) / space.massMax);
        if (!(dotOverMass2 > 0.0) || !std::isfinite(mass2)) {
            throw std::invalid_argument("could not bound charged-leg dot product");
        }
        const double restMomentumRatio = std::hypot(
            1.0, std::sqrt(std::max(0.0, -mass2) / sMin) / dotOverMass2);
        double propagatorRatio = 1.0;
        if (config.virtualCurrentModel == VirtualCurrentModel::LichardEq2_8 &&
            leg.inOutSign == InOutSign::Incoming) {
            if (dotOverMass2 <= 0.5) {
                throw std::invalid_argument(
                    "cannot bound incoming Lichard denominator away from zero in this window");
            }
            propagatorRatio = 1.0 / (1.0 - 0.5 / dotOverMass2);
        }
        currentBound += std::abs(leg.charge) * restMomentumRatio * propagatorRatio;
    }

    // Intensity <= currentBound^2 / M^2, conversion <= alpha/(3*pi*M^2),
    // and the normalized polarization weight <= 3/2. Sample M^2 with
    // density proportional to 1/(M^2)^2 so these factors cancel in the bound.
    const double massIntegral = (1.0 - sMin / sMax) / sMin;
    const double qtRange = (space.qTMax - space.qTMin) * (space.qTMax + space.qTMin);
    const double yRange = space.rapidityMax - space.rapidityMin;
    const double phiRange = space.phiMax - space.phiMin;
    const double angularVolume = 0.5 * qtRange * yRange * phiRange;
    const double productionFactor = FineStructureConstant / (4.0 * pi() * pi());
    const double conversionFactor = FineStructureConstant / (3.0 * pi());
    const double envelope = (1.0 + 1e-8) * 1.5 * productionFactor * conversionFactor *
        currentBound * currentBound * massIntegral * angularVolume;

    DielectronEventRecordSample result;
    result.virtualCurrentModel = config.virtualCurrentModel;
    result.enhancementFactor = config.enhancementFactor;
    result.proposalMean = config.enhancementFactor * envelope;
    if (!std::isfinite(result.proposalMean) || result.proposalMean > config.maxProposals) {
        throw std::runtime_error("dielectron proposal mean exceeds the proposal budget");
    }
    if (currentBound == 0.0) {
        return result;
    }
    if (!(result.proposalMean > 0.0)) {
        throw std::runtime_error("dielectron proposal mean underflowed");
    }

    std::mt19937_64 rng(config.seed);
    auto unit = [&rng]() { return std::generate_canonical<double, 53>(rng); };
    const auto proposals = std::poisson_distribution<std::int64_t>(result.proposalMean)(rng);
    if (proposals > config.maxProposals) {
        throw std::runtime_error("dielectron proposal count exceeds the proposal budget");
    }
    result.proposals = static_cast<int>(proposals);
    for (int trial = 0; trial < result.proposals; ++trial) {
        const double mass = std::clamp(
            space.massMin / std::sqrt(1.0 - unit() * (1.0 - sMin / sMax)),
            space.massMin, space.massMax);
        const double qT = std::sqrt(space.qTMin * space.qTMin + unit() * qtRange);
        const double rapidity = space.rapidityMin + unit() * yRange;
        const double phi = space.phiMin + unit() * phiRange;
        const double decayCosTheta = unit();
        const double decayPhi = unit();
        const double mass2 = mass * mass;
        const double proposalDensity = 1.0 / (mass2 * mass2 * massIntegral * angularVolume);
        auto sample = makeWeightedDielectronAtKinematics(
            current, mass, qT, rapidity, phi, proposalDensity,
            decayCosTheta, decayPhi, ElectronMassGeV, FineStructureConstant,
            config.virtualCurrentModel);
        const double probability = sample.dielectron.weight / envelope;
        if (!std::isfinite(probability) || probability < 0.0 || probability > 1.0) {
            throw std::runtime_error("dielectron sample lies outside the thinning envelope");
        }
        if (unit() < probability) {
            sample.dielectron.weight = 1.0 / config.enhancementFactor;
            result.pairs.push_back(sample.dielectron);
        }
    }
    return result;
}

}  // namespace lowmc
