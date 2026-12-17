#include "lowmc/LowMC.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void require(bool condition, const std::string& message) {
    if (!condition) {
        std::cerr << "FAILED: " << message << '\n';
        std::exit(EXIT_FAILURE);
    }
}

void requireNear(double actual, double expected, double tolerance, const std::string& message) {
    if (std::abs(actual - expected) > tolerance) {
        std::cerr << "FAILED: " << message << "\n  actual: " << actual
                  << "\n  expected: " << expected << "\n  tolerance: " << tolerance << '\n';
        std::exit(EXIT_FAILURE);
    }
}

void requireThrowsInvalidArgument(void (*action)(), const std::string& message) {
    try {
        action();
    } catch (const std::invalid_argument&) {
        return;
    } catch (...) {
        std::cerr << "FAILED: " << message << "\n  threw unexpected exception type\n";
        std::exit(EXIT_FAILURE);
    }

    std::cerr << "FAILED: " << message << "\n  did not throw\n";
    std::exit(EXIT_FAILURE);
}

lowmc::PhotonPhaseSpace testPhaseSpace();

lowmc::FourVector masslessPhotonFromEnergyAndDirection(
    double energy, double nx, double ny, double nz) {
    return lowmc::FourVector{energy, energy * nx, energy * ny, energy * nz};
}

void testChargeNeutralTwoParticleCurrentIsTransverse() {
    const std::vector<lowmc::ChargedParticle> particles = {
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    };

    const lowmc::LowCurrent current(particles);
    const lowmc::FourVector photon = masslessPhotonFromEnergyAndDirection(
        0.1, 1.0 / std::sqrt(2.0), 0.0, 1.0 / std::sqrt(2.0));

    const lowmc::ChargeConservationDiagnostic diagnostic = current.chargeConservation();
    require(diagnostic.conserved, "opposite outgoing charges should conserve selected charge");
    requireNear(diagnostic.netCharge, 0.0, 1.0e-12, "net selected charge");

    const lowmc::FourVector J = current.current(photon);
    requireNear(photon.dot(J), 0.0, 1.0e-12, "charge-conserving current should satisfy k.J=0");
}

void testFiniteMassCollinearRegularization() {
    const double mass = 0.5;
    const double pz = 10.0;
    const double energy = std::sqrt(pz * pz + mass * mass);
    const lowmc::FourVector particle{energy, 0.0, 0.0, pz};
    const lowmc::FourVector collinearPhoton{0.1, 0.0, 0.0, 0.1};

    const double denominator = particle.dot(collinearPhoton);
    require(denominator > 0.0, "massive collinear p.k should remain positive");
    require(std::isfinite(denominator), "massive collinear p.k should be finite");

    const lowmc::LowCurrent current({
        {particle, +1.0, lowmc::InOutSign::Outgoing},
    });
    const double intensity = current.intensity(collinearPhoton);
    require(std::isfinite(intensity), "massive collinear intensity should be finite");
}

void testCurrentSquaredMatchesPairSum() {
    const std::vector<lowmc::ChargedParticle> particles = {
        {lowmc::FourVector{5.0, 0.0, 0.0, 5.0}, +1.0, lowmc::InOutSign::Incoming},
        {lowmc::FourVector{5.0, 0.0, 0.0, -5.0}, -1.0, lowmc::InOutSign::Incoming},
        {lowmc::FourVector{3.0, 1.0, 0.4, 2.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.5, -0.7, -0.2, -1.2}, -1.0, lowmc::InOutSign::Outgoing},
    };

    const lowmc::LowCurrent current(particles);
    const lowmc::FourVector photon = masslessPhotonFromEnergyAndDirection(
        0.2, 0.3, 0.4, std::sqrt(1.0 - 0.3 * 0.3 - 0.4 * 0.4));

    requireNear(
        current.intensity(photon),
        current.intensityPairSum(photon),
        1.0e-12,
        "current-squared intensity should match explicit pair sum");
}

long double longDoubleDot(
    const lowmc::FourVector& first,
    const lowmc::FourVector& second) {
    return static_cast<long double>(first.E) * second.E -
        static_cast<long double>(first.px) * second.px -
        static_cast<long double>(first.py) * second.py -
        static_cast<long double>(first.pz) * second.pz;
}

long double longDoublePairSum(
    const std::vector<lowmc::ChargedParticle>& particles,
    const lowmc::FourVector& photon) {
    long double result = 0.0L;
    for (const lowmc::ChargedParticle& first : particles) {
        const long double firstCharge =
            static_cast<long double>(lowmc::signValue(first.inOutSign)) *
            first.charge;
        const long double firstDenominator =
            longDoubleDot(first.momentum, photon);
        for (const lowmc::ChargedParticle& second : particles) {
            const long double secondCharge =
                static_cast<long double>(lowmc::signValue(second.inOutSign)) *
                second.charge;
            const long double secondDenominator =
                longDoubleDot(second.momentum, photon);
            result += firstCharge * secondCharge *
                (-longDoubleDot(first.momentum, second.momentum)) /
                (firstDenominator * secondDenominator);
        }
    }
    return result;
}

void testRandomMultiparticleCurrentMatchesPairSum() {
    std::mt19937_64 engine(0x51a7c0deULL);
    std::uniform_real_distribution<double> momentum(-5.0, 5.0);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    constexpr int configurations = 256;

    for (int configuration = 0; configuration < configurations; ++configuration) {
        const int chargePairs = 2 + configuration % 5;
        std::vector<lowmc::ChargedParticle> particles;
        particles.reserve(static_cast<std::size_t>(2 * chargePairs));
        for (int pair = 0; pair < chargePairs; ++pair) {
            for (const int effectiveCharge : {+1, -1}) {
                const lowmc::InOutSign inOut = unit(engine) < 0.5
                    ? lowmc::InOutSign::Incoming
                    : lowmc::InOutSign::Outgoing;
                const double eta =
                    static_cast<double>(lowmc::signValue(inOut));
                const double px = momentum(engine);
                const double py = momentum(engine);
                const double pz = momentum(engine);
                const double mass = 0.1 + 0.9 * unit(engine);
                const double energy = std::sqrt(
                    mass * mass + px * px + py * py + pz * pz);
                particles.push_back({
                    lowmc::FourVector{energy, px, py, pz},
                    static_cast<double>(effectiveCharge) / eta,
                    inOut,
                });
            }
        }

        const double cosTheta = -0.95 + 1.9 * unit(engine);
        const double sinTheta = std::sqrt(1.0 - cosTheta * cosTheta);
        const double phi = 2.0 * std::acos(-1.0) * unit(engine);
        const double energy = 0.01 + 0.49 * unit(engine);
        const lowmc::FourVector photon{
            energy,
            energy * sinTheta * std::cos(phi),
            energy * sinTheta * std::sin(phi),
            energy * cosTheta,
        };

        const lowmc::LowCurrent current(particles);
        require(current.chargeConservation().conserved,
            "random multiparticle fixture should conserve signed charge");
        const double currentSquared = current.intensity(photon);
        const lowmc::LowCurrent haissinski(
            particles, lowmc::RealPhotonIntensityModel::HaissinskiTransverse);
        const double pairSum = current.intensityPairSum(photon);
        const long double reference = longDoublePairSum(particles, photon);
        const double scale = std::max(1.0, std::abs(static_cast<double>(reference)));
        requireNear(currentSquared, pairSum, 5.0e-11 * scale,
            "random multiparticle current should match the explicit pair sum");
        requireNear(currentSquared, static_cast<double>(reference), 5.0e-11 * scale,
            "random multiparticle current should match a long-double pair sum");
        requireNear(haissinski.realPhotonIntensity(photon), currentSquared, 5.0e-11 * scale,
            "Haissinski and covariant Low should agree for complete real-photon currents");
    }
}

void testHaissinskiWeightedPhotonsAndYields() {
    const std::vector<lowmc::ChargedParticle> missingTrack = {
        {{2.0, 1.0, 0.0, 0.0}, +1.0, lowmc::InOutSign::Outgoing},
    };
    auto complete = missingTrack;
    complete.push_back({{2.0, -1.0, 0.0, 0.0}, -1.0, lowmc::InOutSign::Outgoing});
    const auto model = lowmc::RealPhotonIntensityModel::HaissinskiTransverse;
    const lowmc::LowCurrent transverse(missingTrack, model);
    const lowmc::FourVector photon{0.1, 0.0, 0.1, 0.0};
    requireNear(transverse.realPhotonIntensity(photon), 25.0, 1.0e-12,
        "one visible track should give the analytic transverse intensity");
    require(lowmc::LowCurrent(missingTrack).realPhotonIntensity(photon) < 0.0,
        "covariant Low has no physical intensity for this incomplete selection");

    lowmc::WeightedEventGeneratorConfig config;
    config.phaseSpace = testPhaseSpace();
    config.samples = 32;
    config.gridConfig = {12, 16, 0};
    const auto low = lowmc::generateWeightedPhotons(complete, config);
    config.realPhotonModel = model;
    const auto full = lowmc::generateWeightedPhotons(complete, config);
    const auto partial = lowmc::generateWeightedPhotons(missingTrack, config);
    require(full.chargeConservation.conserved && !partial.chargeConservation.conserved &&
        partial.chargeConservation.netCharge == 1.0,
        "weighted Haissinski should report the original signed charge sum");
    require(full.samples.size() == low.samples.size() &&
        partial.samples.size() == static_cast<std::size_t>(config.samples),
        "both real-photon models should generate all requested samples");
    for (std::size_t i = 0; i < full.samples.size(); ++i) {
        requireNear(full.photons[i].weight, low.photons[i].weight, 1.0e-12,
            "complete-event weighted samples should agree for the same seed");
        const auto& sample = partial.samples[i];
        const auto& k = sample.photon.momentum;
        const double nx = k.px / k.E;
        const double denominator = 2.0 * k.E - k.px;
        const double twoPi = 2.0 * std::acos(-1.0);
        const double weight = lowmc::FineStructureConstant / (twoPi * twoPi) *
            (1.0 - nx * nx) / (denominator * denominator * sample.proposalDensity);
        requireNear(sample.photon.weight, weight, 1.0e-12,
            "missing-track sample should use the transverse target density");
    }

    const auto& phaseSpace = config.phaseSpace;
    const lowmc::EventYieldIntegrationConfig midpointConfig{4, 12, 16};
    const lowmc::AdaptiveEventYieldIntegrationConfig adaptiveConfig{4, 1, 1, config.gridConfig};
    const auto midpoint = lowmc::estimateEventYield(transverse, phaseSpace, midpointConfig);
    const auto adaptive = lowmc::estimateAdaptiveEventYield(transverse, phaseSpace, adaptiveConfig);
    const auto factorized =
        lowmc::estimateFactorizedAdaptiveEventYield(transverse, phaseSpace, adaptiveConfig);
    require(midpoint.lambdaEvent > 0.0, "missing-track integrated yield should be positive");
    requireNear(adaptive.lambdaEvent, midpoint.lambdaEvent, 1.0e-14,
        "adaptive and midpoint yields should agree on the same angular grid");
    requireNear(factorized.lambdaEvent, midpoint.lambdaEvent, 1.0e-14,
        "the transverse density should obey real-photon kT factorization");
    requireNear(
        lowmc::estimateEventYield(lowmc::LowCurrent(complete, model), phaseSpace, midpointConfig)
            .lambdaEvent,
        lowmc::estimateEventYield(complete, phaseSpace, midpointConfig).lambdaEvent, 1.0e-14,
        "complete-event integrated yields should agree for both models");
}

long double stableBackToBackDipoleIntensity(
    long double mass,
    long double momentum,
    long double photonEnergy,
    long double theta) {
    const long double energy = std::sqrt(momentum * momentum + mass * mass);
    const long double sinTheta = std::sin(theta);
    const long double transverse2 =
        momentum * momentum * sinTheta * sinTheta;
    const long double denominator = mass * mass + transverse2;
    return 4.0L * momentum * momentum * energy * energy *
        sinTheta * sinTheta /
        (photonEnergy * photonEnergy * denominator * denominator);
}

void testBoostedDipoleDoublePrecisionAgainstLongDoubleReference() {
    struct Case {
        double mass;
        double momentum;
        double angleScale;
    };
    const std::vector<Case> cases{
        {0.13957, 1.0, 1.0},
        {0.13957, 1000.0, 0.5},
        {0.00051099895, 45.0, 0.5},
    };
    constexpr double photonEnergy = 0.1;

    for (const Case& test : cases) {
        const double particleEnergy = std::hypot(test.momentum, test.mass);
        const double theta = test.angleScale * test.mass / particleEnergy;
        const lowmc::LowCurrent current({
            {lowmc::FourVector{particleEnergy, 0.0, 0.0, test.momentum},
             +1.0, lowmc::InOutSign::Outgoing},
            {lowmc::FourVector{particleEnergy, 0.0, 0.0, -test.momentum},
             -1.0, lowmc::InOutSign::Outgoing},
        });
        const lowmc::FourVector photon{
            photonEnergy,
            photonEnergy * std::sin(theta),
            0.0,
            photonEnergy * std::cos(theta),
        };
        const long double reference = stableBackToBackDipoleIntensity(
            test.mass, test.momentum, photonEnergy, theta);
        const double relativeDifference = std::abs(
            current.intensity(photon) / static_cast<double>(reference) - 1.0);
        require(relativeDifference < 5.0e-6,
            "boosted dipole double-precision intensity should match the stable reference");
    }
}

void testBackToBackDipoleAngleIntegral() {
    constexpr double mass = 1.0;
    constexpr double beta = 0.8;
    constexpr double photonEnergy = 0.2;
    const double gamma = 1.0 / std::sqrt(1.0 - beta * beta);
    const double particleEnergy = gamma * mass;
    const double momentum = beta * particleEnergy;
    const lowmc::LowCurrent current({
        {lowmc::FourVector{particleEnergy, 0.0, 0.0, momentum},
         +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{particleEnergy, 0.0, 0.0, -momentum},
         -1.0, lowmc::InOutSign::Outgoing},
    });

    constexpr int intervals = 20000;
    const double step = 2.0 / intervals;
    double simpson = 0.0;
    for (int index = 0; index <= intervals; ++index) {
        const double cosTheta = -1.0 + index * step;
        const double sinTheta = std::sqrt(std::max(0.0, 1.0 - cosTheta * cosTheta));
        const lowmc::FourVector photon{
            photonEnergy,
            photonEnergy * sinTheta,
            0.0,
            photonEnergy * cosTheta,
        };
        const double coefficient = index == 0 || index == intervals
            ? 1.0
            : (index % 2 == 0 ? 2.0 : 4.0);
        simpson += coefficient * current.intensity(photon);
    }
    const double numerical = 2.0 * std::acos(-1.0) * step * simpson / 3.0;
    const double analytic = 8.0 * std::acos(-1.0) /
        (photonEnergy * photonEnergy) *
        ((1.0 + beta * beta) / beta * std::atanh(beta) - 1.0);
    requireNear(numerical, analytic, 2.0e-10 * analytic,
        "back-to-back dipole angular integral should match the closed form");
}

void testIncomingOutgoingScatteringAngleIntegral() {
    const double mass = 0.5;
    const double incomingMomentum = 1.0;
    const double outgoingMomentum = 2.0;
    const double incomingEnergy = std::hypot(mass, incomingMomentum);
    const double outgoingEnergy = std::hypot(mass, outgoingMomentum);
    const lowmc::FourVector incoming{
        incomingEnergy, 0.0, 0.0, incomingMomentum};
    const lowmc::FourVector outgoing{
        outgoingEnergy, 0.0, 0.0, outgoingMomentum};
    const lowmc::LowCurrent current({
        {incoming, +1.0, lowmc::InOutSign::Incoming},
        {outgoing, +1.0, lowmc::InOutSign::Outgoing},
    });

    const double photonEnergy = 0.1;
    constexpr int intervals = 20000;
    const double step = 2.0 / static_cast<double>(intervals);
    double simpson = 0.0;
    for (int index = 0; index <= intervals; ++index) {
        const double cosTheta = -1.0 + step * static_cast<double>(index);
        const double sinTheta = std::sqrt(std::max(0.0, 1.0 - cosTheta * cosTheta));
        const lowmc::FourVector photon{
            photonEnergy,
            photonEnergy * sinTheta,
            0.0,
            photonEnergy * cosTheta,
        };
        const double coefficient = (index == 0 || index == intervals)
            ? 1.0
            : (index % 2 == 0 ? 2.0 : 4.0);
        simpson += coefficient * current.intensity(photon);
    }
    const double angularIntegral =
        2.0 * std::acos(-1.0) * step * simpson / 3.0;
    const double numerical = lowmc::FineStructureConstant /
        (4.0 * std::acos(-1.0) * std::acos(-1.0)) *
        photonEnergy * angularIntegral;

    const double relativeGamma = incoming.dot(outgoing) / (mass * mass);
    const double relativeBeta =
        std::sqrt(1.0 - 1.0 / (relativeGamma * relativeGamma));
    const double analytic = lowmc::FineStructureConstant /
        (std::acos(-1.0) * photonEnergy) *
        (std::log((1.0 + relativeBeta) / (1.0 - relativeBeta)) /
             relativeBeta -
         2.0);
    requireNear(
        numerical,
        analytic,
        2.0e-10 * analytic,
        "incoming-outgoing current should reproduce single-scattering radiation");
}

std::vector<lowmc::ChargedParticle> analyticBoundToyParticles() {
    const double mass = 0.35;
    const double px = 1.2;
    const double py = 0.7;
    const double pz = 1.8;
    const double energy =
        std::sqrt(mass * mass + px * px + py * py + pz * pz);
    return {
        {
            lowmc::FourVector{energy, px, py, pz},
            +1.0,
            lowmc::InOutSign::Outgoing,
        },
        {
            lowmc::FourVector{energy, -px, -py, -pz},
            -1.0,
            lowmc::InOutSign::Outgoing,
        },
    };
}

void testAnalyticLowDenominatorAndFactorization() {
    const std::vector<lowmc::ChargedParticle> particles =
        analyticBoundToyParticles();
    const lowmc::LowCurrent current(particles);
    const lowmc::AnalyticLowBound analytic(particles);
    require(analytic.valid(), "massive analytic-bound toy should be valid");
    require(
        analytic.invalidParticleCount() == 0,
        "massive analytic-bound toy should have no invalid particles");

    const std::vector<double> kTValues = {0.02, 0.08, 0.19};
    const std::vector<double> etaValues = {-1.1, 0.25, 1.2};
    const std::vector<double> phiValues = {0.15, 2.0, 5.7};
    for (const double kT : kTValues) {
        for (std::size_t point = 0; point < etaValues.size(); ++point) {
            const double eta = etaValues[point];
            const double phi = phiValues[point];
            const lowmc::FourVector photon =
                lowmc::photonMomentumFromKTEtaPhi(kT, eta, phi);
            for (std::size_t particle = 0;
                 particle < particles.size();
                 ++particle) {
                const double direct =
                    particles[particle].momentum.dot(photon) / kT;
                const double closed =
                    analytic.denominatorScale(particle, eta, phi);
                requireNear(
                    closed,
                    direct,
                    2.0e-13 * std::max(1.0, std::abs(direct)),
                    "closed-form p.k/kT denominator scale");
            }
            const double directAngular =
                current.intensity(photon) * kT * kT;
            const double analyticAngular =
                analytic.angularIntensity(eta, phi);
            requireNear(
                analyticAngular,
                directAngular,
                2.0e-11 *
                    std::max(1.0, std::abs(directAngular)),
                "analytic angular intensity should reproduce kT^2 S(k)");
        }
    }
}

void testAnalyticLowGlobalAndCellBoundsCoverDensePoints() {
    const lowmc::AnalyticLowBound analytic(
        analyticBoundToyParticles());
    const lowmc::AnalyticLowAngularBound global =
        analytic.globalAngularIntensityBound();
    require(global.valid, "analytic global angular bound should be valid");
    const lowmc::AnalyticLowAngularBound cell =
        analytic.cellAngularIntensityBound(-0.4, 0.7, 1.0, 2.4);
    require(cell.valid, "analytic cell angular bound should be valid");
    require(
        cell.value <= global.value,
        "cell-local analytic bound should not exceed the global bound");

    for (int etaIndex = 0; etaIndex < 31; ++etaIndex) {
        const double eta =
            -1.5 + 3.0 *
                (static_cast<double>(etaIndex) + 0.5) / 31.0;
        for (int phiIndex = 0; phiIndex < 37; ++phiIndex) {
            const double phi =
                2.0 * std::acos(-1.0) *
                (static_cast<double>(phiIndex) + 0.5) / 37.0;
            const double angular =
                analytic.angularIntensity(eta, phi);
            require(
                angular <=
                    global.value *
                        (1.0 + 32.0 *
                            std::numeric_limits<double>::epsilon()),
                "global analytic bound should cover dense angular points");
            if (eta >= -0.4 && eta <= 0.7 &&
                phi >= 1.0 && phi <= 2.4) {
                require(
                    angular <=
                        cell.value *
                            (1.0 + 32.0 *
                                std::numeric_limits<double>::epsilon()),
                    "cell analytic bound should cover dense cell points");
            }
        }
    }
}

void testAnalyticLowWeightBoundIncludesProposalNormalization() {
    const std::vector<lowmc::ChargedParticle> particles =
        analyticBoundToyParticles();
    const lowmc::LowCurrent current(particles);
    const lowmc::AnalyticLowBound analytic(particles);
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const double etaPhiDensity =
        lowmc::uniformEtaPhiDensity(phaseSpace);
    const lowmc::AnalyticLowAngularBound angularBound =
        analytic.cellAngularIntensityBound(
            phaseSpace.etaMin,
            phaseSpace.etaMax,
            phaseSpace.phiMin,
            phaseSpace.phiMax);
    const double alpha = 0.01;
    const double weightBound =
        lowmc::analyticLowWeightBound(
            angularBound,
            phaseSpace,
            etaPhiDensity,
            alpha);
    require(
        weightBound > 0.0 && std::isfinite(weightBound),
        "analytic full-weight bound should be positive and finite");

    for (const double kT : {0.025, 0.08, 0.18}) {
        for (const double eta : {-1.0, 0.0, 1.0}) {
            for (const double phi : {0.2, 2.2, 5.5}) {
                const lowmc::FourVector photon =
                    lowmc::photonMomentumFromKTEtaPhi(
                        kT, eta, phi);
                const double proposalDensity =
                    lowmc::logUniformKTDensityPhysicalMeasure(
                        phaseSpace, kT) *
                    etaPhiDensity;
                const double weight =
                    lowmc::lowPhotonDensity(
                        current, photon, alpha) /
                    proposalDensity;
                require(
                    weight <=
                        weightBound *
                            (1.0 + 32.0 *
                                std::numeric_limits<double>::epsilon()),
                    "analytic weight bound should include kT and eta-phi proposal normalization");
            }
        }
    }
}

void testAnalyticLowBoundReportsMasslessFallback() {
    const lowmc::AnalyticLowBound analytic({
        {
            lowmc::FourVector{2.0, 2.0, 0.0, 0.0},
            +1.0,
            lowmc::InOutSign::Outgoing,
        },
    });
    require(
        !analytic.valid(),
        "massless charged input should invalidate finite analytic bound");
    require(
        analytic.invalidParticleCount() == 1,
        "massless analytic bound should count the invalid particle");
    const lowmc::AnalyticLowAngularBound global =
        analytic.globalAngularIntensityBound();
    require(
        !global.valid && std::isinf(global.value),
        "massless analytic bound should request explicit fallback");
}

void testAnalyticLowPeakUsesTrueRapidity() {
    const double mass = 0.8;
    const double px = 0.3;
    const double pz = 0.4;
    const double energy =
        std::sqrt(mass * mass + px * px + pz * pz);
    const lowmc::AnalyticLowBound analytic({
        {
            lowmc::FourVector{energy, px, 0.0, pz},
            +1.0,
            lowmc::InOutSign::Outgoing,
        },
    });
    require(analytic.valid(), "massive slow particle should be valid");
    const double rapidity =
        analytic.legKinematics().front().rapidity;
    const double pseudorapidity = std::asinh(pz / px);
    require(
        std::abs(rapidity - pseudorapidity) > 0.1,
        "slow massive particle should separate rapidity and pseudorapidity");
    const double phi = 0.0;
    require(
        analytic.denominatorScale(0, rapidity, phi) <
            analytic.denominatorScale(
                0, pseudorapidity, phi),
        "fixed-kT denominator should be minimized at true rapidity");
}

void testLowPhotonDensityUsesLowNormalization() {
    const std::vector<lowmc::ChargedParticle> particles = {
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    };

    const lowmc::LowCurrent current(particles);
    const lowmc::FourVector photon = masslessPhotonFromEnergyAndDirection(
        0.1, 1.0 / std::sqrt(2.0), 0.0, 1.0 / std::sqrt(2.0));
    const double alpha = 0.01;
    const double twoPi = 2.0 * std::acos(-1.0);

    requireNear(
        lowmc::lowPhotonDensity(current, photon, alpha),
        alpha / (twoPi * twoPi) * current.intensity(photon),
        1.0e-12,
        "low photon density should be alpha/(2pi)^2 times S(k)");
}

void testLowPhotonDensityDefaultAlphaIsPositive() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::FourVector photon = masslessPhotonFromEnergyAndDirection(
        0.1, 1.0 / std::sqrt(2.0), 0.0, 1.0 / std::sqrt(2.0));

    const double density = lowmc::lowPhotonDensity(current, photon);
    require(density > 0.0, "default-alpha low photon density should be positive");
    require(std::isfinite(density), "default-alpha low photon density should be finite");
}

lowmc::PhotonPhaseSpace testPhaseSpace() {
    return lowmc::PhotonPhaseSpace{
        0.02,
        0.2,
        -1.5,
        1.5,
        0.0,
        2.0 * std::acos(-1.0),
    };
}

void testWeightedPhotonSampleUsesProposalDensityConvention() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::FourVector photon = masslessPhotonFromEnergyAndDirection(
        0.1, 1.0 / std::sqrt(2.0), 0.0, 1.0 / std::sqrt(2.0));
    const double proposalDensity = 3.0;
    const double alpha = 0.01;

    const lowmc::WeightedPhotonSample sample = lowmc::makeWeightedPhotonSample(
        current,
        testPhaseSpace(),
        lowmc::WeightedPhotonProposal{photon, proposalDensity},
        alpha);

    requireNear(
        sample.photon.weight,
        lowmc::lowPhotonDensity(current, photon, alpha) / proposalDensity,
        1.0e-12,
        "weighted photon should use density divided by q_mu");
    requireNear(
        sample.proposalDensity,
        proposalDensity,
        1.0e-12,
        "weighted photon sample should retain proposal density");
    requireNear(
        sample.photon.momentum.E,
        photon.E,
        1.0e-12,
        "weighted photon sample should retain photon momentum");
}

void makeSampleWithZeroProposalDensity() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::FourVector photon = masslessPhotonFromEnergyAndDirection(
        0.1, 1.0 / std::sqrt(2.0), 0.0, 1.0 / std::sqrt(2.0));

    static_cast<void>(lowmc::makeWeightedPhotonSample(
        current,
        testPhaseSpace(),
        lowmc::WeightedPhotonProposal{photon, 0.0}));
}

void makeSampleWithInvalidPhaseSpace() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::FourVector photon = masslessPhotonFromEnergyAndDirection(
        0.1, 1.0 / std::sqrt(2.0), 0.0, 1.0 / std::sqrt(2.0));
    lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    phaseSpace.kTMax = phaseSpace.kTMin;

    static_cast<void>(lowmc::makeWeightedPhotonSample(
        current,
        phaseSpace,
        lowmc::WeightedPhotonProposal{photon, 1.0}));
}

void testLogUniformKTSamplingEndpoints() {
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();

    const lowmc::LogUniformKTProposalPoint lower =
        lowmc::sampleLogUniformKT(phaseSpace, 0.0);
    requireNear(
        lower.kT,
        phaseSpace.kTMin,
        1.0e-15,
        "log-uniform kT sampler should map u=0 to kTMin");

    const lowmc::LogUniformKTProposalPoint middle =
        lowmc::sampleLogUniformKT(phaseSpace, 0.5);
    requireNear(
        middle.kT,
        std::sqrt(phaseSpace.kTMin * phaseSpace.kTMax),
        1.0e-15,
        "log-uniform kT sampler should map u=0.5 to geometric mean");

    const double nearOne = std::nextafter(1.0, 0.0);
    const lowmc::LogUniformKTProposalPoint upper =
        lowmc::sampleLogUniformKT(phaseSpace, nearOne);
    require(
        upper.kT < phaseSpace.kTMax,
        "log-uniform kT sampler should keep u in [0,1) below kTMax");
    require(
        upper.kT > phaseSpace.kTMin,
        "log-uniform kT sampler near u=1 should remain inside range");
}

void testLogUniformKTDensityFormulas() {
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const double kT = 0.05;
    const double normalization = std::log(phaseSpace.kTMax / phaseSpace.kTMin);

    requireNear(
        lowmc::logUniformKTDensityDKT(phaseSpace, kT),
        1.0 / (kT * normalization),
        1.0e-12,
        "log-uniform kT density with respect to dkT");
    requireNear(
        lowmc::logUniformKTDensityPhysicalMeasure(phaseSpace, kT),
        1.0 / (kT * kT * normalization),
        1.0e-12,
        "log-uniform kT density with respect to kT dkT");

    const lowmc::LogUniformKTProposalPoint proposal =
        lowmc::sampleLogUniformKT(phaseSpace, 0.25);
    requireNear(
        proposal.densityDKT,
        lowmc::logUniformKTDensityDKT(phaseSpace, proposal.kT),
        1.0e-12,
        "sampled log-uniform kT point should include dkT density");
    requireNear(
        proposal.densityPhysicalMeasure,
        lowmc::logUniformKTDensityPhysicalMeasure(phaseSpace, proposal.kT),
        1.0e-12,
        "sampled log-uniform kT point should include physical-measure density");
}

void sampleLogUniformKTWithUnitOne() {
    static_cast<void>(lowmc::sampleLogUniformKT(testPhaseSpace(), 1.0));
}

void densityWithKTOutsideRange() {
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    static_cast<void>(lowmc::logUniformKTDensityDKT(phaseSpace, 0.5));
}

void sampleLogUniformKTWithInvalidPhaseSpace() {
    lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    phaseSpace.kTMax = phaseSpace.kTMin;
    static_cast<void>(lowmc::sampleLogUniformKT(phaseSpace, 0.5));
}

void testLogUniformKTRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        sampleLogUniformKTWithUnitOne,
        "log-uniform kT sampler should reject u=1");
    requireThrowsInvalidArgument(
        densityWithKTOutsideRange,
        "log-uniform kT density should reject kT outside range");
    requireThrowsInvalidArgument(
        sampleLogUniformKTWithInvalidPhaseSpace,
        "log-uniform kT sampler should reject invalid phase space");
}

void testUniformEtaPhiSamplingEndpoints() {
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();

    const lowmc::UniformEtaPhiProposalPoint lower =
        lowmc::sampleUniformEtaPhi(phaseSpace, 0.0, 0.0);
    requireNear(
        lower.eta,
        phaseSpace.etaMin,
        1.0e-15,
        "uniform eta-phi sampler should map eta unit 0 to etaMin");
    requireNear(
        lower.phi,
        phaseSpace.phiMin,
        1.0e-15,
        "uniform eta-phi sampler should map phi unit 0 to phiMin");

    const lowmc::UniformEtaPhiProposalPoint middle =
        lowmc::sampleUniformEtaPhi(phaseSpace, 0.5, 0.5);
    requireNear(
        middle.eta,
        0.5 * (phaseSpace.etaMin + phaseSpace.etaMax),
        1.0e-15,
        "uniform eta-phi sampler should map eta unit 0.5 to midpoint");
    requireNear(
        middle.phi,
        0.5 * (phaseSpace.phiMin + phaseSpace.phiMax),
        1.0e-15,
        "uniform eta-phi sampler should map phi unit 0.5 to midpoint");

    const double nearOne = std::nextafter(1.0, 0.0);
    const lowmc::UniformEtaPhiProposalPoint upper =
        lowmc::sampleUniformEtaPhi(phaseSpace, nearOne, nearOne);
    require(
        upper.eta < phaseSpace.etaMax,
        "uniform eta-phi sampler should keep eta below etaMax for u in [0,1)");
    require(
        upper.phi < phaseSpace.phiMax,
        "uniform eta-phi sampler should keep phi below phiMax for u in [0,1)");
}

void testUniformEtaPhiDensityFormula() {
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const double area =
        (phaseSpace.etaMax - phaseSpace.etaMin) *
        (phaseSpace.phiMax - phaseSpace.phiMin);

    requireNear(
        lowmc::uniformEtaPhiDensity(phaseSpace),
        1.0 / area,
        1.0e-12,
        "uniform eta-phi density should be inverse accepted area");

    const lowmc::UniformEtaPhiProposalPoint proposal =
        lowmc::sampleUniformEtaPhi(phaseSpace, 0.25, 0.75);
    requireNear(
        proposal.density,
        lowmc::uniformEtaPhiDensity(phaseSpace),
        1.0e-12,
        "sampled eta-phi proposal should include uniform density");
}

void sampleUniformEtaPhiWithUnitOne() {
    static_cast<void>(lowmc::sampleUniformEtaPhi(testPhaseSpace(), 1.0, 0.5));
}

void sampleUniformEtaPhiWithInvalidPhaseSpace() {
    lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    phaseSpace.phiMax = phaseSpace.phiMin;
    static_cast<void>(lowmc::sampleUniformEtaPhi(phaseSpace, 0.5, 0.5));
}

void testUniformEtaPhiRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        sampleUniformEtaPhiWithUnitOne,
        "uniform eta-phi sampler should reject unit value 1");
    requireThrowsInvalidArgument(
        sampleUniformEtaPhiWithInvalidPhaseSpace,
        "uniform eta-phi sampler should reject invalid phase space");
}

void testPhotonMomentumFromKTEtaPhiIsLightlikeAndHasRequestedKT() {
    const double kT = 0.08;
    const double eta = 0.7;
    const double phi = 1.2;
    const lowmc::FourVector photon = lowmc::photonMomentumFromKTEtaPhi(kT, eta, phi);

    requireNear(
        photon.pt(),
        kT,
        1.0e-15,
        "photon momentum from kT eta phi should preserve kT");
    requireNear(
        photon.mass2(),
        0.0,
        1.0e-15,
        "photon momentum from kT eta phi should be lightlike");
}

void testFixedKTUniformEtaPhiWeightedSampleUsesSliceProposalDensity() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const double kT = 0.08;
    const double alpha = 0.01;

    const lowmc::FixedKTWeightedSample sample =
        lowmc::makeFixedKTUniformEtaPhiWeightedSample(
            current,
            phaseSpace,
            kT,
            0.25,
            0.75,
            alpha);

    requireNear(
        sample.kT,
        kT,
        1.0e-15,
        "fixed-kT weighted sample should retain requested kT");
    requireNear(
        sample.etaPhiProposal.density,
        lowmc::uniformEtaPhiDensity(phaseSpace),
        1.0e-12,
        "fixed-kT weighted sample should use conditional eta-phi density");
    requireNear(
        sample.weightedPhoton.proposalDensity,
        sample.etaPhiProposal.density,
        1.0e-12,
        "fixed-kT weighted sample should pass q_eta_phi as proposal density");
    requireNear(
        sample.weightedPhoton.photon.momentum.pt(),
        kT,
        1.0e-15,
        "fixed-kT weighted sample photon should have requested kT");
    requireNear(
        sample.weightedPhoton.photon.weight,
        lowmc::lowPhotonDensity(current, sample.weightedPhoton.photon.momentum, alpha) /
            sample.etaPhiProposal.density,
        1.0e-12,
        "fixed-kT weighted sample should weight by density divided by q_eta_phi");
}

void makeFixedKTSampleOutsideRange() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });

    static_cast<void>(lowmc::makeFixedKTUniformEtaPhiWeightedSample(
        current,
        testPhaseSpace(),
        1.0,
        0.5,
        0.5));
}

void testFixedKTUniformEtaPhiWeightedSampleRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        makeFixedKTSampleOutsideRange,
        "fixed-kT weighted sample should reject kT outside phase-space range");
}

void testAdaptiveEtaPhiProposalSamplesLocalParticlePatch() {
    const double mass = 0.13957039;
    const double momentum = 10.0;
    const double energy = std::sqrt(momentum * momentum + mass * mass);
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const lowmc::AdaptiveEtaPhiProposalConfig config{
        0.2,
        5.0,
        0.1,
        0.1,
    };
    const std::vector<lowmc::ChargedParticle> particles = {
        {lowmc::FourVector{energy, 0.0, momentum, 0.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{energy, 0.0, -momentum, 0.0}, -1.0, lowmc::InOutSign::Outgoing},
    };

    const lowmc::AdaptiveEtaPhiProposal proposal =
        lowmc::makeAdaptiveEtaPhiProposal(phaseSpace, particles, config);
    require(proposal.components.size() == 2, "adaptive proposal should create two patches");

    const lowmc::AdaptiveEtaPhiProposalPoint sample =
        lowmc::sampleAdaptiveEtaPhi(proposal, 0.3, 0.5, 0.5);
    requireNear(sample.eta, 0.0, 1.0e-12, "adaptive patch sample eta center");
    requireNear(
        sample.phi,
        0.5 * std::acos(-1.0),
        1.0e-12,
        "adaptive patch sample phi center");

    const double area =
        (phaseSpace.etaMax - phaseSpace.etaMin) *
        (phaseSpace.phiMax - phaseSpace.phiMin);
    const double patchArea = 0.2 * 0.2;
    const double expectedDensity = config.uniformFraction / area + 0.4 / patchArea;
    requireNear(
        sample.density,
        expectedDensity,
        1.0e-12,
        "adaptive proposal density should include uniform floor and selected patch");
}

void testFixedKTAdaptiveEtaPhiWeightedSampleUsesAdaptiveDensity() {
    const double mass = 0.13957039;
    const double momentum = 10.0;
    const double energy = std::sqrt(momentum * momentum + mass * mass);
    const lowmc::LowCurrent current({
        {lowmc::FourVector{energy, 0.0, momentum, 0.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{energy, 0.0, -momentum, 0.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const lowmc::AdaptiveEtaPhiProposalConfig config{
        0.2,
        5.0,
        0.1,
        0.1,
    };
    const double kT = 0.08;
    const double alpha = 0.01;

    const lowmc::FixedKTAdaptiveWeightedSample sample =
        lowmc::makeFixedKTAdaptiveEtaPhiWeightedSample(
            current,
            phaseSpace,
            kT,
            0.3,
            0.5,
            0.5,
            config,
            alpha);

    requireNear(
        sample.weightedPhoton.proposalDensity,
        sample.etaPhiProposal.density,
        1.0e-12,
        "adaptive fixed-kT sample should pass adaptive q_eta_phi");
    requireNear(
        sample.weightedPhoton.photon.weight,
        lowmc::lowPhotonDensity(current, sample.weightedPhoton.photon.momentum, alpha) /
            sample.etaPhiProposal.density,
        1.0e-12,
        "adaptive fixed-kT sample should weight by exact density divided by adaptive q");
}

void testSmoothEtaPhiProposalSamplesLocalKernel() {
    const double mass = 0.13957039;
    const double momentum = 10.0;
    const double energy = std::sqrt(momentum * momentum + mass * mass);
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const lowmc::SmoothEtaPhiProposalConfig config{
        0.2,
        5.0,
        0.1,
        0.1,
    };
    const std::vector<lowmc::ChargedParticle> particles = {
        {lowmc::FourVector{energy, 0.0, momentum, 0.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{energy, 0.0, -momentum, 0.0}, -1.0, lowmc::InOutSign::Outgoing},
    };

    const lowmc::SmoothEtaPhiProposal proposal =
        lowmc::makeSmoothEtaPhiProposal(phaseSpace, particles, config);
    require(proposal.components.size() == 2, "smooth proposal should create two kernels");

    const lowmc::SmoothEtaPhiProposalPoint sample =
        lowmc::sampleSmoothEtaPhi(proposal, 0.3, 0.5, 0.5);
    requireNear(sample.eta, 0.0, 1.0e-12, "smooth kernel sample eta center");
    requireNear(
        sample.phi,
        0.5 * std::acos(-1.0),
        1.0e-12,
        "smooth kernel sample phi center");

    const double area =
        (phaseSpace.etaMax - phaseSpace.etaMin) *
        (phaseSpace.phiMax - phaseSpace.phiMin);
    const double expectedDensity = config.uniformFraction / area + 0.4 * 100.0;
    requireNear(
        sample.density,
        expectedDensity,
        1.0e-12,
        "smooth proposal density should include uniform floor and selected kernel");
}

void testFixedKTSmoothEtaPhiWeightedSampleUsesSmoothDensity() {
    const double mass = 0.13957039;
    const double momentum = 10.0;
    const double energy = std::sqrt(momentum * momentum + mass * mass);
    const lowmc::LowCurrent current({
        {lowmc::FourVector{energy, 0.0, momentum, 0.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{energy, 0.0, -momentum, 0.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const lowmc::SmoothEtaPhiProposalConfig config{
        0.2,
        5.0,
        0.1,
        0.1,
    };
    const double kT = 0.08;
    const double alpha = 0.01;

    const lowmc::FixedKTSmoothWeightedSample sample =
        lowmc::makeFixedKTSmoothEtaPhiWeightedSample(
            current,
            phaseSpace,
            kT,
            0.3,
            0.5,
            0.5,
            config,
            alpha);

    requireNear(
        sample.weightedPhoton.proposalDensity,
        sample.etaPhiProposal.density,
        1.0e-12,
        "smooth fixed-kT sample should pass smooth q_eta_phi");
    requireNear(
        sample.weightedPhoton.photon.weight,
        lowmc::lowPhotonDensity(current, sample.weightedPhoton.photon.momentum, alpha) /
            sample.etaPhiProposal.density,
        1.0e-12,
        "smooth fixed-kT sample should weight by exact density divided by smooth q");
}

void testLegCenteredEtaPhiDensityIsNormalizedOnSphere() {
    const double momentum = 0.75;
    const double energy = 1.25;
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const std::vector<lowmc::ChargedParticle> particles = {
        {lowmc::FourVector{energy, momentum, 0.0, 0.0}, +1.0,
         lowmc::InOutSign::Outgoing},
    };
    const lowmc::LegCenteredEtaPhiProposal proposal =
        lowmc::makeLegCenteredEtaPhiProposal(
            phaseSpace,
            particles,
            lowmc::LegCenteredEtaPhiProposalConfig{0.2, 1.0e-12});

    const int etaBins = 500;
    const int phiBins = 720;
    const double etaMin = -10.0;
    const double etaMax = 10.0;
    const double dEta = (etaMax - etaMin) / etaBins;
    const double dPhi = 2.0 * std::acos(-1.0) / phiBins;
    double integral = 0.0;
    for (int iEta = 0; iEta < etaBins; ++iEta) {
        const double eta = etaMin + (iEta + 0.5) * dEta;
        for (int iPhi = 0; iPhi < phiBins; ++iPhi) {
            const double phi = (iPhi + 0.5) * dPhi;
            integral += lowmc::legCenteredEtaPhiDensity(proposal, eta, phi) *
                        dEta * dPhi;
        }
    }
    requireNear(
        integral,
        1.0,
        2.0e-4,
        "leg-centred eta-phi density should integrate to one on the sphere");
}

void testLegCenteredEtaPhiSampleUsesFiniteMassKernel() {
    const double momentum = 0.75;
    const double energy = 1.25;
    const double beta = momentum / energy;
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const lowmc::LegCenteredEtaPhiProposal proposal =
        lowmc::makeLegCenteredEtaPhiProposal(
            phaseSpace,
            {{lowmc::FourVector{energy, momentum, 0.0, 0.0}, +1.0,
              lowmc::InOutSign::Outgoing}},
            lowmc::LegCenteredEtaPhiProposalConfig{0.2, 1.0e-12});

    const double unitPolar = 0.37;
    const lowmc::LegCenteredEtaPhiProposalPoint sample =
        lowmc::sampleLegCenteredEtaPhi(proposal, 0.5, unitPolar, 0.23);
    const double logarithm = std::log1p(beta) - std::log1p(-beta);
    const double expectedCosine =
        (1.0 - (1.0 + beta) * std::exp(-unitPolar * logarithm)) / beta;
    const double sampledCosine = std::cos(sample.phi) / std::cosh(sample.eta);

    requireNear(
        sampledCosine,
        expectedCosine,
        1.0e-12,
        "leg-centred sample should invert the finite-mass denominator kernel");
    require(sample.density > 0.0, "leg-centred sample density should be positive");
}

void testFixedKTLegCenteredWeightedSampleUsesExactTargetDensity() {
    const double mass = 0.13957039;
    const double momentum = 10.0;
    const double energy = std::sqrt(momentum * momentum + mass * mass);
    const lowmc::LowCurrent current({
        {lowmc::FourVector{energy, 0.0, momentum, 0.0}, +1.0,
         lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{energy, 0.0, -momentum, 0.0}, -1.0,
         lowmc::InOutSign::Outgoing},
    });
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const lowmc::LegCenteredEtaPhiProposal proposal =
        lowmc::makeLegCenteredEtaPhiProposal(
            phaseSpace,
            current.particles(),
            lowmc::LegCenteredEtaPhiProposalConfig{0.2, 1.0e-12});
    const double alpha = 0.01;
    const lowmc::FixedKTLegCenteredWeightedSample sample =
        lowmc::makeFixedKTLegCenteredEtaPhiWeightedSample(
            current,
            0.08,
            proposal,
            0.3,
            0.5,
            0.5,
            alpha);

    require(sample.etaPhiProposal.insideAcceptance,
            "controlled leg-centred sample should be inside acceptance");
    requireNear(
        sample.weightedPhoton.proposalDensity,
        sample.etaPhiProposal.density,
        1.0e-12,
        "leg-centred fixed-kT sample should retain analytic proposal density");
    requireNear(
        sample.weightedPhoton.photon.weight,
        lowmc::lowPhotonDensity(current, sample.weightedPhoton.photon.momentum, alpha) /
            sample.etaPhiProposal.density,
        1.0e-12,
        "leg-centred sample should weight by exact Low density over analytic proposal");
}

void testGridAdaptiveEtaPhiProposalBuildsRefinedCells() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const lowmc::GridAdaptiveEtaPhiProposalConfig config{
        2,
        2,
        1,
        0.25,
        0.2,
    };

    const lowmc::GridAdaptiveEtaPhiProposal proposal =
        lowmc::makeGridAdaptiveEtaPhiProposal(current, phaseSpace, 0.08, config);
    require(
        proposal.cells.size() == 7,
        "grid-adaptive proposal should replace one refined cell by four children");

    double mixtureWeight = 0.0;
    for (const lowmc::GridAdaptiveEtaPhiCell& cell : proposal.cells) {
        require(cell.targetMass >= 0.0, "grid-adaptive target masses should be non-negative");
        mixtureWeight += cell.mixtureWeight;
    }
    requireNear(
        mixtureWeight,
        1.0 - config.uniformFraction,
        1.0e-12,
        "grid-adaptive cell mixture weights should sum to adaptive fraction");
}

void testGridAdaptiveEtaPhiSampleUsesPositiveDensity() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::GridAdaptiveEtaPhiProposalConfig config{
        4,
        4,
        1,
        0.25,
        0.2,
    };
    const lowmc::GridAdaptiveEtaPhiProposal proposal =
        lowmc::makeGridAdaptiveEtaPhiProposal(current, testPhaseSpace(), 0.08, config);
    const lowmc::GridAdaptiveEtaPhiProposalPoint sample =
        lowmc::sampleGridAdaptiveEtaPhi(proposal, 0.5, 0.25, 0.5, 0.5);

    require(std::isfinite(sample.density), "grid-adaptive sample density should be finite");
    require(sample.density > 0.0, "grid-adaptive sample density should be positive");
    requireNear(
        sample.density,
        lowmc::gridAdaptiveEtaPhiDensity(proposal, sample.eta, sample.phi),
        1.0e-12,
        "grid-adaptive sampled density should match density evaluator");
}

void testGridAdaptiveVarianceRefinementScoreBuildsProposal() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    lowmc::GridAdaptiveEtaPhiProposalConfig config;
    config.etaBins = 4;
    config.phiBins = 4;
    config.refinementLevels = 1;
    config.refineFraction = 0.25;
    config.uniformFraction = 0.2;
    config.refinementScore = lowmc::GridAdaptiveRefinementScore::Variance;
    config.varianceProbeBins = 3;

    const lowmc::GridAdaptiveEtaPhiProposal proposal =
        lowmc::makeGridAdaptiveEtaPhiProposal(current, testPhaseSpace(), 0.08, config);

    require(!proposal.cells.empty(), "variance-refined proposal should build cells");
    for (const lowmc::GridAdaptiveEtaPhiCell& cell : proposal.cells) {
        require(
            std::isfinite(cell.refinementScore),
            "variance-refined cell score should be finite");
        require(
            cell.refinementScore >= 0.0,
            "variance-refined cell score should be non-negative");
    }
}

void testFixedKTGridAdaptiveEtaPhiWeightedSampleUsesGridDensity() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::GridAdaptiveEtaPhiProposalConfig config{
        4,
        4,
        1,
        0.25,
        0.2,
    };
    const double kT = 0.08;
    const double alpha = 0.01;

    const lowmc::FixedKTGridAdaptiveWeightedSample sample =
        lowmc::makeFixedKTGridAdaptiveEtaPhiWeightedSample(
            current,
            testPhaseSpace(),
            kT,
            0.5,
            0.25,
            0.5,
            0.5,
            config,
            alpha);

    requireNear(
        sample.weightedPhoton.proposalDensity,
        sample.etaPhiProposal.density,
        1.0e-12,
        "grid-adaptive fixed-kT sample should pass grid q_eta_phi");
    requireNear(
        sample.weightedPhoton.photon.weight,
        lowmc::lowPhotonDensity(current, sample.weightedPhoton.photon.momentum, alpha) /
            sample.etaPhiProposal.density,
        1.0e-12,
        "grid-adaptive fixed-kT sample should weight by exact density divided by grid q");
}

void testMinimalWeightedPhotonSampleUsesFullProposalDensity() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const double alpha = 0.01;

    const lowmc::MinimalWeightedPhotonSample sample = lowmc::makeMinimalWeightedPhotonSample(
        current,
        phaseSpace,
        0.5,
        0.25,
        0.75,
        alpha);

    const double expectedProposalDensity =
        sample.kTProposal.densityPhysicalMeasure * sample.etaPhiProposal.density;
    requireNear(
        sample.proposalDensity,
        expectedProposalDensity,
        1.0e-12,
        "minimal weighted sample should combine q_kT_mu and q_eta_phi");
    requireNear(
        sample.weightedPhoton.proposalDensity,
        expectedProposalDensity,
        1.0e-12,
        "minimal weighted photon should receive full q_mu");
    requireNear(
        sample.weightedPhoton.photon.momentum.pt(),
        sample.kTProposal.kT,
        1.0e-15,
        "minimal weighted sample photon should use sampled kT");
    requireNear(
        sample.weightedPhoton.photon.weight,
        lowmc::lowPhotonDensity(current, sample.weightedPhoton.photon.momentum, alpha) /
            expectedProposalDensity,
        1.0e-12,
        "minimal weighted sample should weight by density divided by full q_mu");
}

void testGridAdaptiveWeightedPhotonSampleUsesFullProposalDensity() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
    const lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    const lowmc::GridAdaptiveEtaPhiProposalConfig config{
        4,
        4,
        1,
        0.25,
        0.2,
    };
    const lowmc::GridAdaptiveEtaPhiProposal proposal =
        lowmc::makeGridAdaptiveEtaPhiProposal(current, phaseSpace, 0.08, config);
    const double alpha = 0.01;

    const lowmc::GridAdaptiveWeightedPhotonSample sample =
        lowmc::makeGridAdaptiveWeightedPhotonSample(
            current,
            phaseSpace,
            proposal,
            0.5,
            0.5,
            0.25,
            0.5,
            0.5,
            alpha);

    const double expectedProposalDensity =
        sample.kTProposal.densityPhysicalMeasure * sample.etaPhiProposal.density;
    requireNear(
        sample.proposalDensity,
        expectedProposalDensity,
        1.0e-12,
        "grid full weighted sample should combine q_kT_mu and q_eta_phi");
    requireNear(
        sample.weightedPhoton.proposalDensity,
        expectedProposalDensity,
        1.0e-12,
        "grid full weighted photon should receive full q_mu");
    requireNear(
        sample.weightedPhoton.photon.weight,
        lowmc::lowPhotonDensity(current, sample.weightedPhoton.photon.momentum, alpha) /
            expectedProposalDensity,
        1.0e-12,
        "grid full weighted sample should weight by density divided by full q_mu");
}

void makeMinimalWeightedSampleWithInvalidUnitKT() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{2.0, 0.0, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    });

    static_cast<void>(lowmc::makeMinimalWeightedPhotonSample(
        current,
        testPhaseSpace(),
        1.0,
        0.5,
        0.5));
}

void testMinimalWeightedPhotonSampleRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        makeMinimalWeightedSampleWithInvalidUnitKT,
        "minimal weighted sample should reject invalid kT unit value");
}

void testWeightSummaryComputesBasicDiagnostics() {
    const lowmc::WeightSummary summary = lowmc::summarizeWeights({1.0, 2.0, 3.0});

    require(summary.count == 3, "weight summary should report count");
    requireNear(summary.sumWeight, 6.0, 1.0e-12, "weight summary sum");
    requireNear(summary.minWeight, 1.0, 1.0e-12, "weight summary minimum");
    requireNear(summary.maxWeight, 3.0, 1.0e-12, "weight summary maximum");
    requireNear(summary.meanWeight, 2.0, 1.0e-12, "weight summary mean");
    requireNear(
        summary.meanSquaredWeight,
        14.0 / 3.0,
        1.0e-12,
        "weight summary mean squared weight");
    requireNear(
        summary.varianceWeight,
        2.0 / 3.0,
        1.0e-12,
        "weight summary variance");
    requireNear(
        summary.effectiveSampleSize,
        36.0 / 14.0,
        1.0e-12,
        "weight summary effective sample size");
}

void testWeightSummaryHandlesEmptyAndZeroWeights() {
    const lowmc::WeightSummary empty = lowmc::summarizeWeights({});
    require(empty.count == 0, "empty weight summary should report zero count");
    requireNear(empty.effectiveSampleSize, 0.0, 1.0e-12, "empty effective sample size");

    const lowmc::WeightSummary zeros = lowmc::summarizeWeights({0.0, 0.0});
    require(zeros.count == 2, "zero weight summary should preserve count");
    requireNear(zeros.sumWeight, 0.0, 1.0e-12, "zero weight summary sum");
    requireNear(zeros.effectiveSampleSize, 0.0, 1.0e-12, "zero effective sample size");
}

void summarizeNegativeWeight() {
    static_cast<void>(lowmc::summarizeWeights({1.0, -1.0}));
}

void testWeightSummaryRejectsInvalidWeights() {
    requireThrowsInvalidArgument(
        summarizeNegativeWeight,
        "weight summary should reject negative weights");
}

void testWeightSummaryCanSummarizePhotonsAndWeightedSamples() {
    const std::vector<lowmc::Photon> photons = {
        {lowmc::FourVector{}, 1.0},
        {lowmc::FourVector{}, 3.0},
    };
    const lowmc::WeightSummary photonSummary = lowmc::summarizePhotons(photons);
    requireNear(photonSummary.sumWeight, 4.0, 1.0e-12, "photon weight summary sum");

    const std::vector<lowmc::WeightedPhotonSample> samples = {
        {lowmc::Photon{lowmc::FourVector{}, 2.0}, 0.5},
        {lowmc::Photon{lowmc::FourVector{}, 4.0}, 0.25},
    };
    const lowmc::WeightSummary sampleSummary = lowmc::summarizeWeightedPhotonSamples(samples);
    requireNear(sampleSummary.meanWeight, 3.0, 1.0e-12, "sample weight summary mean");
}

std::vector<lowmc::ChargedParticle> eventGeneratorToyParticles() {
    const double mass = 0.13957039;
    const double momentum = 10.0;
    const double energy = std::sqrt(momentum * momentum + mass * mass);
    return {
        {lowmc::FourVector{energy, 0.0, momentum, 0.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{energy, 0.0, -momentum, 0.0}, -1.0, lowmc::InOutSign::Outgoing},
    };
}

lowmc::WeightedEventGeneratorConfig eventGeneratorTestConfig(std::uint64_t seed) {
    lowmc::GridAdaptiveEtaPhiProposalConfig gridConfig;
    gridConfig.etaBins = 4;
    gridConfig.phiBins = 4;
    gridConfig.refinementLevels = 1;
    gridConfig.refineFraction = 0.25;
    gridConfig.uniformFraction = 0.2;
    return lowmc::WeightedEventGeneratorConfig{
        testPhaseSpace(),
        6,
        seed,
        gridConfig,
    };
}

lowmc::ShapeUnweightingConfig shapeUnweightingTestConfig(std::uint64_t seed) {
    lowmc::GridAdaptiveEtaPhiProposalConfig gridConfig;
    gridConfig.etaBins = 4;
    gridConfig.phiBins = 4;
    gridConfig.refinementLevels = 1;
    gridConfig.refineFraction = 0.25;
    gridConfig.uniformFraction = 0.2;
    return lowmc::ShapeUnweightingConfig{
        testPhaseSpace(),
        12,
        seed,
        gridConfig,
        12,
        2,
        0,
        1.0,
        false,
        1.1,
        0,
        false,
        0.0,
        false,
        0.0,
        lowmc::ShapeUnweightingProbeRule::Interior,
        lowmc::ShapeUnweightingProbePolicy::Fixed,
        4,
        100.0,
        1.0,
        0,
        0.0,
        100.0,
        lowmc::EnvelopeFailurePolicy::Strict,
    };
}

lowmc::EventYieldIntegrationConfig eventYieldTestIntegrationConfig() {
    return lowmc::EventYieldIntegrationConfig{
        4,
        8,
        10,
    };
}

void testEventYieldEstimateIsPositiveAndDeterministic() {
    const lowmc::EventYieldEstimate first =
        lowmc::estimateEventYield(
            eventGeneratorToyParticles(),
            testPhaseSpace(),
            eventYieldTestIntegrationConfig());
    const lowmc::EventYieldEstimate second =
        lowmc::estimateEventYield(
            eventGeneratorToyParticles(),
            testPhaseSpace(),
            eventYieldTestIntegrationConfig());

    require(first.lambdaEvent > 0.0, "event yield estimate should be positive");
    require(std::isfinite(first.lambdaEvent), "event yield estimate should be finite");
    require(first.coarseLambdaEvent > 0.0, "event yield coarse estimate should be positive");
    require(
        std::string(first.method) == "log-kt-eta-phi-midpoint",
        "event yield estimate should report integration method");
    require(std::string(first.status) == "ok", "event yield estimate should report ok status");
    require(
        first.evaluations == first.logKTBins * first.etaBins * first.phiBins,
        "event yield estimate should report evaluation count");
    requireNear(
        first.lambdaEvent,
        second.lambdaEvent,
        1.0e-15,
        "event yield estimate should be deterministic");
}

void testEventYieldEstimateUsesLogKTMeasure() {
    lowmc::PhotonPhaseSpace shiftedPhaseSpace = testPhaseSpace();
    shiftedPhaseSpace.kTMin *= 10.0;
    shiftedPhaseSpace.kTMax *= 10.0;

    const lowmc::EventYieldIntegrationConfig config = eventYieldTestIntegrationConfig();
    const lowmc::EventYieldEstimate base =
        lowmc::estimateEventYield(eventGeneratorToyParticles(), testPhaseSpace(), config);
    const lowmc::EventYieldEstimate shifted =
        lowmc::estimateEventYield(eventGeneratorToyParticles(), shiftedPhaseSpace, config);

    requireNear(
        shifted.lambdaEvent,
        base.lambdaEvent,
        1.0e-12,
        "event yield should be invariant when the same log-kT interval is rescaled");
}

void estimateEventYieldWithInvalidGrid() {
    lowmc::EventYieldIntegrationConfig config = eventYieldTestIntegrationConfig();
    config.etaBins = 0;
    static_cast<void>(
        lowmc::estimateEventYield(eventGeneratorToyParticles(), testPhaseSpace(), config));
}

void estimateEventYieldWithInvalidPhaseSpace() {
    lowmc::PhotonPhaseSpace phaseSpace = testPhaseSpace();
    phaseSpace.kTMax = phaseSpace.kTMin;
    static_cast<void>(
        lowmc::estimateEventYield(
            eventGeneratorToyParticles(),
            phaseSpace,
            eventYieldTestIntegrationConfig()));
}

void testEventYieldEstimateRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        estimateEventYieldWithInvalidGrid,
        "event yield estimate should reject invalid grid");
    requireThrowsInvalidArgument(
        estimateEventYieldWithInvalidPhaseSpace,
        "event yield estimate should reject invalid phase space");
}

void testAdaptiveEventYieldEstimateIsPositiveAndReportsCells() {
    lowmc::AdaptiveEventYieldIntegrationConfig config;
    config.logKTBins = 2;
    config.etaSubBins = 1;
    config.phiSubBins = 1;
    config.gridConfig.etaBins = 4;
    config.gridConfig.phiBins = 4;
    config.gridConfig.refinementLevels = 1;
    config.gridConfig.refineFraction = 0.25;

    const lowmc::EventYieldEstimate estimate =
        lowmc::estimateAdaptiveEventYield(eventGeneratorToyParticles(), testPhaseSpace(), config);

    require(estimate.lambdaEvent > 0.0, "adaptive event yield should be positive");
    require(std::isfinite(estimate.lambdaEvent), "adaptive event yield should be finite");
    require(
        std::string(estimate.method) == "adaptive-log-kt-grid-eta-phi-midpoint",
        "adaptive event yield should report method name");
    require(estimate.gridCells > 0, "adaptive event yield should report grid cells");
    require(
        estimate.evaluations == estimate.gridCells,
        "one sub-bin adaptive yield should evaluate once per reported grid cell");
}

void testFactorizedAdaptiveEventYieldMatchesAdaptiveReference() {
    lowmc::AdaptiveEventYieldIntegrationConfig config;
    config.logKTBins = 3;
    config.etaSubBins = 1;
    config.phiSubBins = 1;
    config.gridConfig.etaBins = 4;
    config.gridConfig.phiBins = 4;
    config.gridConfig.refinementLevels = 1;
    config.gridConfig.refineFraction = 0.25;

    const lowmc::EventYieldEstimate adaptive =
        lowmc::estimateAdaptiveEventYield(eventGeneratorToyParticles(), testPhaseSpace(), config);
    const lowmc::EventYieldEstimate factorized =
        lowmc::estimateFactorizedAdaptiveEventYield(
            eventGeneratorToyParticles(),
            testPhaseSpace(),
            config);

    require(
        std::string(factorized.method) == "factorized-adaptive-eta-phi-midpoint",
        "factorized adaptive event yield should report method name");
    require(factorized.lambdaEvent > 0.0, "factorized adaptive yield should be positive");
    require(std::isfinite(factorized.lambdaEvent), "factorized adaptive yield should be finite");
    require(factorized.gridCells > 0, "factorized adaptive yield should report grid cells");
    require(
        factorized.evaluations == factorized.gridCells,
        "one sub-bin factorized adaptive yield should evaluate once per reported grid cell");
    requireNear(
        factorized.lambdaEvent,
        adaptive.lambdaEvent,
        1.0e-12,
        "factorized adaptive yield should match log-kT adaptive reference");
}

void testPhotonEnergyWindow() {
    // When each angular slice contains the whole energy window, the
    // logarithmic energy integral equals the logarithmic kT integral.
    const std::vector<lowmc::ChargedParticle> particles{
        {{2.0, 1.0, 0.0, 0.0}, +1.0, lowmc::InOutSign::Outgoing},
        {{2.0, -1.0, 0.0, 0.0}, -1.0, lowmc::InOutSign::Outgoing},
    };
    const lowmc::PhotonPhaseSpace bounds{0.002, 0.2, -1.0, 1.0, 0.0, 6.0};
    auto referenceBounds = bounds;
    referenceBounds.kTMin = 0.02;
    referenceBounds.kTMax = 0.1;
    lowmc::AdaptiveEventYieldIntegrationConfig config;
    config.logKTBins = 6;
    const auto reference = lowmc::estimateFactorizedAdaptiveEventYield(particles, referenceBounds, config);
    config.energyWindow = std::array<double, 2>{0.02, 0.1};
    const auto cut = lowmc::estimateAdaptiveEventYield(particles, bounds, config);
    requireNear(cut.lambdaEvent, reference.lambdaEvent, 1e-12,
                "energy-window integral should give the corresponding logarithmic interval");
    config.energyWindow = std::array<double, 2>{1.0, 2.0};
    const auto empty = lowmc::estimateAdaptiveEventYield(particles, bounds, config);
    require(empty.lambdaEvent == 0.0 && std::string(empty.status) == "ok",
            "disjoint energy window should give a valid zero yield");
}

void estimateAdaptiveEventYieldWithInvalidConfig() {
    lowmc::AdaptiveEventYieldIntegrationConfig config;
    config.logKTBins = 0;
    static_cast<void>(
        lowmc::estimateAdaptiveEventYield(eventGeneratorToyParticles(), testPhaseSpace(), config));
}

void estimateFactorizedAdaptiveEventYieldWithInvalidConfig() {
    lowmc::AdaptiveEventYieldIntegrationConfig config;
    config.etaSubBins = 0;
    static_cast<void>(
        lowmc::estimateFactorizedAdaptiveEventYield(
            eventGeneratorToyParticles(),
            testPhaseSpace(),
            config));
}

void testAdaptiveEventYieldRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        estimateAdaptiveEventYieldWithInvalidConfig,
        "adaptive event yield should reject invalid config");
    requireThrowsInvalidArgument(
        estimateFactorizedAdaptiveEventYieldWithInvalidConfig,
        "factorized adaptive event yield should reject invalid config");
}

void testPhotonMultiplicityUsesPoissonMeanAndOversamplingWeight() {
    const double lambdaEvent = 0.25;
    const lowmc::PhotonMultiplicityConfig config{
        4.0,
        12345,
    };
    const lowmc::PhotonMultiplicityDiagnostic first =
        lowmc::samplePhotonMultiplicity(lambdaEvent, config);
    const lowmc::PhotonMultiplicityDiagnostic second =
        lowmc::samplePhotonMultiplicity(lambdaEvent, config);

    requireNear(first.lambdaEvent, lambdaEvent, 1.0e-15, "multiplicity lambda_event");
    requireNear(first.poissonMean, 1.0, 1.0e-15, "oversampled Poisson mean");
    requireNear(first.sampleWeight, 0.25, 1.0e-15, "oversampled analysis weight");
    requireNear(
        first.expectedWeightedCount,
        first.sampleWeight * static_cast<double>(first.sampledPhotons),
        1.0e-15,
        "weighted count should use diagnostic sample weight");
    require(
        first.sampledPhotons == second.sampledPhotons,
        "same-seed multiplicity diagnostic should be reproducible");
}

void samplePhotonMultiplicityWithNegativeLambda() {
    static_cast<void>(lowmc::samplePhotonMultiplicity(-1.0));
}

void samplePhotonMultiplicityWithInvalidOversampling() {
    static_cast<void>(
        lowmc::samplePhotonMultiplicity(1.0, lowmc::PhotonMultiplicityConfig{0.0, 12345}));
}

void testPhotonMultiplicityRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        samplePhotonMultiplicityWithNegativeLambda,
        "multiplicity diagnostic should reject negative lambda_event");
    requireThrowsInvalidArgument(
        samplePhotonMultiplicityWithInvalidOversampling,
        "multiplicity diagnostic should reject invalid oversampling factor");
}

void testParticleSelectionConfigDefaultsMatchAdapterContract() {
    const lowmc::ParticleSelectionConfig config;

    require(
        config.enabled(lowmc::ParticleSelection::IncludeIncomingBeams),
        "adapter selection should include incoming beams by default");
    require(
        config.enabled(lowmc::ParticleSelection::IncludeFinalStableCharged),
        "adapter selection should include final stable charged particles by default");
    require(
        !config.enabled(lowmc::ParticleSelection::IncludeUnstableIntermediateCharged),
        "adapter selection should exclude unstable intermediate charged particles by default");
    require(
        !config.enabled(lowmc::ParticleSelection::IncludeBeamRemnants),
        "adapter selection should exclude beam remnants by default");
}

void testParticleSelectionConfigCanToggleOptions() {
    lowmc::ParticleSelectionConfig config;

    config.set(lowmc::ParticleSelection::IncludeIncomingBeams, false);
    config.set(lowmc::ParticleSelection::IncludeBeamRemnants, true);

    require(
        !config.enabled(lowmc::ParticleSelection::IncludeIncomingBeams),
        "adapter selection should allow disabling incoming beams");
    require(
        config.enabled(lowmc::ParticleSelection::IncludeBeamRemnants),
        "adapter selection should allow explicitly enabling beam remnants");
}

void testAdapterSelectionDiagnosticSummarizesSelectedParticles() {
    const std::vector<lowmc::ChargedParticle> selectedParticles = {
        {lowmc::FourVector{10.0, 0.0, 0.0, 10.0}, +1.0, lowmc::InOutSign::Incoming},
        {lowmc::FourVector{10.0, 0.0, 0.0, -10.0}, -1.0, lowmc::InOutSign::Incoming},
        {lowmc::FourVector{2.0, 0.2, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{3.0, -0.2, 0.0, -1.0}, -1.0, lowmc::InOutSign::Outgoing},
    };
    std::vector<lowmc::RejectedChargedCandidate> rejected = {
        {lowmc::RejectedParticleReason::UnstableIntermediate, +1.0, "generator-index=42"},
        {lowmc::RejectedParticleReason::BeamRemnant, -1.0, "generator-index=43"},
    };

    const lowmc::AdapterSelectionDiagnostic diagnostic =
        lowmc::summarizeAdapterSelection(selectedParticles, rejected);

    require(
        diagnostic.selectedIncomingCharged == 2,
        "adapter diagnostic should count selected incoming charged particles");
    require(
        diagnostic.selectedOutgoingCharged == 2,
        "adapter diagnostic should count selected outgoing charged particles");
    require(
        diagnostic.selectedChargedCount() == selectedParticles.size(),
        "adapter diagnostic should report total selected charged count");
    require(
        diagnostic.rejectedChargedCount() == 2,
        "adapter diagnostic should report rejected charged candidate count");
    requireNear(
        diagnostic.signedChargeSum,
        0.0,
        1.0e-12,
        "adapter diagnostic should compute signed charge sum");
    requireNear(
        diagnostic.ordinaryChargeSum,
        0.0,
        1.0e-12,
        "adapter diagnostic should compute ordinary charge sum");
    require(
        diagnostic.rejectedChargedCandidates[0].reason ==
            lowmc::RejectedParticleReason::UnstableIntermediate,
        "adapter diagnostic should retain rejected charged candidate reasons");
    require(
        diagnostic.rejectedChargedCandidates[0].sourceLabel == "generator-index=42",
        "adapter diagnostic should retain rejected charged candidate source labels");
}

void testAdapterParticleSelectionUsesPDGChargeAndDefaultPolicy() {
    const std::vector<lowmc::AdapterParticleCandidate> candidates = {
        {lowmc::FourVector{100.0, 0.0, 0.0, 100.0}, 2212, true, false, false, "beam"},
        {lowmc::FourVector{2.0, 1.0, 0.0, 0.0}, -211, false, true, false, "pi-"},
        {lowmc::FourVector{1.0, 0.0, 0.0, 1.0}, 22, false, true, false, "gamma"},
        {lowmc::FourVector{3.0, 0.0, 1.0, 0.0}, 9'000'000, false, true, false, "private"},
        {lowmc::FourVector{4.0, 0.0, -1.0, 0.0}, 211, false, true, true, "remnant"},
        {lowmc::FourVector{5.0, 0.0, 0.0, 2.0}, 321, false, false, false, "intermediate"},
    };

    const lowmc::AdapterParticleSelectionResult result =
        lowmc::selectAdapterParticles(candidates);

    require(
        result.selectedParticles.size() == 2,
        "adapter particle selection should select incoming and final stable charged records");
    require(
        result.selectedParticles[0].inOutSign == lowmc::InOutSign::Incoming,
        "adapter particle selection should mark incoming beams");
    requireNear(
        result.selectedParticles[0].charge,
        +1.0,
        1.0e-12,
        "adapter particle selection should assign proton charge");
    require(
        result.selectedParticles[1].inOutSign == lowmc::InOutSign::Outgoing,
        "adapter particle selection should mark final stable records as outgoing");
    requireNear(
        result.selectedParticles[1].charge,
        -1.0,
        1.0e-12,
        "adapter particle selection should assign pion charge");

    require(
        result.diagnostic.selectedIncomingCharged == 1,
        "adapter particle selection diagnostic should count selected incoming charged records");
    require(
        result.diagnostic.selectedOutgoingCharged == 1,
        "adapter particle selection diagnostic should count selected outgoing charged records");
    require(
        result.diagnostic.ignoredNeutralCandidates == 1,
        "adapter particle selection diagnostic should count ignored neutral candidates");
    require(
        result.diagnostic.rejectedChargedCount() == 3,
        "adapter particle selection diagnostic should count rejected charged candidates");
    requireNear(
        result.diagnostic.signedChargeSum,
        -2.0,
        1.0e-12,
        "adapter particle selection diagnostic should compute signed charge sum");
    requireNear(
        result.diagnostic.ordinaryChargeSum,
        0.0,
        1.0e-12,
        "adapter particle selection diagnostic should compute ordinary charge sum");
    require(
        result.diagnostic.rejectedChargedCandidates[0].reason ==
            lowmc::RejectedParticleReason::UnsupportedCharge,
        "adapter particle selection should reject unsupported PDG ids explicitly");
    require(
        result.diagnostic.rejectedChargedCandidates[0].sourceLabel == "private",
        "adapter particle selection should keep source label for unsupported charge");
    require(
        result.diagnostic.rejectedChargedCandidates[1].reason ==
            lowmc::RejectedParticleReason::BeamRemnant,
        "adapter particle selection should reject beam remnants by default");
    require(
        result.diagnostic.rejectedChargedCandidates[2].reason ==
            lowmc::RejectedParticleReason::UnstableIntermediate,
        "adapter particle selection should reject unstable intermediates by default");
}

void testAdapterParticleSelectionCanDisableIncomingBeams() {
    lowmc::ParticleSelectionConfig config;
    config.includeIncomingBeams = false;

    const lowmc::AdapterParticleSelectionResult result = lowmc::selectAdapterParticles(
        {{lowmc::FourVector{100.0, 0.0, 0.0, 100.0}, 2212, true, false, false, "beam"}},
        config);

    require(
        result.selectedParticles.empty(),
        "adapter particle selection should obey disabled incoming-beam option");
    require(
        result.diagnostic.rejectedChargedCount() == 1,
        "adapter particle selection should report excluded incoming beam");
    require(
        result.diagnostic.rejectedChargedCandidates[0].reason ==
            lowmc::RejectedParticleReason::OutsideSelection,
        "adapter particle selection should use outside-selection reason for disabled incoming");
}

void testAdapterParticleSelectionCanIncludeUnstableIntermediates() {
    lowmc::ParticleSelectionConfig config;
    config.includeUnstableIntermediateCharged = true;

    const lowmc::AdapterParticleSelectionResult result = lowmc::selectAdapterParticles(
        {{lowmc::FourVector{5.0, 0.0, 0.0, 2.0}, 321, false, false, false, "intermediate"}},
        config);

    require(
        result.selectedParticles.size() == 1,
        "adapter particle selection should allow explicit unstable-intermediate inclusion");
    require(
        result.selectedParticles[0].inOutSign == lowmc::InOutSign::Outgoing,
        "included unstable intermediates should be treated as outgoing candidates");
    requireNear(
        result.selectedParticles[0].charge,
        +1.0,
        1.0e-12,
        "included unstable intermediates should use PDG charge");
}

void testAdapterParticleSelectionRejectsAmbiguousRecords() {
    const lowmc::AdapterParticleSelectionResult result = lowmc::selectAdapterParticles({
        {lowmc::FourVector{10.0, 0.0, 0.0, 10.0}, 2212, true, true, false, "ambiguous"},
    });

    require(
        result.selectedParticles.empty(),
        "adapter particle selection should not select ambiguous records");
    require(
        result.diagnostic.rejectedChargedCount() == 1,
        "adapter particle selection should report ambiguous charged records");
    require(
        result.diagnostic.rejectedChargedCandidates[0].reason ==
            lowmc::RejectedParticleReason::AmbiguousRecord,
        "adapter particle selection should use ambiguous-record reason");
}

void requirePDGCharge(
    int pdgId,
    int expectedChargeTimesThree,
    const std::string& message) {
    const lowmc::PDGChargeLookupResult result = lowmc::chargeTimesThreeFromPDG(pdgId);
    require(result.known, message + " should have known charge");
    require(
        result.chargeTimesThree == expectedChargeTimesThree,
        message + " should have expected charge");
}

void requireUnknownPDGCharge(int pdgId, const std::string& message) {
    const lowmc::PDGChargeLookupResult result = lowmc::chargeTimesThreeFromPDG(pdgId);
    require(!result.known, message + " should have unsupported charge");
}

void testPDGChargeLookupHandlesElementaryParticles() {
    requirePDGCharge(2, +2, "u quark");
    requirePDGCharge(-2, -2, "anti-u quark");
    requirePDGCharge(1, -1, "d quark");
    requirePDGCharge(-1, +1, "anti-d quark");
    requirePDGCharge(11, -3, "electron");
    requirePDGCharge(-11, +3, "positron");
    requirePDGCharge(12, 0, "electron neutrino");
    requirePDGCharge(22, 0, "photon");
    requirePDGCharge(21, 0, "gluon");
    requirePDGCharge(23, 0, "Z boson");
    requirePDGCharge(24, +3, "W plus");
    requirePDGCharge(-24, -3, "W minus");
    requirePDGCharge(25, 0, "Higgs boson");
}

void testPDGChargeLookupHandlesOrdinaryMesons() {
    requirePDGCharge(211, +3, "pi plus");
    requirePDGCharge(-211, -3, "pi minus");
    requirePDGCharge(111, 0, "pi zero");
    requirePDGCharge(321, +3, "K plus");
    requirePDGCharge(-321, -3, "K minus");
    requirePDGCharge(311, 0, "K zero");
    requirePDGCharge(130, 0, "K long");
    requirePDGCharge(310, 0, "K short");
    requirePDGCharge(411, +3, "D plus");
    requirePDGCharge(421, 0, "D zero");
    requirePDGCharge(521, +3, "B plus");
    requirePDGCharge(511, 0, "B zero");
}

void testPDGChargeLookupHandlesOrdinaryBaryons() {
    requirePDGCharge(2212, +3, "proton");
    requirePDGCharge(-2212, -3, "antiproton");
    requirePDGCharge(2112, 0, "neutron");
    requirePDGCharge(3122, 0, "Lambda zero");
    requirePDGCharge(3222, +3, "Sigma plus");
    requirePDGCharge(3112, -3, "Sigma minus");
    requirePDGCharge(3312, -3, "Xi minus");
    requirePDGCharge(3334, -3, "Omega minus");
    requirePDGCharge(-3334, +3, "anti-Omega plus");
}

void testPDGChargeLookupHandlesIonsAndUnknownIds() {
    requirePDGCharge(1'000'010'020, +3, "deuteron");
    requirePDGCharge(-1'000'010'020, -3, "anti-deuteron");
    requirePDGCharge(1'000'020'040, +6, "alpha particle");
    requireUnknownPDGCharge(0, "zero PDG id");
    requireUnknownPDGCharge(9'000'000, "generator-specific private id");
    requireUnknownPDGCharge(10'000'001, "unsupported extension id");
    requireUnknownPDGCharge(1103, "diquark id");
}

void testWeightedEventGeneratorIsReproducible() {
    const lowmc::WeightedEventGenerationResult first =
        lowmc::generateWeightedPhotons(
            eventGeneratorToyParticles(),
            eventGeneratorTestConfig(123));
    const lowmc::WeightedEventGenerationResult second =
        lowmc::generateWeightedPhotons(
            eventGeneratorToyParticles(),
            eventGeneratorTestConfig(123));

    require(first.photons.size() == 6, "event generator should return requested samples");
    require(first.samples.size() == 6, "event generator should return requested sample records");
    require(
        first.photons.size() == second.photons.size(),
        "same-seed event generator runs should have same photon count");
    for (std::size_t index = 0; index < first.photons.size(); ++index) {
        requireNear(
            first.photons[index].momentum.E,
            second.photons[index].momentum.E,
            1.0e-15,
            "same-seed photon energy");
        requireNear(
            first.photons[index].momentum.px,
            second.photons[index].momentum.px,
            1.0e-15,
            "same-seed photon px");
        requireNear(
            first.photons[index].weight,
            second.photons[index].weight,
            1.0e-15,
            "same-seed photon weight");
        requireNear(
            first.samples[index].proposalDensity,
            second.samples[index].proposalDensity,
            1.0e-15,
            "same-seed proposal density");
    }
}

void testWeightedEventGeneratorChangesWithSeed() {
    const lowmc::WeightedEventGenerationResult first =
        lowmc::generateWeightedPhotons(
            eventGeneratorToyParticles(),
            eventGeneratorTestConfig(123));
    const lowmc::WeightedEventGenerationResult second =
        lowmc::generateWeightedPhotons(
            eventGeneratorToyParticles(),
            eventGeneratorTestConfig(124));

    require(
        std::abs(first.photons.front().momentum.E - second.photons.front().momentum.E) >
            1.0e-15 ||
        std::abs(first.photons.front().weight - second.photons.front().weight) > 1.0e-15,
        "different seeds should change generated photons");
}

void testWeightedEventGeneratorReportsDiagnostics() {
    const lowmc::WeightedEventGenerationResult result =
        lowmc::generateWeightedPhotons(
            eventGeneratorToyParticles(),
            eventGeneratorTestConfig(123));

    require(result.chargeConservation.conserved, "two-pion event should conserve charge");
    require(
        result.samples.size() == result.photons.size(),
        "event generator sample records and photon convenience vector should match");
    for (std::size_t index = 0; index < result.samples.size(); ++index) {
        requireNear(
            result.samples[index].photon.weight,
            result.photons[index].weight,
            1.0e-15,
            "sample record photon should match photon vector");
        require(
            result.samples[index].proposalDensity > 0.0,
            "event generator sample should retain positive proposal density");
        requireNear(
            result.samples[index].photon.momentum.pt(),
            result.samples[index].kT,
            1.0e-15,
            "sample record kT should match photon momentum");
    }
    requireNear(
        result.gridBuildKT,
        std::sqrt(testPhaseSpace().kTMin * testPhaseSpace().kTMax),
        1.0e-15,
        "event generator should build grid at geometric mean kT");
    requireNear(
        result.weightSummary.meanWeight,
        lowmc::summarizePhotons(result.photons).meanWeight,
        1.0e-12,
        "event generator weight summary should summarize returned photons");
}

void testWeightedEventGeneratorAppliesOversamplingFactor() {
    lowmc::WeightedEventGeneratorConfig baseConfig = eventGeneratorTestConfig(123);
    lowmc::WeightedEventGeneratorConfig oversampledConfig = baseConfig;
    oversampledConfig.oversamplingFactor = 3;

    const lowmc::WeightedEventGenerationResult base =
        lowmc::generateWeightedPhotons(eventGeneratorToyParticles(), baseConfig);
    const lowmc::WeightedEventGenerationResult oversampled =
        lowmc::generateWeightedPhotons(eventGeneratorToyParticles(), oversampledConfig);

    require(
        oversampled.samples.size() == base.samples.size() * 3,
        "oversampling factor should multiply returned sample records");
    require(
        oversampled.photons.size() == base.photons.size() * 3,
        "oversampling factor should multiply returned photons");

    for (std::size_t index = 0; index < base.samples.size(); ++index) {
        requireNear(
            oversampled.samples[index].photon.momentum.E,
            base.samples[index].photon.momentum.E,
            1.0e-15,
            "oversampling should preserve sampled photon sequence");
        requireNear(
            oversampled.samples[index].proposalDensity,
            base.samples[index].proposalDensity,
            1.0e-15,
            "oversampling should preserve proposal density sequence");
        requireNear(
            oversampled.samples[index].photon.weight * 3.0,
            base.samples[index].photon.weight,
            1.0e-14,
            "oversampling should scale individual weights down");
    }

    require(
        oversampled.weightSummary.count == oversampled.photons.size(),
        "oversampled weight summary should summarize scaled returned photons");
}

void generateWeightedEventWithInvalidPhaseSpace() {
    lowmc::WeightedEventGeneratorConfig config = eventGeneratorTestConfig(123);
    config.phaseSpace.kTMax = config.phaseSpace.kTMin;
    static_cast<void>(lowmc::generateWeightedPhotons(eventGeneratorToyParticles(), config));
}

void generateWeightedEventWithInvalidOversamplingFactor() {
    lowmc::WeightedEventGeneratorConfig config = eventGeneratorTestConfig(123);
    config.oversamplingFactor = 0;
    static_cast<void>(lowmc::generateWeightedPhotons(eventGeneratorToyParticles(), config));
}

void generateWeightedEventWithTooManyOversampledPhotons() {
    lowmc::WeightedEventGeneratorConfig config = eventGeneratorTestConfig(123);
    config.samples = std::numeric_limits<int>::max();
    config.oversamplingFactor = 2;
    static_cast<void>(lowmc::generateWeightedPhotons(eventGeneratorToyParticles(), config));
}

void testWeightedEventGeneratorRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        generateWeightedEventWithInvalidPhaseSpace,
        "event generator should reject invalid phase space");
    requireThrowsInvalidArgument(
        generateWeightedEventWithInvalidOversamplingFactor,
        "event generator should reject invalid oversampling factor");
    requireThrowsInvalidArgument(
        generateWeightedEventWithTooManyOversampledPhotons,
        "event generator should reject oversampled sample-count overflow");
}

void testShapeUnweightingReturnsDiagnosticsAndUnitWeightCandidates() {
    const lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    const lowmc::ShapeUnweightingResult result =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config);

    require(
        result.status == lowmc::ShapeUnweightingStatus::Ok,
        "shape unweighting should succeed with conservative safety factor");
    require(result.chargeConservation.conserved, "shape unweighting should report charge conservation");
    require(
        result.envelope.trialCount == config.trials,
        "shape unweighting diagnostics should report trial count");
    require(
        result.envelope.calibrationCount == config.calibrationTrials,
        "shape unweighting diagnostics should report calibration count");
    require(
        result.envelope.gridCellCount > 0,
        "shape unweighting diagnostics should report grid cell count");
    require(
        result.envelope.probeEvaluations ==
            result.envelope.gridCellCount *
                static_cast<std::size_t>(config.probeBins) *
                static_cast<std::size_t>(config.probeBins),
        "shape unweighting diagnostics should report probe evaluation count");
    require(
        result.envelope.baseProbeBins == config.probeBins,
        "default shape unweighting should use the full base probe lattice");
    require(
        result.envelope.fullBaseProbeCellCount ==
            static_cast<int>(result.envelope.gridCellCount),
        "default shape unweighting should full-probe every grid cell");
    require(
        result.envelope.reducedProbeCompensationFactor == 1.0,
        "default shape unweighting should report no reduced-probe compensation");
    require(
        result.envelope.reducedProbeCompensatedCellCount == 0,
        "default shape unweighting should not compensate full-probed cells");
    require(
        result.envelope.promotedCellCount == 0,
        "fixed shape unweighting should not promote cells");
    require(
        result.envelope.acceptedCount == static_cast<int>(result.candidates.size()),
        "shape unweighting accepted count should match candidates");
    require(
        result.envelope.failedEnvelopeCount == 0,
        "conservative shape unweighting config should have no envelope failures");
    require(
        result.envelope.observedAcceptanceEfficiency >= 0.0 &&
            result.envelope.observedAcceptanceEfficiency <= 1.0,
        "shape unweighting observed acceptance should be a probability");
    require(
        result.envelope.envelopeIntegral > 0.0,
        "shape unweighting should report positive envelope integral");
    require(
        result.envelope.gridSeconds >= 0.0 &&
            result.envelope.baseProbeSeconds >= 0.0 &&
            result.envelope.calibrationSeconds >= 0.0 &&
            result.envelope.probePlanSeconds >= 0.0 &&
            result.envelope.boostedProbeSeconds >= 0.0 &&
            result.envelope.envelopeBuildSeconds >= 0.0 &&
            result.envelope.trialSeconds >= 0.0 &&
            result.envelope.finalizationSeconds >= 0.0,
        "shape unweighting timing diagnostics should be non-negative");
    require(
        result.envelope.gridSeconds > 0.0 &&
            result.envelope.baseProbeSeconds > 0.0 &&
            result.envelope.calibrationSeconds > 0.0 &&
            result.envelope.trialSeconds > 0.0,
        "shape unweighting should report positive time for active work blocks");

    for (const lowmc::ShapeUnweightedPhotonCandidate& candidate : result.candidates) {
        requireNear(
            candidate.photon.weight,
            1.0,
            1.0e-15,
            "shape-unweighted candidates should carry unit photon weight");
        requireNear(
            candidate.photon.momentum.pt(),
            candidate.kT,
            1.0e-15,
            "shape-unweighted candidate kT should match photon momentum");
    }
}

void testShapeUnweightingAnalyticBoundAuditIsNonMutatingAndSafe() {
    lowmc::ShapeUnweightingConfig auditedConfig =
        shapeUnweightingTestConfig(24680);
    auditedConfig.trials = 128;
    auditedConfig.calibrationTrials = 64;
    auditedConfig.probeBins = 5;
    auditedConfig.auditAnalyticBounds = true;
    lowmc::ShapeUnweightingConfig referenceConfig = auditedConfig;
    referenceConfig.auditAnalyticBounds = false;

    const lowmc::ShapeUnweightingResult audited =
        lowmc::generateShapeUnweightedPhotonCandidates(
            eventGeneratorToyParticles(), auditedConfig);
    const lowmc::ShapeUnweightingResult reference =
        lowmc::generateShapeUnweightedPhotonCandidates(
            eventGeneratorToyParticles(), referenceConfig);

    require(
        audited.status == reference.status,
        "analytic-bound audit should not change shape status");
    require(
        audited.candidates.size() == reference.candidates.size(),
        "analytic-bound audit should not change accepted candidates");
    requireNear(
        audited.envelope.envelopeIntegral,
        reference.envelope.envelopeIntegral,
        1.0e-15,
        "analytic-bound audit should not change empirical envelope");
    require(
        audited.envelope.analyticBoundAuditEnabled,
        "analytic-bound audit should report that it is enabled");
    require(
        audited.envelope.analyticBoundAvailable,
        "massive two-pion analytic bounds should be available");
    require(
        audited.envelope.analyticBoundInvalidParticleCount == 0 &&
            audited.envelope.analyticBoundFallbackCellCount == 0,
        "massive two-pion analytic audit should need no fallback");
    require(
        audited.envelope.analyticBoundObservedViolationCount == 0 &&
            audited.envelope.analyticBoundTrialViolationCount == 0,
        "analytic bounds should cover probes, calibration, and trials");
    require(
        audited.envelope.analyticBoundCellCount ==
            static_cast<int>(audited.envelope.gridCellCount),
        "analytic audit should inspect every grid cell");
    require(
        audited.envelope.analyticCellEnvelopeIntegral > 0.0 &&
            std::isfinite(
                audited.envelope.analyticCellEnvelopeIntegral),
        "analytic cell envelope integral should be finite and positive");
    require(
        audited.envelope.analyticMaxObservedOverBound <= 1.0 &&
            audited.envelope.analyticMaxTrialOverBound <= 1.0,
        "observed analytic-bound ratios should not exceed one");
    require(
        audited.envelope.analyticBoundPairEvaluations > 0,
        "analytic audit should report pair evaluations");
}

std::vector<lowmc::ChargedParticle> slowForwardPionPair() {
    const double mass = 0.13957039;
    const double momentum = 0.1;
    const double pseudorapidity = 2.0;
    const double pT =
        momentum / std::cosh(pseudorapidity);
    const double pz =
        pT * std::sinh(pseudorapidity);
    const double energy =
        std::sqrt(mass * mass + momentum * momentum);
    return {
        {
            lowmc::FourVector{energy, pT, 0.0, pz},
            +1.0,
            lowmc::InOutSign::Outgoing,
        },
        {
            lowmc::FourVector{energy, -pT, 0.0, -pz},
            -1.0,
            lowmc::InOutSign::Outgoing,
        },
    };
}

void testShapeUnweightingTrueRapidityCentersAreDiagnosticOnly() {
    lowmc::ShapeUnweightingConfig pseudorapidityConfig =
        shapeUnweightingTestConfig(97531);
    pseudorapidityConfig.trials = 64;
    pseudorapidityConfig.calibrationTrials = 32;
    pseudorapidityConfig.probePolicy =
        lowmc::ShapeUnweightingProbePolicy::BoostedCells;
    pseudorapidityConfig.boostedProbeBins = 5;
    pseudorapidityConfig.boostedCellSafetyFactor = 100.0;
    lowmc::ShapeUnweightingConfig rapidityConfig =
        pseudorapidityConfig;
    rapidityConfig.chargedParticleEtaCenter =
        lowmc::ChargedParticleEtaCenter::Rapidity;

    const std::vector<lowmc::ChargedParticle> particles =
        slowForwardPionPair();
    const lowmc::ShapeUnweightingResult pseudorapidity =
        lowmc::generateShapeUnweightedPhotonCandidates(
            particles, pseudorapidityConfig);
    const lowmc::ShapeUnweightingResult rapidity =
        lowmc::generateShapeUnweightedPhotonCandidates(
            particles, rapidityConfig);

    require(
        pseudorapidity.envelope.chargedParticleEtaCenter ==
            lowmc::ChargedParticleEtaCenter::Pseudorapidity,
        "shape unweighting should keep pseudorapidity centers by default");
    require(
        rapidity.envelope.chargedParticleEtaCenter ==
            lowmc::ChargedParticleEtaCenter::Rapidity,
        "shape diagnostic should report true-rapidity centers");
    require(
        pseudorapidity.envelope.gridCellCount ==
            rapidity.envelope.gridCellCount,
        "center-only probe targeting should not change the adaptive grid");
    require(
        pseudorapidity.gridBuildKT == rapidity.gridBuildKT &&
            pseudorapidity.chargeConservation.netCharge ==
                rapidity.chargeConservation.netCharge,
        "eta-center selection should not change physics inputs");

    const lowmc::LowCurrent pseudorapidityCurrent(particles);
    const lowmc::LowCurrent rapidityCurrent(particles);
    for (int etaIndex = 0; etaIndex < 7; ++etaIndex) {
        const double eta = -3.0 + static_cast<double>(etaIndex);
        for (int phiIndex = 0; phiIndex < 8; ++phiIndex) {
            const double phi =
                2.0 * std::acos(-1.0) *
                static_cast<double>(phiIndex) / 8.0;
            const lowmc::FourVector photon =
                lowmc::photonMomentumFromKTEtaPhi(
                    pseudorapidity.gridBuildKT, eta, phi);
            const double reference =
                lowmc::lowPhotonDensity(
                    pseudorapidityCurrent, photon);
            requireNear(
                lowmc::lowPhotonDensity(
                    rapidityCurrent, photon),
                reference,
                0.0,
                "eta-center mode must not enter the exact Low density");
        }
    }
}

void testShapeUnweightingTargetedBaseProbesFullProbeChargedCells() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.baseProbeBins = 1;
    config.targetedBaseProbes = true;
    config.targetedBaseProbeNeighborScale = 0.0;

    const lowmc::ShapeUnweightingResult result =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config);

    require(
        result.status == lowmc::ShapeUnweightingStatus::Ok,
        "targeted base probes should keep the conservative test envelope valid");
    require(
        result.envelope.baseProbeBins == config.baseProbeBins,
        "targeted base-probe diagnostics should report the reduced base lattice");
    require(
        result.envelope.targetedBaseProbeNeighborScale ==
            config.targetedBaseProbeNeighborScale,
        "targeted base-probe diagnostics should report the neighbor scale");
    require(
        result.envelope.fullBaseProbeCellCount > 0,
        "targeted base probes should full-probe cells containing charged-particle directions");
    require(
        result.envelope.fullBaseProbeCellCount <
            static_cast<int>(result.envelope.gridCellCount),
        "targeted base probes should leave low-risk cells on the reduced lattice");

    const std::size_t allReducedEvaluations = result.envelope.gridCellCount *
        static_cast<std::size_t>(config.baseProbeBins) *
        static_cast<std::size_t>(config.baseProbeBins);
    const std::size_t allFullEvaluations = result.envelope.gridCellCount *
        static_cast<std::size_t>(config.probeBins) *
        static_cast<std::size_t>(config.probeBins);
    require(
        result.envelope.probeEvaluations > allReducedEvaluations,
        "targeted base probes should add work beyond the reduced lattice");
    require(
        result.envelope.probeEvaluations < allFullEvaluations,
        "targeted base probes should save work versus full base probing");
}

void testShapeUnweightingReducedVsFullProbeAuditReportsUnderBoundedCells() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.baseProbeBins = 1;
    config.probeBins = 3;
    config.auditFullBaseProbes = true;
    config.auditSevereCellReportMaxRows = 3;

    const lowmc::ShapeUnweightingResult result =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config);

    require(
        result.envelope.auditCellCount == static_cast<int>(result.envelope.gridCellCount),
        "reduced/full probe audit should inspect every grid cell");
    require(
        result.envelope.auditUnderBoundedCellCount > 0,
        "reduced/full probe audit should find under-bounded cells for coarse probes");
    require(
        result.envelope.auditMaxFullOverBaseProbeRatio > 1.0,
        "reduced/full probe audit should report the maximum full/base ratio");
    require(
        result.envelope.auditRatioAbove110CellCount <=
            result.envelope.auditUnderBoundedCellCount,
        "audit severity buckets should be subsets of under-bounded cells");
    require(
        result.envelope.auditRatioAbove150CellCount <=
            result.envelope.auditRatioAbove110CellCount,
        "audit severity buckets should be ordered");
    require(
        result.envelope.auditRatioAbove200CellCount <=
            result.envelope.auditRatioAbove150CellCount,
        "audit severity buckets should be ordered");
    require(
        result.envelope.auditSevereRatioThreshold == 1.1,
        "audit severe-cell threshold should match the reported >1.10 bucket");
    require(
        result.envelope.auditSevereCellCount == result.envelope.auditRatioAbove110CellCount,
        "audit severe-cell count should match the default >1.10 bucket");
    require(
        result.envelope.auditSevereCalibrationSuspectCellCount <=
            result.envelope.auditSevereCellCount,
        "audit severe calibration-suspect cells should be a subset");
    require(
        result.envelope.auditSevereChargedNearCellCount <=
            result.envelope.auditSevereCellCount,
        "audit severe charged-near cells should be a subset");
    require(
        result.envelope.auditSevereCellCount == 0 ||
            result.envelope.auditSevereProposalMassSum > 0.0,
        "audit severe cells should report positive proposal mass");
    require(
        result.envelope.auditSevereCellCount == 0 ||
            result.envelope.auditSevereMeanCellArea > 0.0,
        "audit severe cells should report positive mean cell area");
    require(
        result.auditCells.size() <= 3,
        "audit sparse cell report should obey the configured row limit");
    for (std::size_t index = 1; index < result.auditCells.size(); ++index) {
        require(
            result.auditCells[index - 1].fullOverReducedRatio >=
                result.auditCells[index].fullOverReducedRatio,
            "audit sparse cell report should be sorted by severity");
    }
    for (const lowmc::ShapeUnweightingAuditCellDiagnostic& cell : result.auditCells) {
        require(
            cell.fullOverReducedRatio > result.envelope.auditSevereRatioThreshold,
            "audit sparse cell report should only contain severe cells");
        require(
            cell.area > 0.0 && cell.proposalMass > 0.0,
            "audit sparse cell report should include positive cell geometry");
    }
}

void testShapeUnweightingCompensatesOnlyReducedBaseProbeCells() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.baseProbeBins = 1;
    config.probeBins = 3;
    config.reducedProbeCompensationFactor = 1.2;
    config.probePolicy = lowmc::ShapeUnweightingProbePolicy::Fixed;

    const lowmc::ShapeUnweightingResult result =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config);

    require(
        result.status == lowmc::ShapeUnweightingStatus::Ok,
        "compensated reduced base probes should still generate candidates");
    require(
        result.envelope.reducedProbeCompensationFactor == config.reducedProbeCompensationFactor,
        "shape unweighting should report the reduced-probe compensation factor");
    require(
        result.envelope.reducedProbeCompensatedCellCount ==
            static_cast<int>(result.envelope.gridCellCount),
        "uniformly reduced base probes should compensate every cell");

    lowmc::ShapeUnweightingConfig fullConfig = config;
    fullConfig.baseProbeBins = fullConfig.probeBins;
    const lowmc::ShapeUnweightingResult fullResult =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), fullConfig);
    require(
        fullResult.envelope.reducedProbeCompensatedCellCount == 0,
        "full base probes should not receive reduced-probe compensation");
}

void testShapeUnweightingEvidenceTargetedBaseProbesFullProbeSuspectCells() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.baseProbeBins = 1;
    config.probeBins = 3;
    config.calibrationTrials = 200;
    config.evidenceTargetedBaseProbes = true;
    config.probePolicy = lowmc::ShapeUnweightingProbePolicy::Fixed;

    const lowmc::ShapeUnweightingResult result =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config);

    require(
        result.status == lowmc::ShapeUnweightingStatus::Ok,
        "evidence-targeted base probes should keep the conservative test envelope valid");
    require(
        result.envelope.suspectCellCount > 0,
        "evidence-targeted test should produce calibration-suspect cells");
    require(
        result.envelope.evidenceBaseProbeCellCount == result.envelope.suspectCellCount,
        "evidence-targeted base probes should full-probe calibration-suspect cells");
    requireNear(
        result.envelope.evidenceTargetedBaseProbeNeighborScale,
        config.evidenceTargetedBaseProbeNeighborScale,
        1.0e-15,
        "evidence-targeted base probes should report the neighbor scale");
    require(
        result.envelope.promotedCellCount == 0,
        "evidence-targeted base probes should be independent of boosted-cell promotion");

    const std::size_t allReducedEvaluations = result.envelope.gridCellCount *
        static_cast<std::size_t>(config.baseProbeBins) *
        static_cast<std::size_t>(config.baseProbeBins);
    require(
        result.envelope.probeEvaluations > allReducedEvaluations,
        "evidence-targeted base probes should add work beyond the reduced lattice");
}

void testShapeUnweightingEvidenceTargetedNeighborsExpandFullProbeCells() {
    lowmc::ShapeUnweightingConfig baseConfig = shapeUnweightingTestConfig(123);
    baseConfig.baseProbeBins = 1;
    baseConfig.probeBins = 3;
    baseConfig.calibrationTrials = 200;
    baseConfig.evidenceTargetedBaseProbes = true;
    baseConfig.probePolicy = lowmc::ShapeUnweightingProbePolicy::Fixed;

    lowmc::ShapeUnweightingConfig neighborConfig = baseConfig;
    neighborConfig.evidenceTargetedBaseProbeNeighborScale = 1.0;

    const lowmc::ShapeUnweightingResult baseResult =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), baseConfig);
    const lowmc::ShapeUnweightingResult neighborResult =
        lowmc::generateShapeUnweightedPhotonCandidates(
            eventGeneratorToyParticles(), neighborConfig);

    require(
        neighborResult.envelope.evidenceBaseProbeCellCount >=
            baseResult.envelope.evidenceBaseProbeCellCount,
        "evidence-targeted neighbor expansion should not reduce full-probed cells");
    require(
        neighborResult.envelope.probeEvaluations >= baseResult.envelope.probeEvaluations,
        "evidence-targeted neighbor expansion should not reduce probe evaluations");
}

void testShapeUnweightingIndexMatchesLinearReference() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.gridConfig.etaBins = 8;
    config.gridConfig.phiBins = 8;
    config.gridConfig.refinementLevels = 2;
    config.gridConfig.refineFraction = 0.25;
    config.targetedRefinementLevels = 2;
    config.targetedRefinementNeighborScale = 0.5;

    const lowmc::ShapeUnweightingIndexConsistencyDiagnostic diagnostic =
        lowmc::validateShapeUnweightingIndexConsistency(eventGeneratorToyParticles(), config);

    require(diagnostic.consistent, "shape-unweighting index should match linear reference");
    require(
        diagnostic.gridCellCount > 0,
        "shape-unweighting index consistency should build cells");
    require(
        diagnostic.pointLookupChecks >= 5 * diagnostic.gridCellCount,
        "shape-unweighting index consistency should check representative cell points");
    require(
        diagnostic.envelopeSamplingChecks > 0,
        "shape-unweighting index consistency should check envelope sampling");
    require(
        diagnostic.knownCellProbeWeightChecks > 0,
        "shape-unweighting index consistency should compare known-cell probe weights");
}

void testShapeUnweightingBoostedCellPolicyPromotesCells() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.probePolicy = lowmc::ShapeUnweightingProbePolicy::BoostedCells;
    config.boostedProbeBins = 4;
    config.boostedCellSafetyFactor = config.safetyFactor;

    const lowmc::ShapeUnweightingResult result =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config);

    require(
        result.envelope.promotedCellCount > 0,
        "boosted-cell probe policy should promote cells near charged particles");
    require(
        result.envelope.probeEvaluations >
            result.envelope.gridCellCount *
                static_cast<std::size_t>(config.probeBins) *
                static_cast<std::size_t>(config.probeBins),
        "boosted-cell probe policy should report extra probe evaluations");
}

void testShapeUnweightingStrictFailureClearsCandidates() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.safetyFactor = 1.0e-12;
    config.failurePolicy = lowmc::EnvelopeFailurePolicy::Strict;

    const lowmc::ShapeUnweightingResult result =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config);

    require(
        result.status == lowmc::ShapeUnweightingStatus::EnvelopeFailed,
        "strict shape unweighting should report envelope failure");
    require(
        result.envelope.failedEnvelopeCount > 0,
        "strict shape unweighting should count envelope failures");
    require(
        result.candidates.empty(),
        "strict shape unweighting should clear candidates after envelope failure");
    require(
        result.envelope.acceptedCount == 0,
        "strict shape unweighting should clear accepted count after envelope failure");
}

void testShapeUnweightingDiagnosticFailureKeepsCandidates() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.safetyFactor = 1.0e-12;
    config.failurePolicy = lowmc::EnvelopeFailurePolicy::Diagnostic;

    const lowmc::ShapeUnweightingResult result =
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config);

    require(
        result.status == lowmc::ShapeUnweightingStatus::EnvelopeFailed,
        "diagnostic shape unweighting should report envelope failure");
    require(
        result.envelope.failedEnvelopeCount > 0,
        "diagnostic shape unweighting should count envelope failures");
    require(
        !result.candidates.empty(),
        "diagnostic shape unweighting should keep accepted candidates with failure evidence");
}

void generateShapeUnweightingWithInvalidProbeBins() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.probeBins = 0;
    static_cast<void>(
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config));
}

void generateShapeUnweightingWithInvalidSafetyFactor() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.safetyFactor = 0.0;
    static_cast<void>(
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config));
}

void generateShapeUnweightingWithInvalidBaseProbeBins() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.baseProbeBins = -1;
    static_cast<void>(
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config));
}

void generateShapeUnweightingWithInvalidReducedProbeCompensationFactor() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.reducedProbeCompensationFactor = 0.99;
    static_cast<void>(
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config));
}

void generateShapeUnweightingWithInvalidAuditSevereRatioThreshold() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.auditSevereRatioThreshold = 1.0;
    static_cast<void>(
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config));
}

void generateShapeUnweightingWithInvalidAuditSevereCellReportMaxRows() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.auditSevereCellReportMaxRows = -1;
    static_cast<void>(
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config));
}

void generateShapeUnweightingWithInvalidTargetedBaseProbeNeighborScale() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.targetedBaseProbeNeighborScale = -1.0;
    static_cast<void>(
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config));
}

void generateShapeUnweightingWithInvalidEvidenceTargetedBaseProbeNeighborScale() {
    lowmc::ShapeUnweightingConfig config = shapeUnweightingTestConfig(123);
    config.evidenceTargetedBaseProbeNeighborScale = -1.0;
    static_cast<void>(
        lowmc::generateShapeUnweightedPhotonCandidates(eventGeneratorToyParticles(), config));
}

void testShapeUnweightingRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        generateShapeUnweightingWithInvalidProbeBins,
        "shape unweighting should reject invalid probe bins");
    requireThrowsInvalidArgument(
        generateShapeUnweightingWithInvalidSafetyFactor,
        "shape unweighting should reject invalid safety factor");
    requireThrowsInvalidArgument(
        generateShapeUnweightingWithInvalidBaseProbeBins,
        "shape unweighting should reject invalid base probe bins");
    requireThrowsInvalidArgument(
        generateShapeUnweightingWithInvalidReducedProbeCompensationFactor,
        "shape unweighting should reject invalid reduced-probe compensation factor");
    requireThrowsInvalidArgument(
        generateShapeUnweightingWithInvalidAuditSevereRatioThreshold,
        "shape unweighting should reject invalid audit severe ratio threshold");
    requireThrowsInvalidArgument(
        generateShapeUnweightingWithInvalidAuditSevereCellReportMaxRows,
        "shape unweighting should reject invalid audit severe cell report row limit");
    requireThrowsInvalidArgument(
        generateShapeUnweightingWithInvalidTargetedBaseProbeNeighborScale,
        "shape unweighting should reject invalid targeted base-probe neighbor scale");
    requireThrowsInvalidArgument(
        generateShapeUnweightingWithInvalidEvidenceTargetedBaseProbeNeighborScale,
        "shape unweighting should reject invalid evidence-targeted base-probe neighbor scale");
}

void testWeightedPhotonSampleRejectsInvalidInputs() {
    requireThrowsInvalidArgument(
        makeSampleWithZeroProposalDensity,
        "weighted photon sample should reject zero proposal density");
    requireThrowsInvalidArgument(
        makeSampleWithInvalidPhaseSpace,
        "weighted photon sample should reject invalid phase space");
}

void testNonConservingChargeSelectionIsReported() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{2.0, 0.0, 0.0, 1.0}, +1.0, lowmc::InOutSign::Outgoing},
    });

    const lowmc::ChargeConservationDiagnostic diagnostic = current.chargeConservation();
    require(!diagnostic.conserved, "single outgoing charged particle should not conserve charge");
    requireNear(diagnostic.netCharge, 1.0, 1.0e-12, "reported non-conserved charge");
}

void requirePhaseSpaceError(
    const lowmc::PhotonPhaseSpace& phaseSpace,
    lowmc::PhotonPhaseSpaceValidationError expectedError,
    const std::string& message) {
    const lowmc::PhotonPhaseSpaceValidation validation =
        lowmc::validatePhotonPhaseSpace(phaseSpace);
    require(!validation.valid(), message + " should be invalid");
    require(validation.error == expectedError, message + " should report the expected error");
}

void testValidPhotonPhaseSpaceIsAccepted() {
    const lowmc::PhotonPhaseSpace phaseSpace{
        0.02,
        0.2,
        -1.5,
        1.5,
        0.0,
        2.0 * std::acos(-1.0),
    };

    const lowmc::PhotonPhaseSpaceValidation validation =
        lowmc::validatePhotonPhaseSpace(phaseSpace);
    require(validation.valid(), "positive non-empty photon phase space should be valid");
}

void testInvalidPhotonPhaseSpacesAreRejected() {
    const lowmc::PhotonPhaseSpace valid{
        0.02,
        0.2,
        -1.5,
        1.5,
        0.0,
        2.0 * std::acos(-1.0),
    };

    lowmc::PhotonPhaseSpace phaseSpace = valid;
    phaseSpace.kTMin = 0.0;
    requirePhaseSpaceError(
        phaseSpace,
        lowmc::PhotonPhaseSpaceValidationError::NonPositiveKTMin,
        "zero kTMin");

    phaseSpace = valid;
    phaseSpace.kTMax = phaseSpace.kTMin;
    requirePhaseSpaceError(
        phaseSpace,
        lowmc::PhotonPhaseSpaceValidationError::EmptyKTRange,
        "empty kT range");

    phaseSpace = valid;
    phaseSpace.etaMax = phaseSpace.etaMin;
    requirePhaseSpaceError(
        phaseSpace,
        lowmc::PhotonPhaseSpaceValidationError::EmptyEtaRange,
        "empty eta range");

    phaseSpace = valid;
    phaseSpace.phiMax = phaseSpace.phiMin;
    requirePhaseSpaceError(
        phaseSpace,
        lowmc::PhotonPhaseSpaceValidationError::EmptyPhiRange,
        "empty phi range");

    phaseSpace = valid;
    phaseSpace.etaMax = std::numeric_limits<double>::infinity();
    requirePhaseSpaceError(
        phaseSpace,
        lowmc::PhotonPhaseSpaceValidationError::NonFiniteBound,
        "non-finite bound");
}

lowmc::DielectronPhaseSpace testDielectronPhaseSpace() {
    return lowmc::DielectronPhaseSpace{
        0.002,
        0.2,
        0.01,
        0.3,
        -1.0,
        1.0,
        0.0,
        2.0 * std::acos(-1.0),
    };
}

lowmc::LowCurrent dielectronTestCurrent() {
    return lowmc::LowCurrent({
        {lowmc::FourVector{3.0, 1.0, 0.0, 2.0}, +1.0, lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{3.0, -1.0, 0.0, -2.0}, -1.0, lowmc::InOutSign::Outgoing},
    });
}

void testVirtualPhotonKinematicsAndWardIdentity() {
    const double mass = 0.08;
    const double qT = 0.12;
    const lowmc::FourVector q =
        lowmc::virtualPhotonMomentumFromMassQTRapidityPhi(mass, qT, 0.7, 1.1);
    requireNear(q.mass2(), mass * mass, 2.0e-16, "virtual photon invariant mass");
    requireNear(q.pt(), qT, 1.0e-15, "virtual photon transverse momentum");

    const lowmc::LowCurrent current = dielectronTestCurrent();
    requireNear(q.dot(current.current(q)), 0.0, 1.0e-12,
        "charge-conserving virtual Low current should satisfy q.J=0");
    require(lowmc::lowVirtualPhotonDensity(current, q) > 0.0,
        "virtual photon density should be positive for the conserved toy current");
}

void testLichardEq2_8CurrentAndWardIdentity() {
    const std::vector<lowmc::ChargedParticle> particles = {
        {lowmc::FourVector{5.0, 0.2, -0.1, 4.7}, +1.0, lowmc::InOutSign::Incoming},
        {lowmc::FourVector{4.0, -0.4, 0.3, 3.5}, +1.0, lowmc::InOutSign::Outgoing},
    };
    const lowmc::LowCurrent current(particles);
    const lowmc::FourVector q =
        lowmc::virtualPhotonMomentumFromMassQTRapidityPhi(0.25, 0.18, 0.3, 0.7);
    const double mass2 = q.mass2();
    const lowmc::FourVector expected =
        -1.0 * (2.0 * particles[0].momentum - q) /
            (2.0 * particles[0].momentum.dot(q) - mass2) +
        (2.0 * particles[1].momentum + q) /
            (2.0 * particles[1].momentum.dot(q) + mass2);
    const lowmc::FourVector actual =
        current.current(q, lowmc::VirtualCurrentModel::LichardEq2_8);

    requireNear(actual.E, expected.E, 1.0e-14, "Lichard Eq. 2.8 current energy");
    requireNear(actual.px, expected.px, 1.0e-14, "Lichard Eq. 2.8 current px");
    requireNear(actual.py, expected.py, 1.0e-14, "Lichard Eq. 2.8 current py");
    requireNear(actual.pz, expected.pz, 1.0e-14, "Lichard Eq. 2.8 current pz");
    requireNear(q.dot(actual), 0.0, 1.0e-13,
        "charge-conserving Lichard Eq. 2.8 current should satisfy q.J=0");
}

void evaluateLichardCurrentAtPole() {
    const lowmc::LowCurrent current({
        {lowmc::FourVector{1.0, 0.0, 0.0, 0.0}, +1.0,
         lowmc::InOutSign::Incoming},
    });
    static_cast<void>(current.current(
        lowmc::FourVector{2.0, 0.0, 0.0, 0.0},
        lowmc::VirtualCurrentModel::LichardEq2_8));
}

void testLichardEq2_8RejectsPole() {
    requireThrowsInvalidArgument(
        evaluateLichardCurrentAtPole,
        "Lichard Eq. 2.8 current should reject a vanishing external-leg denominator");
}

void testKrollWadaThresholdAndNormalization() {
    requireNear(
        lowmc::krollWadaConversionDensityDMass2(2.0 * lowmc::ElectronMassGeV),
        0.0,
        0.0,
        "Kroll-Wada density should vanish exactly at pair threshold");
    const double mass = 0.02;
    const double alpha = 0.01;
    const double mass2 = mass * mass;
    const double ratio = lowmc::ElectronMassGeV * lowmc::ElectronMassGeV / mass2;
    const double expected = alpha / (3.0 * std::acos(-1.0) * mass2) *
        std::sqrt(1.0 - 4.0 * ratio) * (1.0 + 2.0 * ratio);
    requireNear(
        lowmc::krollWadaConversionDensityDMass2(
            mass, lowmc::ElectronMassGeV, alpha),
        expected,
        1.0e-14,
        "Kroll-Wada density should use the dM^2 convention");
}

void testBalekDifferentialAndProjectionFormulas() {
    const lowmc::BalekParameters parameters{
        60.0,
        1.25,
        lowmc::ElectronMassGeV,
        0.01,
    };
    const double mass = 0.2;
    const double qT = 0.1;
    const double pi = std::acos(-1.0);
    const double ratio = parameters.electronMass * parameters.electronMass /
        (mass * mass);
    const double leptonFactor =
        (1.0 + 2.0 * ratio) * std::sqrt(1.0 - 4.0 * ratio);
    const double normalization = parameters.sigmaInelastic * 4.0 *
        parameters.alpha * parameters.alpha * parameters.meanChargeTransferSquared /
        (3.0 * pi * pi);
    const double expectedDifferential = normalization * leptonFactor * qT /
        (mass * (qT * qT + mass * mass));
    requireNear(
        lowmc::balekDifferentialCrossSection(mass, qT, parameters),
        expectedDifferential,
        1.0e-14 * expectedDifferential,
        "Balek differential cross section should implement BPP Eq. (9a)");

    const double qTMax = 0.4;
    const double expectedMassProjection = normalization * leptonFactor /
        (2.0 * mass) * std::log(1.0 + qTMax * qTMax / (mass * mass));
    requireNear(
        lowmc::balekMassProjection(mass, 0.0, qTMax, parameters),
        expectedMassProjection,
        1.0e-14 * expectedMassProjection,
        "Balek mass projection should integrate the qT spectrum analytically");
}

void testWeightedDielectronConservesFourMomentumAndMassShells() {
    const lowmc::WeightedDielectronSample sample =
        lowmc::makeWeightedDielectronSample(
            dielectronTestCurrent(),
            testDielectronPhaseSpace(),
            0.3,
            0.4,
            0.6,
            0.7,
            0.2,
            0.9);
    const lowmc::FourVector pair = sample.dielectron.pairMomentum();
    requireNear(pair.E, sample.virtualPhoton.E, 2.0e-14, "dielectron energy conservation");
    requireNear(pair.px, sample.virtualPhoton.px, 2.0e-14, "dielectron px conservation");
    requireNear(pair.py, sample.virtualPhoton.py, 2.0e-14, "dielectron py conservation");
    requireNear(pair.pz, sample.virtualPhoton.pz, 2.0e-14, "dielectron pz conservation");
    const double electronMass2 = lowmc::ElectronMassGeV * lowmc::ElectronMassGeV;
    requireNear(sample.dielectron.electron.mass2(), electronMass2, 2.0e-15,
        "electron should be on shell");
    requireNear(sample.dielectron.positron.mass2(), electronMass2, 2.0e-15,
        "positron should be on shell");
    require(sample.dielectron.weight > 0.0 && std::isfinite(sample.dielectron.weight),
        "weighted dielectron should have a positive finite weight");
    requireNear(
        sample.dielectron.weight,
        sample.productionDensity * sample.conversionDensityDMass2 *
            sample.decayAngularWeight / sample.proposalDensity,
        1.0e-14 * sample.dielectron.weight,
        "dielectron weight should combine production, conversion, decay, and proposal");
}

void testUniformMassSquaredQT2ProposalIncludesZeroQT() {
    lowmc::DielectronPhaseSpace phaseSpace = testDielectronPhaseSpace();
    phaseSpace.qTMin = 0.0;
    const lowmc::WeightedDielectronSample sample =
        lowmc::makeUniformMassSquaredQT2DielectronSample(
            dielectronTestCurrent(),
            phaseSpace,
            0.25,
            0.0,
            0.5,
            0.5,
            0.25,
            0.75);
    requireNear(sample.qT, 0.0, 0.0,
        "uniform qT-squared proposal should include qT=0 exactly");
    require(sample.proposalDensity > 0.0 && std::isfinite(sample.proposalDensity),
        "uniform M-squared/qT-squared proposal density should be finite at qT=0");
    require(sample.dielectron.weight >= 0.0 && std::isfinite(sample.dielectron.weight),
        "uniform M-squared/qT-squared sample weight should be finite at qT=0");
}

void testDielectronDecayAngularWeightIsNormalized() {
    const lowmc::LowCurrent current = dielectronTestCurrent();
    double sum = 0.0;
    const int cosBins = 80;
    const int phiBins = 96;
    for (int cosIndex = 0; cosIndex < cosBins; ++cosIndex) {
        for (int phiIndex = 0; phiIndex < phiBins; ++phiIndex) {
            const lowmc::WeightedDielectronSample sample =
                lowmc::makeWeightedDielectronSample(
                    current,
                    testDielectronPhaseSpace(),
                    0.4,
                    0.5,
                    0.6,
                    0.7,
                    (static_cast<double>(cosIndex) + 0.5) / cosBins,
                    (static_cast<double>(phiIndex) + 0.5) / phiBins);
            sum += sample.decayAngularWeight;
        }
    }
    requireNear(sum / static_cast<double>(cosBins * phiBins), 1.0, 2.0e-4,
        "polarized decay correction should average to one over isotropic angles");
}

void testDielectronDecayAngularWeightMatchesCovariantContraction() {
    const lowmc::LowCurrent current = dielectronTestCurrent();
    std::mt19937_64 engine(21937);
    const auto unit = [&engine] {
        return std::generate_canonical<double, 53>(engine);
    };
    for (const auto model : {lowmc::VirtualCurrentModel::LeadingLow,
                             lowmc::VirtualCurrentModel::LichardEq2_8}) {
        for (int point = 0; point < 64; ++point) {
            const double mass = unit(), qT = unit(), rapidity = unit();
            const double phi = unit(), decayCos = unit(), decayPhi = unit();
            const auto sample = lowmc::makeUniformMassSquaredQT2DielectronSample(
                current, testDielectronPhaseSpace(),
                mass, qT, rapidity, phi, decayCos, decayPhi,
                lowmc::ElectronMassGeV, lowmc::FineStructureConstant, model);
            const auto j = current.current(sample.virtualPhoton, model);
            const auto l = sample.dielectron.positron - sample.dielectron.electron;
            const double massSquared = sample.virtualPhoton.mass2();
            const double betaSquared = 1.0 -
                4.0 * lowmc::ElectronMassGeV * lowmc::ElectronMassGeV / massSquared;
            const double contraction = -j.mass2() - std::pow(l.dot(j), 2) / massSquared;
            const double angularMean = -j.mass2() * (1.0 - betaSquared / 3.0);
            requireNear(sample.decayAngularWeight, contraction / angularMean, 2.0e-11,
                "decay angular weight should match normalized Lichard Eq. (2.13)");
        }
    }
}

void testDielectronEventRecordRateAndShapes() {
    const auto current = dielectronTestCurrent();
    auto space = testDielectronPhaseSpace();
    space.massMin = 0.055;
    space.qTMin = 0.0;
    constexpr int referenceSamples = 120000;
    constexpr int events = 200;
    constexpr int bins = 4;
    constexpr int categories = 1 + 3 * bins;
    for (const auto model : {lowmc::VirtualCurrentModel::LeadingLow,
                             lowmc::VirtualCurrentModel::LichardEq2_8}) {
        const auto categoryIndices = [&](const lowmc::Dielectron& pair) {
            const auto q = pair.pairMomentum();
            const auto j = current.current(q, model);
            const auto l = pair.electron - pair.positron;
            const double me = lowmc::ElectronMassGeV;
            const double cosSquared = l.dot(j) * l.dot(j) /
                ((q.mass2() - 4.0 * me * me) * (-j.mass2()));
            require(std::isfinite(cosSquared) && cosSquared >= 0.0 && cosSquared <= 1.0 + 1.0e-9,
                "polarization angle must be physical");
            const auto bin = [](double fraction) {
                return static_cast<int>(bins * std::clamp(fraction, 0.0, 0.99999));
            };
            return std::array<int, 4>{
                0,
                1 + bin((std::sqrt(q.mass2()) - space.massMin) / (space.massMax - space.massMin)),
                1 + bins + bin(q.pt() / space.qTMax),
                1 + 2 * bins + bin(std::sqrt(cosSquared)),
            };
        };

        lowmc::WeightedDielectronGeneratorConfig reference;
        reference.phaseSpace = space;
        reference.samples = referenceSamples;
        reference.seed = 83523;
        reference.kinematicProposal = lowmc::DielectronKinematicProposal::UniformMassSquaredQT2;
        reference.virtualCurrentModel = model;
        const auto weighted = lowmc::generateWeightedDielectrons(current.particles(), reference);
        std::array<double, categories> sumWeights{};
        std::array<double, categories> sumSquaredWeights{};
        for (const auto& sample : weighted.samples) {
            const double weight = sample.dielectron.weight;
            for (const int index : categoryIndices(sample.dielectron)) {
                sumWeights[index] += weight;
                sumSquaredWeights[index] += weight * weight;
            }
        }

        lowmc::DielectronEventRecordConfig config;
        config.phaseSpace = space;
        config.virtualCurrentModel = model;
        config.enhancementFactor = 30.0 * referenceSamples / sumWeights[0];
        std::array<int, categories> observed{};
        double sumSquaredCounts = 0.0;
        for (int event = 0; event < events; ++event) {
            config.seed = 48291 + event;
            const auto result = lowmc::sampleDielectronEventRecord(current, config);
            const double count = static_cast<double>(result.pairs.size());
            sumSquaredCounts += count * count;
            for (const auto& pair : result.pairs) {
                requireNear(pair.weight * config.enhancementFactor, 1.0, 1.0e-14,
                    "event-record pairs have one inverse-enhancement weight");
                for (const int index : categoryIndices(pair)) {
                    ++observed[index];
                }
            }
        }
        const double normalization = events * config.enhancementFactor / referenceSamples;
        for (int bin = 0; bin < categories; ++bin) {
            const double expected = normalization * sumWeights[bin];
            const double standardError = std::sqrt(expected +
                normalization * normalization * sumSquaredWeights[bin]);
            requireNear(observed[bin], expected, 5.0 * standardError,
                "event-record pair rate and mass, pT, and polarization distributions");
        }
        const double mean = static_cast<double>(observed[0]) / events;
        const double variance = sumSquaredCounts / events - mean * mean;
        requireNear(variance / mean, 1.0, 0.45, "per-event pair counts have Poisson variance");
    }
}

void testVirtualPhotonMasslessLimitMatchesRealPhotonDensity() {
    const lowmc::LowCurrent current = dielectronTestCurrent();
    const double qT = 0.1;
    const double rapidity = 0.4;
    const double phi = 1.3;
    const lowmc::FourVector real =
        lowmc::photonMomentumFromKTEtaPhi(qT, rapidity, phi);
    const lowmc::FourVector almostReal =
        lowmc::virtualPhotonMomentumFromMassQTRapidityPhi(
            1.0e-7, qT, rapidity, phi);
    const double realDensity = lowmc::lowPhotonDensity(current, real);
    requireNear(
        lowmc::lowVirtualPhotonDensity(current, almostReal),
        realDensity,
        2.0e-11 * realDensity,
        "virtual Low density should approach the real-photon density as M approaches zero");
}

void testLichardEq2_8MasslessLimitMatchesLeadingIntensity() {
    const lowmc::LowCurrent current = dielectronTestCurrent();
    const lowmc::FourVector almostReal =
        lowmc::virtualPhotonMomentumFromMassQTRapidityPhi(
            1.0e-7, 0.1, 0.4, 1.3);
    const double leading = current.intensity(
        almostReal, lowmc::VirtualCurrentModel::LeadingLow);
    const double lichard = current.intensity(
        almostReal, lowmc::VirtualCurrentModel::LichardEq2_8);
    requireNear(
        lichard,
        leading,
        2.0e-11 * leading,
        "Lichard Eq. 2.8 intensity should approach leading Low as M approaches zero");
}

void testWeightedDielectronGeneratorIsReproducible() {
    const std::vector<lowmc::ChargedParticle> particles =
        dielectronTestCurrent().particles();
    const lowmc::WeightedDielectronGeneratorConfig config{
        testDielectronPhaseSpace(), 12, 98765, 2};
    const lowmc::WeightedDielectronGenerationResult first =
        lowmc::generateWeightedDielectrons(particles, config);
    const lowmc::WeightedDielectronGenerationResult second =
        lowmc::generateWeightedDielectrons(particles, config);
    require(first.samples.size() == 24, "dielectron oversampling should increase sample count");
    require(first.samples.size() == second.samples.size(),
        "repeated dielectron generation should preserve sample count");
    for (std::size_t index = 0; index < first.samples.size(); ++index) {
        requireNear(first.samples[index].dielectron.weight,
            second.samples[index].dielectron.weight, 0.0,
            "dielectron generation should be reproducible for a fixed seed");
        requireNear(first.samples[index].dielectron.electron.E,
            second.samples[index].dielectron.electron.E, 0.0,
            "dielectron decay should be reproducible for a fixed seed");
    }
    require(first.chargeConservation.conserved,
        "dielectron generator should report charge conservation");
    require(first.weightSummary.count == first.samples.size(),
        "dielectron weight summary should include every generated pair");
}

void testWeightedDielectronGeneratorSelectsLichardCurrent() {
    const std::vector<lowmc::ChargedParticle> particles =
        dielectronTestCurrent().particles();
    lowmc::WeightedDielectronGeneratorConfig leadingConfig;
    leadingConfig.phaseSpace = testDielectronPhaseSpace();
    leadingConfig.samples = 1;
    leadingConfig.seed = 24680;
    lowmc::WeightedDielectronGeneratorConfig lichardConfig = leadingConfig;
    lichardConfig.virtualCurrentModel =
        lowmc::VirtualCurrentModel::LichardEq2_8;

    const lowmc::WeightedDielectronGenerationResult leadingResult =
        lowmc::generateWeightedDielectrons(particles, leadingConfig);
    const lowmc::WeightedDielectronGenerationResult lichardResult =
        lowmc::generateWeightedDielectrons(particles, lichardConfig);
    const lowmc::WeightedDielectronSample& leading = leadingResult.samples.front();
    const lowmc::WeightedDielectronSample& lichard = lichardResult.samples.front();
    requireNear(leading.mass, lichard.mass, 0.0,
        "virtual-current selection should not change sampled mass");
    requireNear(leading.qT, lichard.qT, 0.0,
        "virtual-current selection should not change sampled qT");
    require(std::abs(leading.productionDensity - lichard.productionDensity) >
            1.0e-12 * leading.productionDensity,
        "Lichard current option should change the finite-mass production density");
}

void makeDielectronBelowThreshold() {
    lowmc::DielectronPhaseSpace phaseSpace = testDielectronPhaseSpace();
    phaseSpace.massMin = lowmc::ElectronMassGeV;
    static_cast<void>(lowmc::makeWeightedDielectronSample(
        dielectronTestCurrent(), phaseSpace, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5));
}

void testDielectronRejectsInvalidPhaseSpace() {
    requireThrowsInvalidArgument(
        makeDielectronBelowThreshold,
        "dielectron generation should reject masses below pair threshold");
}

}  // namespace

int main() {
    testChargeNeutralTwoParticleCurrentIsTransverse();
    testFiniteMassCollinearRegularization();
    testCurrentSquaredMatchesPairSum();
    testRandomMultiparticleCurrentMatchesPairSum();
    testHaissinskiWeightedPhotonsAndYields();
    testBoostedDipoleDoublePrecisionAgainstLongDoubleReference();
    testBackToBackDipoleAngleIntegral();
    testIncomingOutgoingScatteringAngleIntegral();
    testAnalyticLowDenominatorAndFactorization();
    testAnalyticLowGlobalAndCellBoundsCoverDensePoints();
    testAnalyticLowWeightBoundIncludesProposalNormalization();
    testAnalyticLowBoundReportsMasslessFallback();
    testAnalyticLowPeakUsesTrueRapidity();
    testLowPhotonDensityUsesLowNormalization();
    testLowPhotonDensityDefaultAlphaIsPositive();
    testWeightedPhotonSampleUsesProposalDensityConvention();
    testLogUniformKTSamplingEndpoints();
    testLogUniformKTDensityFormulas();
    testLogUniformKTRejectsInvalidInputs();
    testUniformEtaPhiSamplingEndpoints();
    testUniformEtaPhiDensityFormula();
    testUniformEtaPhiRejectsInvalidInputs();
    testPhotonMomentumFromKTEtaPhiIsLightlikeAndHasRequestedKT();
    testFixedKTUniformEtaPhiWeightedSampleUsesSliceProposalDensity();
    testFixedKTUniformEtaPhiWeightedSampleRejectsInvalidInputs();
    testAdaptiveEtaPhiProposalSamplesLocalParticlePatch();
    testFixedKTAdaptiveEtaPhiWeightedSampleUsesAdaptiveDensity();
    testSmoothEtaPhiProposalSamplesLocalKernel();
    testFixedKTSmoothEtaPhiWeightedSampleUsesSmoothDensity();
    testLegCenteredEtaPhiDensityIsNormalizedOnSphere();
    testLegCenteredEtaPhiSampleUsesFiniteMassKernel();
    testFixedKTLegCenteredWeightedSampleUsesExactTargetDensity();
    testGridAdaptiveEtaPhiProposalBuildsRefinedCells();
    testGridAdaptiveEtaPhiSampleUsesPositiveDensity();
    testGridAdaptiveVarianceRefinementScoreBuildsProposal();
    testFixedKTGridAdaptiveEtaPhiWeightedSampleUsesGridDensity();
    testMinimalWeightedPhotonSampleUsesFullProposalDensity();
    testGridAdaptiveWeightedPhotonSampleUsesFullProposalDensity();
    testMinimalWeightedPhotonSampleRejectsInvalidInputs();
    testWeightSummaryComputesBasicDiagnostics();
    testWeightSummaryHandlesEmptyAndZeroWeights();
    testWeightSummaryRejectsInvalidWeights();
    testWeightSummaryCanSummarizePhotonsAndWeightedSamples();
    testEventYieldEstimateIsPositiveAndDeterministic();
    testEventYieldEstimateUsesLogKTMeasure();
    testEventYieldEstimateRejectsInvalidInputs();
    testAdaptiveEventYieldEstimateIsPositiveAndReportsCells();
    testFactorizedAdaptiveEventYieldMatchesAdaptiveReference();
    testAdaptiveEventYieldRejectsInvalidInputs();
    testPhotonEnergyWindow();
    testPhotonMultiplicityUsesPoissonMeanAndOversamplingWeight();
    testPhotonMultiplicityRejectsInvalidInputs();
    testParticleSelectionConfigDefaultsMatchAdapterContract();
    testParticleSelectionConfigCanToggleOptions();
    testAdapterSelectionDiagnosticSummarizesSelectedParticles();
    testAdapterParticleSelectionUsesPDGChargeAndDefaultPolicy();
    testAdapterParticleSelectionCanDisableIncomingBeams();
    testAdapterParticleSelectionCanIncludeUnstableIntermediates();
    testAdapterParticleSelectionRejectsAmbiguousRecords();
    testPDGChargeLookupHandlesElementaryParticles();
    testPDGChargeLookupHandlesOrdinaryMesons();
    testPDGChargeLookupHandlesOrdinaryBaryons();
    testPDGChargeLookupHandlesIonsAndUnknownIds();
    testWeightedEventGeneratorIsReproducible();
    testWeightedEventGeneratorChangesWithSeed();
    testWeightedEventGeneratorReportsDiagnostics();
    testWeightedEventGeneratorAppliesOversamplingFactor();
    testWeightedEventGeneratorRejectsInvalidInputs();
    testShapeUnweightingReturnsDiagnosticsAndUnitWeightCandidates();
    testShapeUnweightingAnalyticBoundAuditIsNonMutatingAndSafe();
    testShapeUnweightingTrueRapidityCentersAreDiagnosticOnly();
    testShapeUnweightingTargetedBaseProbesFullProbeChargedCells();
    testShapeUnweightingReducedVsFullProbeAuditReportsUnderBoundedCells();
    testShapeUnweightingCompensatesOnlyReducedBaseProbeCells();
    testShapeUnweightingEvidenceTargetedBaseProbesFullProbeSuspectCells();
    testShapeUnweightingEvidenceTargetedNeighborsExpandFullProbeCells();
    testShapeUnweightingIndexMatchesLinearReference();
    testShapeUnweightingBoostedCellPolicyPromotesCells();
    testShapeUnweightingStrictFailureClearsCandidates();
    testShapeUnweightingDiagnosticFailureKeepsCandidates();
    testShapeUnweightingRejectsInvalidInputs();
    testWeightedPhotonSampleRejectsInvalidInputs();
    testNonConservingChargeSelectionIsReported();
    testValidPhotonPhaseSpaceIsAccepted();
    testInvalidPhotonPhaseSpacesAreRejected();
    testVirtualPhotonKinematicsAndWardIdentity();
    testLichardEq2_8CurrentAndWardIdentity();
    testLichardEq2_8RejectsPole();
    testKrollWadaThresholdAndNormalization();
    testBalekDifferentialAndProjectionFormulas();
    testWeightedDielectronConservesFourMomentumAndMassShells();
    testUniformMassSquaredQT2ProposalIncludesZeroQT();
    testDielectronDecayAngularWeightIsNormalized();
    testDielectronDecayAngularWeightMatchesCovariantContraction();
    testDielectronEventRecordRateAndShapes();
    testVirtualPhotonMasslessLimitMatchesRealPhotonDensity();
    testLichardEq2_8MasslessLimitMatchesLeadingIntensity();
    testWeightedDielectronGeneratorIsReproducible();
    testWeightedDielectronGeneratorSelectsLichardCurrent();
    testDielectronRejectsInvalidPhaseSpace();

    std::cout << "All LowMC core tests passed\n";
    return EXIT_SUCCESS;
}
