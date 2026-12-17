#include "bridge.h"
#include "../validateInput.h"
#include "../configuration.h"
#include "lowmc/WeightedEventGenerator.h"

namespace {

using lowmc::julia::Particle;
using lowmc::julia::withErrorBuffer;
using lowmc::julia::writeMomentum;

// Keep these plain C-compatible structures in sync with LowMC.jl.
struct GridConfig {
    int etaBins;
    int phiBins;
    int refinementLevels;
    double refineFraction;
    double uniformFraction;
    int varianceScore;
    int varianceProbeBins;
};

struct YieldResult {
    double lambda;
    double coarseLambda;
    double delta;
    double absoluteDifference;
    double netCharge;
    int chargeConserved;
    int valid;
    int evaluations;
    int gridCells;
    int logKTBins;
};

lowmc::GridAdaptiveEtaPhiProposalConfig unpackGrid(const GridConfig& grid) {
    return {grid.etaBins, grid.phiBins, grid.refinementLevels, grid.refineFraction,
            grid.uniformFraction, grid.varianceScore
                ? lowmc::GridAdaptiveRefinementScore::Variance
                : lowmc::GridAdaptiveRefinementScore::TargetMass,
            grid.varianceProbeBins};
}

std::vector<lowmc::ChargedParticle> unpack(const Particle* particles, std::size_t count) {
    std::vector<lowmc::ChargedParticle> result;
    result.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        const auto& p = particles[i];
        result.push_back({
            {p.momentum[0], p.momentum[1], p.momentum[2], p.momentum[3]},
            p.charge,
            p.incoming ? lowmc::InOutSign::Incoming : lowmc::InOutSign::Outgoing,
        });
    }
    return result;
}

lowmc::PhotonPhaseSpace photonBounds(const double* bounds) {
    return {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]};
}

}  // namespace

extern "C" int lowmc_julia_sample_photons_configured(
    const Particle* input, std::size_t count, const double* bounds,
    int samples, std::uint64_t seed, const char* model, int oversamplingFactor,
    const GridConfig* grid, double* photons, double* weights,
    double* netCharge, int* chargeConserved, char* error, std::size_t capacity) noexcept {
    return withErrorBuffer(error, capacity, [&] {
        const auto particles = unpack(input, count);
        lowmc::WeightedEventGeneratorConfig config;
        config.realPhotonModel = lowmc::bindings::photonModel(model);
        lowmc::bindings::validateInput(
            particles, samples, config.realPhotonModel == lowmc::RealPhotonIntensityModel::CovariantLow);
        config.phaseSpace = photonBounds(bounds);
        config.samples = samples;
        config.seed = seed;
        config.oversamplingFactor = oversamplingFactor;
        config.gridConfig = unpackGrid(*grid);

        const auto result = lowmc::generateWeightedPhotons(particles, config);
        for (std::size_t i = 0; i < result.photons.size(); ++i) {
            writeMomentum(photons + 4 * i, result.photons[i].momentum);
            weights[i] = result.photons[i].weight / samples;
        }
        *netCharge = result.chargeConservation.netCharge;
        *chargeConserved = result.chargeConservation.conserved;
    });
}

extern "C" int lowmc_julia_sample_dielectrons_configured(
    const Particle* input, std::size_t count, const double* bounds,
    int samples, std::uint64_t seed, const char* current, int oversamplingFactor,
    const char* proposal, double* electrons, double* positrons,
    double* weights, char* error, std::size_t capacity) noexcept {
    return withErrorBuffer(error, capacity, [&] {
        const auto particles = unpack(input, count);
        lowmc::bindings::validateInput(particles, samples);
        lowmc::WeightedDielectronGeneratorConfig config;
        config.phaseSpace = {
            bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5], bounds[6], bounds[7],
        };
        config.samples = samples;
        config.seed = seed;
        config.oversamplingFactor = oversamplingFactor;
        config.virtualCurrentModel = lowmc::bindings::virtualModel(current);
        config.kinematicProposal = lowmc::bindings::dielectronProposal(proposal, bounds[2]);

        const auto result = lowmc::generateWeightedDielectrons(particles, config);
        for (std::size_t i = 0; i < result.samples.size(); ++i) {
            const auto& pair = result.samples[i].dielectron;
            writeMomentum(electrons + 4 * i, pair.electron);
            writeMomentum(positrons + 4 * i, pair.positron);
            weights[i] = pair.weight / samples;
        }
    });
}

extern "C" int lowmc_julia_integrate_photon_yield(
    const Particle* input, std::size_t count, const double* bounds,
    const char* model, const char* method, int logKTBins, int etaSubBins, int phiSubBins,
    const GridConfig* grid, const double* energy, YieldResult* result,
    char* error, std::size_t capacity) noexcept {
    return withErrorBuffer(error, capacity, [&] {
        const auto particles = unpack(input, count);
        const auto intensityModel = lowmc::bindings::photonModel(model);
        lowmc::bindings::validateInput(
            particles, 1, intensityModel == lowmc::RealPhotonIntensityModel::CovariantLow);
        const lowmc::LowCurrent current(particles, intensityModel);
        lowmc::AdaptiveEventYieldIntegrationConfig config;
        config.logKTBins = logKTBins;
        config.etaSubBins = etaSubBins;
        config.phiSubBins = phiSubBins;
        config.gridConfig = unpackGrid(*grid);
        if (energy) {
            config.energyWindow = std::array<double, 2>{energy[0], energy[1]};
        }
        const auto estimate = lowmc::bindings::integratePhotonYield(
            current, photonBounds(bounds), config, method);
        const auto charge = current.chargeConservation();
        *result = {estimate.lambdaEvent, estimate.coarseLambdaEvent,
                   estimate.relativeDifference, estimate.absoluteDifference,
                   charge.netCharge, charge.conserved,
                   std::string(estimate.status) == "ok", estimate.evaluations,
                   estimate.gridCells, estimate.logKTBins};
    });
}
