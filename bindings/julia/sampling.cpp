#include "bridge.h"
#include "../validateInput.h"
#include "lowmc/Dielectron.h"
#include "lowmc/WeightedEventGenerator.h"

namespace {

using lowmc::julia::Particle;
using lowmc::julia::withErrorBuffer;
using lowmc::julia::writeMomentum;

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

}  // namespace

extern "C" int lowmc_julia_sample_photons(
    const Particle* input, std::size_t count, const double* bounds,
    int samples, std::uint64_t seed, int haissinski, double* photons, double* weights,
    double* netCharge, int* chargeConserved, char* error, std::size_t capacity) noexcept {
    return withErrorBuffer(error, capacity, [&] {
        const auto particles = unpack(input, count);
        lowmc::bindings::validateInput(particles, samples, !haissinski);
        lowmc::WeightedEventGeneratorConfig config;
        config.phaseSpace = {bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]};
        config.samples = samples;
        config.seed = seed;
        if (haissinski) {
            config.realPhotonModel = lowmc::RealPhotonIntensityModel::HaissinskiTransverse;
        }

        const auto result = lowmc::generateWeightedPhotons(particles, config);
        for (std::size_t i = 0; i < result.photons.size(); ++i) {
            writeMomentum(photons + 4 * i, result.photons[i].momentum);
            weights[i] = result.photons[i].weight / samples;
        }
        *netCharge = result.chargeConservation.netCharge;
        *chargeConserved = result.chargeConservation.conserved;
    });
}

extern "C" int lowmc_julia_sample_dielectrons(
    const Particle* input, std::size_t count, const double* bounds,
    int samples, std::uint64_t seed, int lichard, double* electrons, double* positrons,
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
        if (lichard) {
            config.virtualCurrentModel = lowmc::VirtualCurrentModel::LichardEq2_8;
        }
        if (config.phaseSpace.qTMin == 0.0) {
            config.kinematicProposal = lowmc::DielectronKinematicProposal::UniformMassSquaredQT2;
        }

        const auto result = lowmc::generateWeightedDielectrons(particles, config);
        for (std::size_t i = 0; i < result.samples.size(); ++i) {
            const auto& pair = result.samples[i].dielectron;
            writeMomentum(electrons + 4 * i, pair.electron);
            writeMomentum(positrons + 4 * i, pair.positron);
            weights[i] = pair.weight / samples;
        }
    });
}
