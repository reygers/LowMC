#include "../diagnostics/ParticleInput.h"
#include "lowmc/Dielectron.h"
#include "lowmc/EventYield.h"
#include "lowmc/WeightedEventGenerator.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

void momentum(const lowmc::FourVector& p) {
    std::cout << ' ' << p.E << ' ' << p.px << ' ' << p.py << ' ' << p.pz;
}

void reference(const std::string& name, const std::vector<lowmc::ChargedParticle>& legs) {
    for (const auto& leg : legs) {
        std::cout << name << " leg";
        momentum(leg.momentum);
        std::cout << ' ' << leg.charge << ' '
                  << (leg.inOutSign == lowmc::InOutSign::Incoming) << '\n';
    }
    const lowmc::PhotonPhaseSpace bounds{0.002, 0.2, -5., 5., 0.1, 6.1};
    lowmc::AdaptiveEventYieldIntegrationConfig config;
    config.gridConfig.refinementLevels = name == "p1000" ? 9 : 7;
    const auto covariant = lowmc::LowCurrent(legs);
    auto printYield = [&](const char* mode, const lowmc::EventYieldEstimate& result) {
        std::cout << name << ' ' << mode << ' ' << result.lambdaEvent << ' '
                  << result.coarseLambdaEvent << ' ' << result.relativeDifference << ' '
                  << result.absoluteDifference << ' ' << result.evaluations << ' '
                  << result.gridCells << ' ' << result.logKTBins << ' '
                  << (std::string(result.status) == "ok") << '\n';
    };
    printYield("factorized", lowmc::estimateFactorizedAdaptiveEventYield(covariant, bounds, config));
    printYield("defaults", lowmc::estimateFactorizedAdaptiveEventYield(covariant, bounds));
    config.logKTBins = 5;
    config.etaSubBins = 3;
    config.phiSubBins = 2;
    config.gridConfig = {12, 14, 2, 0.2, 0.15, lowmc::GridAdaptiveRefinementScore::Variance, 2};
    const auto haissinski = lowmc::LowCurrent(legs, lowmc::RealPhotonIntensityModel::HaissinskiTransverse);
    printYield("adaptive", lowmc::estimateAdaptiveEventYield(haissinski, bounds, config));
    config.energyWindow = std::array<double, 2>{0.05, 0.17};
    printYield("energy", lowmc::estimateAdaptiveEventYield(haissinski, bounds, config));

    lowmc::WeightedEventGeneratorConfig photons;
    photons.phaseSpace = bounds;
    photons.samples = 12;
    photons.oversamplingFactor = 3;
    photons.seed = 123;
    photons.gridConfig = config.gridConfig;
    for (const auto model : {lowmc::RealPhotonIntensityModel::CovariantLow,
                             lowmc::RealPhotonIntensityModel::HaissinskiTransverse}) {
        photons.realPhotonModel = model;
        const auto generated = lowmc::generateWeightedPhotons(legs, photons);
        for (const auto& photon : generated.photons) {
            std::cout << name << (model == lowmc::RealPhotonIntensityModel::CovariantLow
                                  ? " photons" : " haissinski");
            momentum(photon.momentum);
            std::cout << ' ' << photon.weight / photons.samples << '\n';
        }
    }

    lowmc::WeightedDielectronGeneratorConfig pairs;
    pairs.phaseSpace = {0.02, 0.2, 0.01, 0.2, -1., 1., 0.2, 5.9};
    pairs.samples = 10;
    pairs.oversamplingFactor = 2;
    pairs.seed = 234;
    for (const auto model : {lowmc::VirtualCurrentModel::LeadingLow,
                             lowmc::VirtualCurrentModel::LichardEq2_8}) {
        pairs.virtualCurrentModel = model;
        pairs.kinematicProposal = model == lowmc::VirtualCurrentModel::LeadingLow
            ? lowmc::DielectronKinematicProposal::LogMassLogQT
            : lowmc::DielectronKinematicProposal::UniformMassSquaredQT2;
        const auto generated = lowmc::generateWeightedDielectrons(legs, pairs);
        for (const auto& sample : generated.samples) {
            std::cout << name << (model == lowmc::VirtualCurrentModel::LeadingLow
                                  ? " leading" : " lichard");
            momentum(sample.dielectron.electron);
            momentum(sample.dielectron.positron);
            std::cout << ' ' << sample.dielectron.weight / pairs.samples << '\n';
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        return 2;
    }
    std::cout << std::setprecision(17);
    for (int p : {1, 10, 100, 1000}) {
        const double energy = std::hypot(0.13957039, static_cast<double>(p));
        reference("p" + std::to_string(p), {
            {{energy, 0., static_cast<double>(p), 0.}, +1., lowmc::InOutSign::Outgoing},
            {{energy, 0., -static_cast<double>(p), 0.}, -1., lowmc::InOutSign::Outgoing},
        });
    }
    reference("event4", lowmc_diagnostics::readChargedParticlesFromTextFile(argv[1]));
}
