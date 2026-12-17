#include "lowmc/EventYield.h"

#include <cmath>
#include <iomanip>
#include <iostream>

int main() {
    const double momentum = 10.0;
    const double energy = std::hypot(0.13957039, momentum);
    const std::vector<lowmc::ChargedParticle> legs{
        {{energy, 0.0, momentum, 0.0}, +1.0, lowmc::InOutSign::Outgoing},
        {{energy, 0.0, -momentum, 0.0}, -1.0, lowmc::InOutSign::Outgoing},
    };
    const lowmc::PhotonPhaseSpace window{0.002, 0.2, -5.0, 5.0, 0.0, 2.0 * std::acos(-1.0)};
    lowmc::AdaptiveEventYieldIntegrationConfig config;
    config.gridConfig.refinementLevels = 7;

    const auto print = [](const char* name, const lowmc::EventYieldEstimate& result) {
        std::cout << name << " lambda_L=" << result.lambdaEvent
                  << " lambda_L_minus_1=" << result.coarseLambdaEvent
                  << " delta_L=" << result.relativeDifference
                  << " status=" << result.status << '\n';
    };
    std::cout << std::setprecision(17);
    print("factorized", lowmc::estimateFactorizedAdaptiveEventYield(legs, window, config));
    config.energyWindow = std::array<double, 2>{0.02, 0.1};
    config.logKTBins = 16;
    print("energy_window", lowmc::estimateAdaptiveEventYield(legs, window, config));
}
