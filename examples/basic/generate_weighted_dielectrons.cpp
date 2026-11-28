#include "lowmc/LowMC.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

int main() {
    const double pionMass = 0.13957039;
    const double momentum = 10.0;
    const double energy = std::sqrt(momentum * momentum + pionMass * pionMass);
    const std::vector<lowmc::ChargedParticle> selectedParticles = {
        {lowmc::FourVector{energy, 0.0, momentum, 0.0},
         +1.0,
         lowmc::InOutSign::Outgoing},
        {lowmc::FourVector{energy, 0.0, -momentum, 0.0},
         -1.0,
         lowmc::InOutSign::Outgoing},
    };

    const lowmc::WeightedDielectronGeneratorConfig config{
        lowmc::DielectronPhaseSpace{
            0.002,                    // M_min [GeV]
            0.3,                      // M_max [GeV]
            0.002,                    // qT_min [GeV]
            0.2,                      // qT_max [GeV]
            -1.0,                     // y_min
            1.0,                      // y_max
            0.0,                      // phi_min
            2.0 * std::acos(-1.0),    // phi_max
        },
        1000,
        12345,
        1,
    };

    const lowmc::WeightedDielectronGenerationResult result =
        lowmc::generateWeightedDielectrons(selectedParticles, config);

    std::cout << "Example: generate weighted soft dielectrons\n";
    std::cout << "selected_particles=" << selectedParticles.size() << '\n';
    std::cout << "weighted_dielectrons=" << result.samples.size() << '\n';
    std::cout << std::setprecision(17)
              << "event_yield_estimate=" << result.weightSummary.sumWeight / config.samples << '\n';

    if (!result.samples.empty()) {
        const lowmc::WeightedDielectronSample& sample = result.samples.front();
        const auto& electron = sample.dielectron.electron;
        const auto& positron = sample.dielectron.positron;
        std::cout << "first_electron=" << electron.E << ' ' << electron.px << ' '
                  << electron.py << ' ' << electron.pz << '\n';
        std::cout << "first_positron=" << positron.E << ' ' << positron.px << ' '
                  << positron.py << ' ' << positron.pz << '\n';
        std::cout << "first_pair_weight=" << sample.dielectron.weight / config.samples << '\n';
    }

    return 0;
}
