#include "lowmc/LowMC.h"
#include <cmath>
#include <iostream>
#include <vector>

int main() {
  using lowmc::InOutSign;
  const double m = 0.13957039, p = 10.0;
  const double E = std::sqrt(p * p + m * m);
  const std::vector<lowmc::ChargedParticle> legs{
    {{E, 0, p, 0}, +1, InOutSign::Outgoing},
    {{E, 0, -p, 0}, -1, InOutSign::Outgoing}
  };
  lowmc::WeightedEventGeneratorConfig config;
  config.phaseSpace.kTMin = 0.002;  // GeV
  config.phaseSpace.kTMax = 0.2;    // GeV
  config.phaseSpace.etaMin = -5.0;
  config.phaseSpace.etaMax = 5.0;
  config.phaseSpace.phiMin = 0.0;   // rad
  config.phaseSpace.phiMax = 2 * std::acos(-1.0);
  config.samples = 1000;
  config.seed = 12345;

  const auto result =
    lowmc::generateWeightedPhotons(legs, config);
  double sum = 0.0;
  for (const auto& sample : result.samples) {
    sum += sample.photon.weight;
  }
  const double yield = sum / config.samples;
  const auto& summary = result.weightSummary;
  auto print = [](const char* name, auto value) {
    std::cout << name << '=' << value << '\n';
  };
  std::cout << "Example: generate weighted Low "
               "photons\n";
  print("selected_particles", legs.size());
  print("weighted_photons",
        result.samples.size());
  print("mean_weight", summary.meanWeight);
  print("event_yield_estimate", yield);
  print("effective_sample_size",
        summary.effectiveSampleSize);
  print("signed_charge_sum",
        result.chargeConservation.netCharge);

  if (!result.samples.empty()) {
    const auto& sample = result.samples.front();
    const auto& p4 = sample.photon.momentum;
    print("first_photon_E", p4.E);
    print("first_photon_px", p4.px);
    print("first_photon_py", p4.py);
    print("first_photon_pz", p4.pz);
    print("first_photon_kT", sample.kT);
    print("first_photon_eta", sample.eta);
    print("first_photon_phi", sample.phi);
    print("first_photon_weight",
          sample.photon.weight);
  }
}
