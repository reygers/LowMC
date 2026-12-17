#include "validateInput.h"
#include "configuration.h"
#include "lowmc/AdapterSupport.h"
#include "lowmc/Dielectron.h"
#include "lowmc/WeightedEventGenerator.h"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace py = pybind11;

namespace {

using FourComponents = std::array<double, 4>;
using Bounds = std::array<double, 2>;
using PythiaCandidate = std::tuple<FourComponents, int, int, bool>;

FourComponents components(const lowmc::FourVector& p) {
    return {p.E, p.px, p.py, p.pz};
}

using lowmc::bindings::validateInput;

std::vector<lowmc::ChargedParticle> selectPythiaParticles(
    const std::vector<PythiaCandidate>& rows) {
    std::vector<lowmc::AdapterParticleCandidate> candidates;
    candidates.reserve(rows.size());
    for (const auto& [p, id, index, incoming] : rows) {
        candidates.push_back({
            {p[0], p[1], p[2], p[3]}, id, incoming, !incoming, false,
            "PYTHIA particle " + std::to_string(index) + " (PDG ID " + std::to_string(id) + ")",
        });
    }
    auto selection = lowmc::selectAdapterParticles(candidates);
    if (!selection.diagnostic.rejectedChargedCandidates.empty()) {
        throw std::invalid_argument(
            "LowMC could not select " + selection.diagnostic.rejectedChargedCandidates.front().sourceLabel);
    }
    return selection.selectedParticles;
}

py::dict samplePhotons(
    const std::vector<lowmc::ChargedParticle>& particles,
    Bounds kt, Bounds eta, int samples, std::uint64_t seed, Bounds phi,
    const std::string& model, int oversamplingFactor,
    const lowmc::GridAdaptiveEtaPhiProposalConfig& grid) {
    lowmc::WeightedEventGeneratorConfig config;
    config.realPhotonModel = lowmc::bindings::photonModel(model);
    config.oversamplingFactor = oversamplingFactor;
    config.gridConfig = grid;
    validateInput(
        particles, samples, config.realPhotonModel == lowmc::RealPhotonIntensityModel::CovariantLow);
    config.phaseSpace = {kt[0], kt[1], eta[0], eta[1], phi[0], phi[1]};
    config.samples = samples;
    config.seed = seed;
    const auto generated = [&] {
        py::gil_scoped_release release;
        return lowmc::generateWeightedPhotons(particles, config);
    }();

    const auto count = static_cast<py::ssize_t>(generated.photons.size());
    py::array_t<double> photons({count, py::ssize_t{4}});
    py::array_t<double> weights(count);
    auto photonRows = photons.mutable_unchecked<2>();
    auto weightRows = weights.mutable_unchecked<1>();
    for (py::ssize_t index = 0; index < count; ++index) {
        const auto& photon = generated.photons[index];
        const auto p = components(photon.momentum);
        for (py::ssize_t component = 0; component < 4; ++component) {
            photonRows(index, component) = p[component];
        }
        weightRows(index) = photon.weight / samples;
    }
    return py::dict(
        py::arg("photons") = photons,
        py::arg("weights") = weights,
        py::arg("net_charge") = generated.chargeConservation.netCharge,
        py::arg("charge_conserved") = generated.chargeConservation.conserved);
}

py::dict sampleDielectrons(
    const std::vector<lowmc::ChargedParticle>& particles,
    Bounds mass, Bounds qt, Bounds rapidity, int samples, std::uint64_t seed,
    const std::string& current, Bounds phi, int oversamplingFactor,
    const std::string& proposal) {
    validateInput(particles, samples);
    lowmc::WeightedDielectronGeneratorConfig config;
    config.phaseSpace = {mass[0], mass[1], qt[0], qt[1], rapidity[0], rapidity[1], phi[0], phi[1]};
    config.samples = samples;
    config.seed = seed;
    config.oversamplingFactor = oversamplingFactor;
    config.virtualCurrentModel = lowmc::bindings::virtualModel(current);
    config.kinematicProposal = lowmc::bindings::dielectronProposal(proposal, qt[0]);
    const auto generated = [&] {
        py::gil_scoped_release release;
        return lowmc::generateWeightedDielectrons(particles, config);
    }();

    const auto count = static_cast<py::ssize_t>(generated.samples.size());
    py::array_t<double> electrons({count, py::ssize_t{4}});
    py::array_t<double> positrons({count, py::ssize_t{4}});
    py::array_t<double> weights(count);
    auto electronRows = electrons.mutable_unchecked<2>();
    auto positronRows = positrons.mutable_unchecked<2>();
    auto weightRows = weights.mutable_unchecked<1>();
    for (py::ssize_t index = 0; index < count; ++index) {
        const auto& pair = generated.samples[index].dielectron;
        const auto electron = components(pair.electron);
        const auto positron = components(pair.positron);
        for (py::ssize_t component = 0; component < 4; ++component) {
            electronRows(index, component) = electron[component];
            positronRows(index, component) = positron[component];
        }
        weightRows(index) = pair.weight / samples;
    }
    return py::dict(py::arg("electrons") = electrons, py::arg("positrons") = positrons,
                    py::arg("weights") = weights);
}

py::dict integratePhotonYield(
    const std::vector<lowmc::ChargedParticle>& particles,
    Bounds kt, Bounds eta, Bounds phi, const std::string& model,
    const std::string& method, int logKTBins, int etaSubBins, int phiSubBins,
    const lowmc::GridAdaptiveEtaPhiProposalConfig& grid,
    const std::optional<Bounds>& energyWindow) {
    const auto intensityModel = lowmc::bindings::photonModel(model);
    validateInput(particles, 1, intensityModel == lowmc::RealPhotonIntensityModel::CovariantLow);
    const lowmc::LowCurrent current(particles, intensityModel);
    const lowmc::PhotonPhaseSpace phaseSpace{kt[0], kt[1], eta[0], eta[1], phi[0], phi[1]};
    lowmc::AdaptiveEventYieldIntegrationConfig config;
    config.gridConfig = grid;
    config.logKTBins = logKTBins;
    config.etaSubBins = etaSubBins;
    config.phiSubBins = phiSubBins;
    config.energyWindow = energyWindow;
    const auto estimate = [&] {
        py::gil_scoped_release release;
        return lowmc::bindings::integratePhotonYield(current, phaseSpace, config, method);
    }();
    const auto charge = current.chargeConservation();
    return py::dict(
        py::arg("lambda_L") = estimate.lambdaEvent,
        py::arg("lambda_L_minus_1") = estimate.coarseLambdaEvent,
        py::arg("delta_L") = estimate.relativeDifference,
        py::arg("absolute_difference") = estimate.absoluteDifference,
        py::arg("status") = estimate.status,
        py::arg("method") = estimate.method,
        py::arg("evaluations") = estimate.evaluations,
        py::arg("grid_cells") = estimate.gridCells,
        py::arg("log_kt_bins") = estimate.logKTBins,
        py::arg("net_charge") = charge.netCharge,
        py::arg("charge_conserved") = charge.conserved);
}

}  // namespace

PYBIND11_MODULE(_core, module) {
    py::class_<lowmc::ChargedParticle>(module, "ChargedParticle")
        .def(py::init([](FourComponents p, double charge, bool incoming) {
            return lowmc::ChargedParticle{
                {p[0], p[1], p[2], p[3]}, charge,
                incoming ? lowmc::InOutSign::Incoming : lowmc::InOutSign::Outgoing,
            };
        }), py::arg("momentum"), py::arg("charge"), py::kw_only(), py::arg("incoming") = false)
        .def_property_readonly("momentum", [](const lowmc::ChargedParticle& particle) {
            return components(particle.momentum);
        })
        .def_readonly("charge", &lowmc::ChargedParticle::charge)
        .def_property_readonly("incoming", [](const lowmc::ChargedParticle& particle) {
            return particle.inOutSign == lowmc::InOutSign::Incoming;
        });

    const auto grid = lowmc::tunedMassGridAdaptiveEtaPhiConfig();
    py::class_<lowmc::GridAdaptiveEtaPhiProposalConfig>(module, "GridConfig")
        .def(py::init([](int etaBins, int phiBins, int levels, double refineFraction,
                        double uniformFraction, const std::string& score, int varianceProbeBins) {
            lowmc::GridAdaptiveEtaPhiProposalConfig config{
                etaBins, phiBins, levels, refineFraction, uniformFraction,
                lowmc::bindings::refinementScore(score), varianceProbeBins};
            lowmc::validateGridAdaptiveEtaPhiProposalConfig(config);
            return config;
        }), py::kw_only(), py::arg("eta_bins") = grid.etaBins,
            py::arg("phi_bins") = grid.phiBins, py::arg("refinement_levels") = grid.refinementLevels,
            py::arg("refine_fraction") = grid.refineFraction,
            py::arg("uniform_fraction") = grid.uniformFraction,
            py::arg("refinement_score") = "target-mass",
            py::arg("variance_probe_bins") = grid.varianceProbeBins)
        .def_readonly("eta_bins", &lowmc::GridAdaptiveEtaPhiProposalConfig::etaBins)
        .def_readonly("phi_bins", &lowmc::GridAdaptiveEtaPhiProposalConfig::phiBins)
        .def_readonly("refinement_levels", &lowmc::GridAdaptiveEtaPhiProposalConfig::refinementLevels)
        .def_readonly("refine_fraction", &lowmc::GridAdaptiveEtaPhiProposalConfig::refineFraction)
        .def_readonly("uniform_fraction", &lowmc::GridAdaptiveEtaPhiProposalConfig::uniformFraction)
        .def_property_readonly("refinement_score", [](const lowmc::GridAdaptiveEtaPhiProposalConfig& config) {
            return config.refinementScore == lowmc::GridAdaptiveRefinementScore::Variance
                ? "variance" : "target-mass";
        })
        .def_readonly("variance_probe_bins", &lowmc::GridAdaptiveEtaPhiProposalConfig::varianceProbeBins);

    const Bounds fullAzimuth{0.0, 2.0 * std::acos(-1.0)};
    module.def("_select_pythia_particles", &selectPythiaParticles);
    module.def("sample_photons", &samplePhotons,
        py::arg("particles"), py::kw_only(), py::arg("kt"), py::arg("eta"),
        py::arg("samples"), py::arg("seed"), py::arg("phi") = fullAzimuth,
        py::arg("model") = "covariant-low", py::arg("oversampling_factor") = 1,
        py::arg("grid") = grid,
        "Sample one event. Return (E, px, py, pz) arrays in GeV and per-event histogram weights.");
    module.def("sample_dielectrons", &sampleDielectrons,
        py::arg("particles"), py::kw_only(), py::arg("mass"), py::arg("qt"), py::arg("rapidity"),
        py::arg("samples"), py::arg("seed"), py::arg("current") = "leading-low",
        py::arg("phi") = fullAzimuth, py::arg("oversampling_factor") = 1,
        py::arg("proposal") = "auto",
        "Sample one event. Return daughter four-vectors in GeV and one histogram weight per pair.");
    const lowmc::AdaptiveEventYieldIntegrationConfig defaults;
    module.def("integrate_photon_yield", &integratePhotonYield,
        py::arg("particles"), py::kw_only(), py::arg("kt"), py::arg("eta"),
        py::arg("phi") = fullAzimuth, py::arg("model") = "covariant-low",
        py::arg("method") = "factorized", py::arg("log_kt_bins") = defaults.logKTBins,
        py::arg("eta_sub_bins") = defaults.etaSubBins, py::arg("phi_sub_bins") = defaults.phiSubBins,
        py::arg("grid") = grid, py::arg("energy") = py::none(),
        "Integrate the real-photon yield and return the fine/coarse estimates and diagnostics.");

}
