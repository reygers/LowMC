#include "lowmc/AdapterSupport.h"
#include "lowmc/Dielectron.h"
#include "lowmc/WeightedEventGenerator.h"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <array>
#include <cmath>
#include <cstdint>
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

void validateInput(
    const std::vector<lowmc::ChargedParticle>& particles,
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
        signedCharge += particle.charge * lowmc::signValue(particle.inOutSign);
    }
    if (!std::isfinite(signedCharge) ||
        (requireBalancedCharge && std::abs(signedCharge) > 1.0e-12)) {
        throw std::invalid_argument("incoming and outgoing charges must balance");
    }
}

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
    const std::string& model) {
    lowmc::WeightedEventGeneratorConfig config;
    if (model == "haissinski") {
        config.realPhotonModel = lowmc::RealPhotonIntensityModel::HaissinskiTransverse;
    } else if (model != "covariant-low") {
        throw std::invalid_argument("model must be 'covariant-low' or 'haissinski'");
    }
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
    const std::string& current, Bounds phi) {
    validateInput(particles, samples);
    lowmc::WeightedDielectronGeneratorConfig config;
    config.phaseSpace = {mass[0], mass[1], qt[0], qt[1], rapidity[0], rapidity[1], phi[0], phi[1]};
    config.samples = samples;
    config.seed = seed;
    if (current == "lichard") {
        config.virtualCurrentModel = lowmc::VirtualCurrentModel::LichardEq2_8;
    } else if (current != "leading-low") {
        throw std::invalid_argument("current must be 'leading-low' or 'lichard'");
    }
    if (qt[0] == 0.0) {
        config.kinematicProposal = lowmc::DielectronKinematicProposal::UniformMassSquaredQT2;
    }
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

    const Bounds fullAzimuth{0.0, 2.0 * std::acos(-1.0)};
    module.def("_select_pythia_particles", &selectPythiaParticles);
    module.def("sample_photons", &samplePhotons,
        py::arg("particles"), py::kw_only(), py::arg("kt"), py::arg("eta"),
        py::arg("samples"), py::arg("seed"), py::arg("phi") = fullAzimuth,
        py::arg("model") = "covariant-low",
        "Sample one event. Return (E, px, py, pz) arrays in GeV and per-event histogram weights.");
    module.def("sample_dielectrons", &sampleDielectrons,
        py::arg("particles"), py::kw_only(), py::arg("mass"), py::arg("qt"), py::arg("rapidity"),
        py::arg("samples"), py::arg("seed"), py::arg("current") = "leading-low",
        py::arg("phi") = fullAzimuth,
        "Sample one event. Return daughter four-vectors in GeV and one histogram weight per pair.");
}
