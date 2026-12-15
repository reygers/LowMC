#include "lowmc/hepmc3/HepMC3Adapter.h"

#include <HepMC3/GenEvent.h>
#include <HepMC3/ReaderAscii.h>
#include <HepMC3/WriterAscii.h>

#include <charconv>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace {

namespace fs = std::filesystem;

struct Counts {
    std::size_t events = 0;
    std::size_t pairs = 0;
    std::uint64_t proposals = 0;
};

void usage(std::ostream& out) {
    out << "Usage: lowmc_hepmc3_dielectron_afterburner <input.hepmc3> <output.hepmc3>\n"
        << "       --mass MIN MAX --qt MIN MAX --rapidity MIN MAX [options]\n"
        << "Mass and pair pT are in GeV. Azimuth covers the full circle.\n"
        << "Writes tagged prompt dielectrons with no recoil.\n"
        << "  --current leading-low|lichard     Default: leading-low\n"
        << "  --enhancement-factor F            Default: 1 (physical rate)\n"
        << "  --seed N                         Default: 12345\n"
        << "  --max-proposals N                Per-event budget (default: 1000000)\n";
}

double parseBound(const std::string& value) {
    std::size_t end = 0;
    const double number = std::stod(value, &end);
    if (end != value.size() || !std::isfinite(number)) {
        throw std::invalid_argument("expected a finite number: " + value);
    }
    return number;
}

template<class Integer>
Integer parseInteger(const std::string& value) {
    Integer number{};
    const auto end = value.data() + value.size();
    const auto parsed = std::from_chars(value.data(), end, number);
    if (parsed.ec != std::errc{} || parsed.ptr != end) {
        throw std::invalid_argument("expected an integer: " + value);
    }
    return number;
}

lowmc::DielectronEventRecordConfig parseConfig(int argc, char** argv) {
    lowmc::DielectronEventRecordConfig config;
    auto& space = config.phaseSpace;
    space.phiMax = 2.0 * std::acos(-1.0);
    for (int index = 3; index < argc;) {
        const std::string option = argv[index++];
        auto next = [&]() -> std::string {
            if (index == argc) {
                throw std::invalid_argument("missing value for " + option);
            }
            return argv[index++];
        };
        if (option == "--mass") {
            space.massMin = parseBound(next());
            space.massMax = parseBound(next());
        } else if (option == "--qt") {
            space.qTMin = parseBound(next());
            space.qTMax = parseBound(next());
        } else if (option == "--rapidity") {
            space.rapidityMin = parseBound(next());
            space.rapidityMax = parseBound(next());
        } else if (option == "--current") {
            const auto model = next();
            if (model == "lichard") {
                config.virtualCurrentModel = lowmc::VirtualCurrentModel::LichardEq2_8;
            } else if (model == "leading-low") {
                config.virtualCurrentModel = lowmc::VirtualCurrentModel::LeadingLow;
            } else {
                throw std::invalid_argument("unknown virtual current: " + model);
            }
        } else if (option == "--seed") {
            config.seed = parseInteger<std::uint64_t>(next());
        } else if (option == "--max-proposals") {
            config.maxProposals = parseInteger<int>(next());
        } else if (option == "--enhancement-factor") {
            config.enhancementFactor = parseBound(next());
        } else {
            throw std::invalid_argument("unknown option: " + option);
        }
    }
    if (!lowmc::validateDielectronPhaseSpace(space).valid()) {
        throw std::invalid_argument("supply valid --mass, --qt, and --rapidity windows");
    }
    if (config.enhancementFactor < 1.0 || config.maxProposals <= 0) {
        throw std::invalid_argument("enhancement must be at least one and proposal budget positive");
    }
    return config;
}

Counts processEvents(
    const fs::path& inputPath,
    const fs::path& temporaryPath,
    lowmc::DielectronEventRecordConfig config) {
    std::ifstream input(inputPath);
    if (!input) {
        throw std::runtime_error("could not open input HepMC3 file");
    }
    HepMC3::ReaderAscii reader(input);
    HepMC3::WriterAscii writer(temporaryPath.string());
    if (writer.failed()) {
        throw std::runtime_error("could not open temporary HepMC3 output");
    }
    writer.set_precision(17);

    Counts counts;
    while (!reader.failed()) {
        HepMC3::GenEvent event;
        if (!reader.read_event(event) || input.bad() || (input.fail() && !input.eof())) {
            throw std::runtime_error("could not read HepMC3 event " +
                std::to_string(counts.events + 1));
        }
        if (input.eof() && event.particles().empty() && event.vertices().empty()) {
            break;
        }
        try {
            auto selection = lowmc::hepmc3::selectChargedParticles(event);
            if (selection.diagnostic.rejectedChargedCount() != 0) {
                throw std::runtime_error("HepMC3 selection rejected " +
                    selection.diagnostic.rejectedChargedCandidates.front().sourceLabel);
            }
            const auto sample = lowmc::sampleDielectronEventRecord(
                lowmc::LowCurrent(std::move(selection.selectedParticles)), config);
            lowmc::hepmc3::appendLowDielectrons(event, sample);
            counts.pairs += sample.pairs.size();
            counts.proposals += sample.proposals;
        } catch (const std::exception& error) {
            throw std::runtime_error(
                "HepMC3 event " + std::to_string(counts.events + 1) + ": " + error.what());
        }
        writer.write_event(event);
        if (writer.failed()) {
            throw std::runtime_error("could not write HepMC3 output");
        }
        ++counts.events;
        ++config.seed;
    }
    if (counts.events == 0) {
        throw std::runtime_error("input contains no HepMC3 events");
    }
    writer.close();
    if (writer.failed()) {
        throw std::runtime_error("could not close HepMC3 output");
    }
    return counts;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        usage(std::cout);
        return EXIT_SUCCESS;
    }
    if (argc < 3) {
        usage(std::cerr);
        return EXIT_FAILURE;
    }

    const fs::path input = argv[1];
    const fs::path output = argv[2];
    const fs::path temporaryDirectory = output.string() + ".lowmc-tmp";
    const fs::path temporaryOutput = temporaryDirectory / "output.hepmc3";
    bool ownsTemporaryDirectory = false;
    try {
        const auto config = parseConfig(argc, argv);
        if (fs::exists(output) && fs::equivalent(input, output)) {
            throw std::invalid_argument("input and output must be different files");
        }
        ownsTemporaryDirectory = fs::create_directory(temporaryDirectory);
        if (!ownsTemporaryDirectory) {
            throw std::runtime_error("temporary output directory already exists");
        }
        const auto counts = processEvents(input, temporaryOutput, config);
        fs::rename(temporaryOutput, output);
        fs::remove(temporaryDirectory);
        std::cout << "events=" << counts.events << " pairs=" << counts.pairs
                  << " proposals=" << counts.proposals << '\n';
        return EXIT_SUCCESS;
    } catch (const std::exception& error) {
        if (ownsTemporaryDirectory) {
            std::error_code ignored;
            fs::remove(temporaryOutput, ignored);
            fs::remove(temporaryDirectory, ignored);
        }
        std::cerr << "FAILED: " << error.what() << '\n';
        return EXIT_FAILURE;
    }
}
