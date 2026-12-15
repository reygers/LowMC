#include "bridge.h"
#include "lowmc/pythia8/Pythia8Adapter.h"

#include <Pythia8/Pythia.h>

#include <memory>
#include <sstream>
#include <stdexcept>

namespace {

using lowmc::julia::Particle;
using lowmc::julia::withErrorBuffer;
using lowmc::julia::writeMomentum;

struct Generator {
    Pythia8::Pythia pythia{LOWMC_PYTHIA8_XMLDOC, false};
    std::vector<Particle> particles;
};

}  // namespace

extern "C" int lowmc_julia_pythia_open(
    const char* settings, void** handle, char* error, std::size_t capacity) noexcept {
    return withErrorBuffer(error, capacity, [&] {
        auto generator = std::make_unique<Generator>();
        std::istringstream lines(settings);
        for (std::string line; std::getline(lines, line);) {
            if (!line.empty() && !generator->pythia.readString(line)) {
                throw std::runtime_error("invalid PYTHIA setting: " + line);
            }
        }
        if (!generator->pythia.init()) {
            throw std::runtime_error("PYTHIA initialization failed");
        }
        *handle = generator.release();
    });
}

// The returned particle storage belongs to the generator until next or close.
extern "C" int lowmc_julia_pythia_next(
    void* handle, const Particle** particles, std::size_t* count, int* accepted,
    char* error, std::size_t capacity) noexcept {
    return withErrorBuffer(error, capacity, [&] {
        auto& generator = *static_cast<Generator*>(handle);
        *accepted = generator.pythia.next();
        if (!*accepted) {
            return;
        }
        const auto selection = lowmc::pythia8::selectChargedParticles(generator.pythia.event);
        if (!selection.diagnostic.rejectedChargedCandidates.empty()) {
            throw std::runtime_error(
                "LowMC could not select " +
                selection.diagnostic.rejectedChargedCandidates.front().sourceLabel);
        }
        auto& buffer = generator.particles;
        buffer.clear();
        buffer.reserve(selection.selectedParticles.size());
        for (const auto& p : selection.selectedParticles) {
            Particle particle{};
            writeMomentum(particle.momentum, p.momentum);
            particle.charge = p.charge;
            particle.incoming = p.inOutSign == lowmc::InOutSign::Incoming;
            buffer.push_back(particle);
        }
        *particles = buffer.data();
        *count = buffer.size();
    });
}

extern "C" void lowmc_julia_pythia_close(void* handle) noexcept {
    delete static_cast<Generator*>(handle);
}
