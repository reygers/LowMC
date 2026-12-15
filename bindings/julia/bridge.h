#pragma once

#include "lowmc/ChargedParticle.h"

#include <cstddef>
#include <cstdio>
#include <exception>
#include <utility>

namespace lowmc::julia {

// Keep this layout in sync with ChargedParticle in LowMC.jl.
struct Particle {
    double momentum[4];
    double charge;
    int incoming;
};

inline void writeMomentum(double* out, const FourVector& p) {
    out[0] = p.E;
    out[1] = p.px;
    out[2] = p.py;
    out[3] = p.pz;
}

// Julia owns the error buffer. No C++ exception may cross the C interface.
template <typename Function>
int withErrorBuffer(char* error, std::size_t capacity, Function&& function) noexcept {
    try {
        std::forward<Function>(function)();
        return 0;
    } catch (const std::exception& exception) {
        std::snprintf(error, capacity, "%s", exception.what());
    } catch (...) {
        std::snprintf(error, capacity, "%s", "unknown LowMC error");
    }
    return 1;
}

}  // namespace lowmc::julia
