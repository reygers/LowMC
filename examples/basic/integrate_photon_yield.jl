# Integrate the expected photon yield of a transverse charged-pion dipole.
include(joinpath(@__DIR__, "..", "..", "bindings", "julia", "LowMC.jl"))
using .LowMC

p = 10.0
energy = hypot(0.13957039, p)
legs = [
    ChargedParticle((energy, 0.0, p, 0.0), +1),
    ChargedParticle((energy, 0.0, -p, 0.0), -1),
]
window = (; kt=(0.002, 0.2), eta=(-5, 5), grid=GridConfig(refinement_levels=7))
for (name, options) in (
    ("factorized", (;)),
    ("energy_window", (; method="adaptive", energy=(0.02, 0.1), log_kt_bins=16)),
)
    result = integrate_photon_yield(legs; window..., options...)
    println(name, " lambda_L=", result.lambda_L, " lambda_L_minus_1=", result.lambda_L_minus_1,
            " delta_L=", result.delta_L, " status=", result.status)
end
