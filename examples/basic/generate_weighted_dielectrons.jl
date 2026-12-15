# The same charged event, configuration, and output as the C++ and Python examples.
include(joinpath(@__DIR__, "..", "..", "bindings", "julia", "LowMC.jl"))
using .LowMC
using Printf: @printf

function main()
    pion_mass = 0.13957039
    momentum = 10.0
    energy = sqrt(momentum * momentum + pion_mass * pion_mass)
    particles = [
        ChargedParticle((energy, 0.0, momentum, 0.0), +1.0),
        ChargedParticle((energy, 0.0, -momentum, 0.0), -1.0),
    ]
    result = sample_dielectrons(
        particles; mass=(0.002, 0.3), qt=(0.002, 0.2), rapidity=(-1.0, 1.0),
        samples=1000, seed=12345, current="leading-low",
    )

    println("Example: generate weighted soft dielectrons")
    println("selected_particles=", length(particles))
    println("weighted_dielectrons=", length(result.weights))
    @printf("event_yield_estimate=%.17g\n", sum(result.weights))
    for (name, p) in (("electron", result.electrons), ("positron", result.positrons))
        @printf("first_%s=%.17g %.17g %.17g %.17g\n", name, p[1, 1], p[2, 1], p[3, 1], p[4, 1])
    end
    @printf("first_pair_weight=%.17g\n", result.weights[1])
end

main()
