using Test
include(joinpath(@__DIR__, "..", "bindings", "julia", "LowMC.jl"))
using .LowMC

fixture = joinpath(@__DIR__, "..", "fixtures", "event4_particles.lowmc")
data = Dict{Tuple{String,String},Vector{Vector{Float64}}}()
for line in split(strip(read(`$(ARGS[1]) $fixture`, String)), '\n')
    case, mode, values... = split(line)
    push!(get!(data, (case, mode), Vector{Float64}[]), parse.(Float64, values))
end

grid = GridConfig(eta_bins=12, phi_bins=14, refinement_levels=2, refine_fraction=.2,
                  uniform_fraction=.15, refinement_score="variance", variance_probe_bins=2)
bounds = (; kt=(.002, .2), eta=(-5, 5), phi=(.1, 6.1))
@testset "Julia/C++ interface parity" begin
    for case in ("p1", "p10", "p100", "p1000", "event4")
        legs = [ChargedParticle(Tuple(p[1:4]), p[5]; incoming=Bool(p[6])) for p in data[case,"leg"]]
        adaptive = (; method="adaptive", model="haissinski", grid, log_kt_bins=5,
                    eta_sub_bins=3, phi_sub_bins=2)
        for (mode, options) in (
            ("factorized", (; grid=GridConfig(refinement_levels=case == "p1000" ? 9 : 7))),
            ("defaults", (;)), ("adaptive", adaptive),
            ("energy", (; adaptive..., energy=(.05, .17))),
        )
            r = integrate_photon_yield(legs; bounds..., options...)
            @test r.charge_conserved
            values = [r.lambda_L, r.lambda_L_minus_1, r.delta_L, r.absolute_difference,
                      r.evaluations, r.grid_cells, r.log_kt_bins, r.status == "ok"]
            @test all(isapprox.(values, only(data[case, mode]); rtol=2e-10, atol=1e-14))
        end
        for (mode, model) in (("photons", "covariant-low"), ("haissinski", "haissinski"))
            r = sample_photons(legs; bounds..., samples=12, oversampling_factor=3,
                               seed=123, grid, model)
            actual = vcat(r.photons, reshape(r.weights, 1, :))
            @test all(isapprox.(actual, reduce(hcat, data[case, mode]); rtol=1e-11, atol=1e-14))
        end
        for (current, mode, proposal) in (("leading-low", "leading", "logarithmic"),
                                          ("lichard", "lichard", "uniform-squared"))
            r = sample_dielectrons(legs; mass=(.02,.2), qt=(.01,.2), rapidity=(-1,1),
                                   phi=(.2,5.9), samples=10, oversampling_factor=2,
                                   seed=234, current, proposal)
            actual = vcat(r.electrons, r.positrons, reshape(r.weights, 1, :))
            @test all(isapprox.(actual, reduce(hcat, data[case, mode]); rtol=1e-11, atol=1e-14))
        end
    end
    partial = [ChargedParticle((2.,1.,0.,0.), 1.)]
    @test !integrate_photon_yield(partial; bounds..., model="haissinski").charge_conserved
    @test_throws ErrorException integrate_photon_yield(partial; bounds...)
    @test_throws ErrorException integrate_photon_yield(partial; bounds..., model="haissinski", energy=(.05,.17))
    @test_throws ArgumentError sample_photons(partial; bounds..., samples=2, seed=1,
                                              oversampling_factor=typemax(Cint), model="haissinski")
end
