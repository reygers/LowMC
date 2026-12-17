module LowMC

using Libdl: dlext

export ChargedParticle, GridConfig, sample_photons, sample_dielectrons, integrate_photon_yield

const build_dir = abspath(get(ENV, "LOWMC_BUILD_DIR", joinpath(@__DIR__, "..", "..", "build")))
const library = joinpath(build_dir, (Sys.iswindows() ? "" : "lib") * "lowmc_julia." * dlext)

# Keep the layout in sync with Particle in bridge.h.
struct ChargedParticle
    momentum::NTuple{4,Float64}
    charge::Float64
    incoming::Cint
end

ChargedParticle(momentum::NTuple{4,Real}, charge::Real; incoming::Bool=false) =
    ChargedParticle(momentum, charge, Cint(incoming))

const full_azimuth = (0.0, 2π)

# Matches GridConfig and YieldResult in sampling.cpp.
struct GridConfig
    eta_bins::Cint
    phi_bins::Cint
    refinement_levels::Cint
    refine_fraction::Float64
    uniform_fraction::Float64
    variance_score::Cint
    variance_probe_bins::Cint
end

function GridConfig(; eta_bins=32, phi_bins=32, refinement_levels=3,
                    refine_fraction=0.1, uniform_fraction=0.1,
                    refinement_score="target-mass", variance_probe_bins=3)
    refinement_score in ("target-mass", "variance") ||
        throw(ArgumentError("refinement_score must be 'target-mass' or 'variance'"))
    return GridConfig(eta_bins, phi_bins, refinement_levels, refine_fraction,
                      uniform_fraction, refinement_score == "variance", variance_probe_bins)
end

struct YieldResult
    lambda::Float64
    coarse_lambda::Float64
    delta::Float64
    absolute_difference::Float64
    net_charge::Float64
    charge_conserved::Cint
    valid::Cint
    evaluations::Cint
    grid_cells::Cint
    log_kt_bins::Cint
end


function check_status(status, message)
    if status != 0
        error(String(message[1:findfirst(iszero, message)-1]))
    end
end

function sample_count(samples::Integer, oversampling_factor::Integer)
    1 <= samples <= typemax(Cint) || throw(ArgumentError("samples must be a positive C int"))
    1 <= oversampling_factor <= div(typemax(Cint), samples) ||
        throw(ArgumentError("invalid oversampling factor or oversampled count"))
    return Int(samples) * Int(oversampling_factor)
end

function sample_photons(legs::Vector{ChargedParticle};
                        kt::Tuple{Real,Real}, eta::Tuple{Real,Real}, samples, seed,
                        phi::Tuple{Real,Real}=full_azimuth, model="covariant-low",
                        oversampling_factor=1, grid::GridConfig=GridConfig())
    model in ("covariant-low", "haissinski") ||
        throw(ArgumentError("model must be 'covariant-low' or 'haissinski'"))
    n = sample_count(samples, oversampling_factor)
    bounds = Float64[kt..., eta..., phi...]
    photons = Matrix{Float64}(undef, 4, n)
    weights = Vector{Float64}(undef, n)
    net_charge = Ref{Cdouble}()
    charge_conserved = Ref{Cint}()
    message = zeros(UInt8, 1024)
    status = @ccall library.lowmc_julia_sample_photons_configured(
        legs::Ptr{ChargedParticle}, length(legs)::Csize_t, bounds::Ptr{Cdouble},
        samples::Cint, seed::UInt64, model::Cstring, oversampling_factor::Cint,
        grid::Ref{GridConfig},
        photons::Ptr{Cdouble}, weights::Ptr{Cdouble}, net_charge::Ref{Cdouble},
        charge_conserved::Ref{Cint}, message::Ptr{UInt8}, length(message)::Csize_t
    )::Cint
    check_status(status, message)
    return (; photons, weights, net_charge=net_charge[], charge_conserved=charge_conserved[] != 0)
end

function sample_dielectrons(legs::Vector{ChargedParticle};
                            mass::Tuple{Real,Real}, qt::Tuple{Real,Real},
                            rapidity::Tuple{Real,Real}, samples, seed,
                            current="leading-low", phi::Tuple{Real,Real}=full_azimuth,
                            oversampling_factor=1, proposal="auto")
    current in ("leading-low", "lichard") ||
        throw(ArgumentError("current must be 'leading-low' or 'lichard'"))
    n = sample_count(samples, oversampling_factor)
    bounds = Float64[mass..., qt..., rapidity..., phi...]
    electrons = Matrix{Float64}(undef, 4, n)
    positrons = similar(electrons)
    weights = Vector{Float64}(undef, n)
    message = zeros(UInt8, 1024)
    status = @ccall library.lowmc_julia_sample_dielectrons_configured(
        legs::Ptr{ChargedParticle}, length(legs)::Csize_t, bounds::Ptr{Cdouble},
        samples::Cint, seed::UInt64, current::Cstring, oversampling_factor::Cint,
        proposal::Cstring, electrons::Ptr{Cdouble},
        positrons::Ptr{Cdouble}, weights::Ptr{Cdouble}, message::Ptr{UInt8},
        length(message)::Csize_t
    )::Cint
    check_status(status, message)
    return (; electrons, positrons, weights)
end

function integrate_photon_yield(legs::Vector{ChargedParticle};
                                kt::Tuple{Real,Real}, eta::Tuple{Real,Real},
                                phi::Tuple{Real,Real}=full_azimuth, model="covariant-low",
                                method="factorized", log_kt_bins=24, eta_sub_bins=2,
                                phi_sub_bins=2, grid::GridConfig=GridConfig(),
                                energy::Union{Nothing,Tuple{Real,Real}}=nothing)
    bounds = Float64[kt..., eta..., phi...]
    energy_bounds = energy === nothing ? C_NULL : Float64[energy...]
    result = Ref{YieldResult}()
    message = zeros(UInt8, 1024)
    status = @ccall library.lowmc_julia_integrate_photon_yield(
        legs::Ptr{ChargedParticle}, length(legs)::Csize_t, bounds::Ptr{Cdouble},
        model::Cstring, method::Cstring, log_kt_bins::Cint, eta_sub_bins::Cint,
        phi_sub_bins::Cint, grid::Ref{GridConfig}, energy_bounds::Ptr{Cdouble},
        result::Ref{YieldResult}, message::Ptr{UInt8}, length(message)::Csize_t
    )::Cint
    check_status(status, message)
    r = result[]
    return (; lambda_L=r.lambda, lambda_L_minus_1=r.coarse_lambda, delta_L=r.delta,
            absolute_difference=r.absolute_difference, status=r.valid != 0 ? "ok" : "invalid",
            method=method == "factorized" ? "factorized-adaptive-eta-phi-midpoint" :
                   "adaptive-log-kt-grid-eta-phi-midpoint",
            evaluations=Int(r.evaluations), grid_cells=Int(r.grid_cells),
            log_kt_bins=Int(r.log_kt_bins), net_charge=r.net_charge,
            charge_conserved=r.charge_conserved != 0)
end

end # module
