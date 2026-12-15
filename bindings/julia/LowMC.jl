module LowMC

using Libdl: dlext

export ChargedParticle, sample_photons, sample_dielectrons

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

function check_status(status, message)
    if status != 0
        error(String(message[1:findfirst(iszero, message)-1]))
    end
end

function sample_count(samples::Integer)
    1 <= samples <= typemax(Cint) || throw(ArgumentError("samples must be a positive C int"))
    return Int(samples)
end

function sample_photons(legs::Vector{ChargedParticle};
                        kt::Tuple{Real,Real}, eta::Tuple{Real,Real}, samples, seed,
                        phi::Tuple{Real,Real}=full_azimuth, model="covariant-low")
    model in ("covariant-low", "haissinski") ||
        throw(ArgumentError("model must be 'covariant-low' or 'haissinski'"))
    n = sample_count(samples)
    bounds = Float64[kt..., eta..., phi...]
    photons = Matrix{Float64}(undef, 4, n)
    weights = Vector{Float64}(undef, n)
    net_charge = Ref{Cdouble}()
    charge_conserved = Ref{Cint}()
    message = zeros(UInt8, 1024)
    status = @ccall library.lowmc_julia_sample_photons(
        legs::Ptr{ChargedParticle}, length(legs)::Csize_t, bounds::Ptr{Cdouble},
        n::Cint, seed::UInt64, (model == "haissinski")::Cint,
        photons::Ptr{Cdouble}, weights::Ptr{Cdouble}, net_charge::Ref{Cdouble},
        charge_conserved::Ref{Cint}, message::Ptr{UInt8}, length(message)::Csize_t
    )::Cint
    check_status(status, message)
    return (; photons, weights, net_charge=net_charge[], charge_conserved=charge_conserved[] != 0)
end

function sample_dielectrons(legs::Vector{ChargedParticle};
                            mass::Tuple{Real,Real}, qt::Tuple{Real,Real},
                            rapidity::Tuple{Real,Real}, samples, seed,
                            current="leading-low", phi::Tuple{Real,Real}=full_azimuth)
    current in ("leading-low", "lichard") ||
        throw(ArgumentError("current must be 'leading-low' or 'lichard'"))
    n = sample_count(samples)
    bounds = Float64[mass..., qt..., rapidity..., phi...]
    electrons = Matrix{Float64}(undef, 4, n)
    positrons = similar(electrons)
    weights = Vector{Float64}(undef, n)
    message = zeros(UInt8, 1024)
    status = @ccall library.lowmc_julia_sample_dielectrons(
        legs::Ptr{ChargedParticle}, length(legs)::Csize_t, bounds::Ptr{Cdouble},
        n::Cint, seed::UInt64, (current == "lichard")::Cint, electrons::Ptr{Cdouble},
        positrons::Ptr{Cdouble}, weights::Ptr{Cdouble}, message::Ptr{UInt8},
        length(message)::Csize_t
    )::Cint
    check_status(status, message)
    return (; electrons, positrons, weights)
end

end # module
