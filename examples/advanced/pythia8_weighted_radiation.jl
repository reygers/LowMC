# Generate PYTHIA 8 events and fill weighted Low photon and dielectron histograms.
include(joinpath(@__DIR__, "..", "..", "bindings", "julia", "LowMC.jl"))
using .LowMC
using Libdl: dlext

const pythia_library = joinpath(
    LowMC.build_dir, "adapters", "pythia8",
    (Sys.iswindows() ? "" : "lib") * "lowmc_julia_pythia8." * dlext,
)

function next_particles(generator)
    particles = Ref{Ptr{ChargedParticle}}()
    count = Ref{Csize_t}()
    accepted = Ref{Cint}()
    message = zeros(UInt8, 1024)
    status = @ccall pythia_library.lowmc_julia_pythia_next(
        generator::Ptr{Cvoid}, particles::Ref{Ptr{ChargedParticle}}, count::Ref{Csize_t},
        accepted::Ref{Cint}, message::Ptr{UInt8}, length(message)::Csize_t
    )::Cint
    LowMC.check_status(status, message)
    accepted[] == 0 && return nothing
    count[] == 0 && return ChargedParticle[]
    # Copy the borrowed buffer before the next PYTHIA call can invalidate it.
    return copy(unsafe_wrap(Vector{ChargedParticle}, particles[], Int(count[])))
end

function fill_bin!(histogram, edges, value, weight)
    if first(edges) <= value <= last(edges)
        bin = min(searchsortedlast(edges, value), length(histogram))
        histogram[bin] += weight
    end
end

function main()
    settings = """
        Print:quiet = on
        Beams:idA = 2212
        Beams:idB = 2212
        Beams:eCM = 13000.
        SoftQCD:nonDiffractive = on
        Random:setSeed = on
        Random:seed = 12345
        """
    photon_edges = exp.(range(log(0.002), log(0.2); length=9))
    photon_edges[1], photon_edges[end] = 0.002, 0.2
    mass_edges = range(0.15, 0.60; length=10)
    photon_hist = zeros(length(photon_edges) - 1)
    mass_hist = zeros(length(mass_edges) - 1)
    events = 0
    generator = Ref{Ptr{Cvoid}}()
    message = zeros(UInt8, 1024)
    status = @ccall pythia_library.lowmc_julia_pythia_open(
        settings::Cstring, generator::Ref{Ptr{Cvoid}},
        message::Ptr{UInt8}, length(message)::Csize_t
    )::Cint
    LowMC.check_status(status, message)
    try
        for attempt in 0:99
            particles = next_particles(generator[])
            isnothing(particles) && continue
            photons = sample_photons(
                particles; kt=(first(photon_edges), last(photon_edges)), eta=(-0.8, 0.8),
                samples=2000, seed=10000 + attempt,
            )
            pairs = sample_dielectrons(
                particles; mass=(first(mass_edges), last(mass_edges)), qt=(0.0, 1.0),
                rapidity=(-0.8, 0.8), current="lichard", samples=2000, seed=20000 + attempt,
            )
            for (p, weight) in zip(eachcol(photons.photons), photons.weights)
                fill_bin!(photon_hist, photon_edges, hypot(p[2], p[3]), weight)
            end
            for (p, weight) in zip(eachcol(pairs.electrons + pairs.positrons), pairs.weights)
                energy, px, py, pz = p
                mass = sqrt(energy^2 - (px^2 + py^2 + pz^2))
                fill_bin!(mass_hist, mass_edges, mass, weight)
            end
            events += 1
            events == 10 && break
        end
    finally
        @ccall pythia_library.lowmc_julia_pythia_close(generator[]::Ptr{Cvoid})::Cvoid
    end
    events == 10 || error("PYTHIA produced fewer than ten events in 100 attempts")

    # Each generated event in this example has equal weight.
    println("events=", events)
    println("Photon pT bin edges [GeV] ", photon_edges)
    println("Photons per event per bin ", photon_hist / events)
    println("Dielectron mass bin edges [GeV] ", collect(mass_edges))
    println("Pairs per event per bin ", mass_hist / events)
end

main()
