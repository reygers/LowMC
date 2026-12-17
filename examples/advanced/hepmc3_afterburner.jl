# Run the compiled LowMC HepMC3 afterburners from Julia.
function main(args)
    usage = """
    Usage: julia hepmc3_afterburner.jl [tool-dir [input [output-dir]]] [options]
      --mode photons|dielectrons     Default: photons
      --enhancement-factor F         Default: 10 for photons, 1e7 for dielectrons
      --mass MIN MAX                 Dielectron mass window in GeV (default: 0.01 0.15)
      --qt MIN MAX                   Dielectron transverse momentum in GeV (default: 0 0.2)
      --rapidity MIN MAX             Dielectron rapidity (default: -1 1)
      --current leading-low|lichard  Dielectron current (default: leading-low)
      --seed N                       Dielectron random seed (default: 12345)
    """
    if any(arg -> arg in ("--help", "-h"), args)
        print(usage)
        return
    end

    # Keep the existing positional paths and accept the radiation options in
    # either order. The compiled afterburner checks the numerical parameters.
    option_lengths = Dict("--mode" => 1, "--enhancement-factor" => 1,
                          "--mass" => 2, "--qt" => 2, "--rapidity" => 2,
                          "--current" => 1, "--seed" => 1)
    options = Dict{String,Vector{String}}()
    paths = String[]
    index = 1
    while index <= length(args)
        arg = args[index]
        if startswith(arg, "--")
            count = get(option_lengths, arg, 0)
            count > 0 || throw(ArgumentError("Unknown option: $arg"))
            index + count <= length(args) || throw(ArgumentError("Missing value for $arg"))
            options[arg] = args[index+1:index+count]
            index += count
        else
            push!(paths, arg)
        end
        index += 1
    end
    length(paths) <= 3 || throw(ArgumentError(usage))
    mode = only(get(options, "--mode", ["photons"]))
    mode in ("photons", "dielectrons") || throw(ArgumentError("Unknown mode: $mode"))
    enhancement = only(get(options, "--enhancement-factor", [mode == "photons" ? "10" : "1e7"]))

    # Both the installed example and the source checkout provide a fixture.
    fixture = joinpath(@__DIR__, "charge_conserving_event.hepmc3")
    if isfile(fixture)
        default_tool_dir = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "bin"))
    else
        root = normpath(joinpath(@__DIR__, "..", ".."))
        build_dir = get(ENV, "LOWMC_BUILD_DIR", joinpath(root, "build"))
        default_tool_dir = joinpath(build_dir, "adapters", "hepmc3")
        fixture = joinpath(root, "adapters", "hepmc3", "tests", "fixtures",
                           "charge_conserving_event.hepmc3")
    end
    tool_dir = abspath(get(paths, 1, default_tool_dir))
    input = abspath(get(paths, 2, fixture))
    output_dir = abspath(get(paths, 3, "lowmc-hepmc3-example-output"))
    suffix = Sys.iswindows() ? ".exe" : ""
    if mode == "dielectrons"
        afterburner = joinpath(tool_dir, "lowmc_hepmc3_dielectron_afterburner" * suffix)
        output = joinpath(output_dir, "charge_conserving_with_lowmc_dielectrons.hepmc3")
    else
        afterburner = joinpath(tool_dir, "lowmc_hepmc3_afterburner_diagnostic" * suffix)
        output = joinpath(output_dir, "charge_conserving_with_lowmc.hepmc3")
    end
    for path in (input, afterburner)
        isfile(path) || error("File not found: $path")
    end
    if ispath(output) && realpath(input) == realpath(output)
        error("The output must differ from the input HepMC3 file")
    end
    mkpath(output_dir)
    println("input=", input)
    println("output=", output)
    println("mode=", mode)

    if mode == "dielectrons"
        mass = get(options, "--mass", ["0.01", "0.15"])
        qt = get(options, "--qt", ["0", "0.2"])
        rapidity = get(options, "--rapidity", ["-1", "1"])
        current = only(get(options, "--current", ["leading-low"]))
        seed = only(get(options, "--seed", ["12345"]))
        run(`$afterburner $input $output --mass $mass --qt $qt --rapidity $rapidity
             --current $current --enhancement-factor $enhancement --seed $seed`)
    else
        summary = joinpath(tool_dir, "lowmc_hepmc3_output_summary_diagnostic" * suffix)
        isfile(summary) || error("File not found: $summary")
        run(`$afterburner --atomic-output --max-events 1 --multiplicity-seed 2 --shape-seed 67890
             --min-shape-trials 1000 --shape-trials-per-photon 200 --enhancement-factor $enhancement
             $input $output`)
        run(`$summary $output`)
    end
end

main(ARGS)
