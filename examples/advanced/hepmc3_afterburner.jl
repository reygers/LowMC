# Run the compiled LowMC HepMC3 afterburner and summarize the resulting record.
function main(args)
    usage = "Usage: julia hepmc3_afterburner.jl [tool-dir [input [output-dir]]]"
    if args in (["--help"], ["-h"])
        println(usage)
        return
    end
    length(args) <= 3 || throw(ArgumentError(usage))

    root = normpath(joinpath(@__DIR__, "..", ".."))
    build_dir = get(ENV, "LOWMC_BUILD_DIR", joinpath(root, "build"))
    tool_dir = abspath(get(args, 1, joinpath(build_dir, "adapters", "hepmc3")))
    fixture = joinpath(root, "adapters", "hepmc3", "tests", "fixtures",
                       "charge_conserving_event.hepmc3")
    input = abspath(get(args, 2, fixture))
    output_dir = abspath(get(args, 3, "lowmc-hepmc3-example-output"))
    suffix = Sys.iswindows() ? ".exe" : ""
    afterburner = joinpath(tool_dir, "lowmc_hepmc3_afterburner_diagnostic" * suffix)
    summary = joinpath(tool_dir, "lowmc_hepmc3_output_summary_diagnostic" * suffix)
    output = joinpath(output_dir, "charge_conserving_with_lowmc.hepmc3")

    for path in (input, afterburner, summary)
        isfile(path) || error("File not found: $path")
    end
    if ispath(output) && realpath(input) == realpath(output)
        error("The output must differ from the input HepMC3 file")
    end
    mkpath(output_dir)
    println("input=", input)
    println("output=", output)
    run(`$afterburner --atomic-output --max-events 1 --multiplicity-seed 2 --shape-seed 67890
         --min-shape-trials 1000 --shape-trials-per-photon 200 --enhancement-factor 10
         $input $output`)
    run(`$summary $output`)
end

main(ARGS)
