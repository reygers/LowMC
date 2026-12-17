# HepMC3 Afterburner Examples

The Python and Julia examples invoke the installed LowMC HepMC3 command-line
tools and use the included charge-conserving event. They require a CMake
build with `LOWMC_ENABLE_HEPMC3=ON`. The sampling-language bindings are
optional.

Run these commands from the installed example directory.

```sh
python3 hepmc3_afterburner.py --output-dir example-output
julia hepmc3_afterburner.jl
```

Photon mode is the default. It processes the input file and then reads the
output with the photon-summary tool. Use `--max-events N` to limit the run.
The example uses an enhancement factor of 10 and atomic output by default.
Both scripts accept `--atomic-output` or `--no-atomic-output`, the photon
bounds `--kt-min`, `--kt-max`, `--eta-min`, `--eta-max`, `--phi-min`,
`--phi-max`, seeds `--multiplicity-seed` and `--shape-seed`, and
`--failure-policy fail|skip`.

## Dielectron event records

Both examples also run the separate dielectron executable. For example:

```sh
python3 hepmc3_afterburner.py --output-dir example-output --mode dielectrons \
  --mass 0.01 0.15 --qt 0 0.2 --rapidity -1 1 --current lichard \
  --enhancement-factor 10000000
julia hepmc3_afterburner.jl --mode dielectrons \
  --mass 0.01 0.15 --qt 0 0.2 --rapidity -1 1 --current lichard \
  --enhancement-factor 10000000
```

The mass and pair transverse momentum are in GeV, with full azimuth. The
default current is `leading-low`, and the default seed is 12345. Both
examples use these pair bounds and a count enhancement of 10^7 in
dielectron mode to generate visible statistics for the bundled test event.
Set `--enhancement-factor 1` for the physical rate, or choose a factor
appropriate to your sample and proposal budget. Use the inverse enhancement
weight once per pair (or once per photon in photon mode), together with
the original event weight, when filling inclusive spectra.

The dielectron executable processes the input file, reports the number of
events, accepted pairs, and proposals, and publishes output only on success.
The two modes write distinct output filenames. Both retain the original
momenta and event weights, with no recoil.

From the source checkout, set `LOWMC_BUILD_DIR` to the HepMC3 build directory
or specify the tools and input explicitly. Python uses `--tool-dir`,
`--input`, and `--output-dir`. Julia accepts the tool directory, input file,
and output directory as optional positional arguments, in that order.

## Processing generated PYTHIA 8 events

Export the generated events to HepMC3 with PYTHIA's HepMC3 converter.
For a small local example, from the LowMC source checkout with both PYTHIA 8
and HepMC3 available:

```sh
python3 scripts/generate_pythia_hepmc3_sample.py \
  --output build-hepmc3/pythia.hepmc3 --events 2 --seed 12345

LOWMC_BUILD_DIR=build-hepmc3 python3 examples/advanced/hepmc3_afterburner.py \
  --input build-hepmc3/pythia.hepmc3 --mode photons \
  --kt-min 0.002 --kt-max 0.02 --eta-min -0.8 --eta-max 0.8 \
  --phi-min 0 --phi-max 6.283185307179586 --enhancement-factor 1 --atomic-output

julia examples/advanced/hepmc3_afterburner.jl \
  build-hepmc3/adapters/hepmc3 build-hepmc3/pythia.hepmc3 \
  build-hepmc3/pair-output --mode dielectrons \
  --mass 0.15 0.6 --qt 0 0.8 --rapidity -0.8 0.8 \
  --current lichard --seed 12345 --enhancement-factor 1
```

Both language examples accept either radiation mode on the same HepMC3 input.
The dielectron executable also accepts `--max-proposals N`. Large count
enhancements are appropriate for some rare-signal studies and must fit the
proposal budget. For physics production, ensure the generator's existing
QED radiation is disabled or separated to avoid double counting.
