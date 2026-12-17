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

Photon mode is the default. It runs the photon afterburner on one event and
then reads the output with the photon-summary tool. The example uses an
enhancement factor of 10 and atomic output by default. Python's
`--no-atomic-output` option enables the diagnostic streaming mode.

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
