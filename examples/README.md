# LowMC Examples

The examples form a short learning path. Filenames describe the task; the
`basic` and `advanced` directories indicate the level of complexity.

## Basic

These examples use only the generator-independent core and are built by
default.

| Example | Main idea | Executable |
|---|---|---|
| `basic/evaluate_low_current.cpp` | Evaluate the coherent current, intensity, and density at one photon momentum | `lowmc_example_low_current` |
| `basic/generate_weighted_photons.cpp` | Generate weighted photons from a hand-constructed charged event | `lowmc_example_weighted_photons` |
| `basic/generate_weighted_dielectrons.cpp` | Generate weighted virtual photons and polarization-aware electron-positron decays | `lowmc_example_weighted_dielectrons` |
| `basic/generate_weighted_dielectrons.py` | Run the same weighted-dielectron example in Python | [Python interface](../docs/PYTHON.md) |
| [`basic/generate_weighted_dielectrons.jl`](basic/generate_weighted_dielectrons.jl) | Run the same weighted-dielectron example in Julia | [Julia build instructions](#running-the-julia-examples) |
| `basic/integrate_photon_yield.cpp` | Integrate the expected photon yield, including an energy window | `lowmc_example_photon_yield` |
| [`basic/integrate_photon_yield.py`](basic/integrate_photon_yield.py) | Run the same yield integration in Python | Python interface |
| [`basic/integrate_photon_yield.jl`](basic/integrate_photon_yield.jl) | Run the same yield integration in Julia | Julia interface |
| `basic/sample_event_multiplicity.cpp` | Integrate `lambda_event` and make one physical Poisson multiplicity draw | `lowmc_example_event_multiplicity` |

## Advanced

These examples introduce shape unweighting or optional event interfaces.

| Example | Main idea | Requirement |
|---|---|---|
| `advanced/shape_unweighting.cpp` | Generate unweighted Low-shape candidates and inspect the envelope diagnostics | Core only |
| `advanced/hepmc3_afterburner.py` | Run either HepMC3 afterburner from Python | `LOWMC_ENABLE_HEPMC3=ON` |
| `advanced/pythia8_weighted_photons.cpp` | Select a generated Pythia event in memory and generate weighted Low photons | `LOWMC_ENABLE_PYTHIA8=ON` |
| `advanced/pythia8_weighted_radiation.py` | Fill weighted photon and dielectron histograms from generated events | Python interface and PYTHIA 8 Python wrapper |
| [`advanced/pythia8_weighted_radiation.jl`](advanced/pythia8_weighted_radiation.jl) | Fill weighted photon and dielectron histograms from generated events in Julia | Julia interface and C++ PYTHIA 8 adapter |
| [`advanced/hepmc3_afterburner.jl`](advanced/hepmc3_afterburner.jl) | Run either HepMC3 afterburner from Julia | HepMC3 command-line tools |

The optional Pythia build also provides
`lowmc_pythia8_alice_dielectron_benchmark`. It generates 13 TeV
`SoftQCD:nonDiffractive` events and writes the ALICE Fig. 4 mass and pair-pT
projections for ordinary weighted sampling and fixed Sobol integration.

## Running the Julia examples

Run these commands from the source checkout. The examples use Julia's standard
libraries, CMake, and a C++17 compiler.

```sh
cmake -S . -B build-julia -DCMAKE_BUILD_TYPE=Release -DLOWMC_ENABLE_JULIA=ON
cmake --build build-julia --target lowmc_julia
LOWMC_BUILD_DIR=build-julia julia examples/basic/generate_weighted_dielectrons.jl
LOWMC_BUILD_DIR=build-julia julia examples/basic/integrate_photon_yield.jl
```

The samplers accept charged legs with momenta in GeV in `(E, px, py, pz)`
order. Output matrices are `4 × samples`, with one four-vector per Julia
column. Use the returned weights directly in per-event histograms.
Both samplers accept `oversampling_factor` and return `samples * oversampling_factor`
weighted entries. For pairs set `proposal="auto"`, `"logarithmic"`, or
`"uniform-squared"`. The photon sampler and integrator accept a `GridConfig`
with the same keyword fields and defaults as Python.

For example, after loading `LowMC.jl` and constructing `legs`:

```julia
result = integrate_photon_yield(legs; kt=(0.002, 0.2), eta=(-5, 5),
                                 grid=GridConfig(refinement_levels=7))
energy_result = integrate_photon_yield(legs; kt=(0.002, 0.2), eta=(-5, 5),
    method="adaptive", energy=(0.02, 0.1), log_kt_bins=16)
println(result.lambda_L, " ", result.delta_L, " ", result.status)
```

The factorized and unfactorized methods, output fields, defaults, and
`model="haissinski"` option match the [Python yield interface](../docs/PYTHON.md#integrating-the-expected-real-photon-yield).

With a C++ PYTHIA 8 installation and `pythia8-config` on your path:

```sh
cmake -S . -B build-julia -DLOWMC_ENABLE_JULIA=ON -DLOWMC_ENABLE_PYTHIA8=ON
cmake --build build-julia --target lowmc_julia lowmc_julia_pythia8
LOWMC_BUILD_DIR=build-julia julia examples/advanced/pythia8_weighted_radiation.jl
```

With HepMC3 installed:

```sh
cmake -S . -B build-julia -DLOWMC_ENABLE_HEPMC3=ON
cmake --build build-julia --target lowmc_hepmc3_afterburner_diagnostic \
  lowmc_hepmc3_output_summary_diagnostic lowmc_hepmc3_dielectron_afterburner
LOWMC_BUILD_DIR=build-julia julia examples/advanced/hepmc3_afterburner.jl
LOWMC_BUILD_DIR=build-julia julia examples/advanced/hepmc3_afterburner.jl \
  --mode dielectrons --mass 0.01 0.15 --qt 0 0.2 --rapidity -1 1 \
  --current lichard --enhancement-factor 10000000
```

If needed, specify the dependency locations with
`-DPYTHIA8_CONFIG_EXECUTABLE=/path/to/pythia8-config` or
`-DHepMC3_DIR=/path/to/HepMC3/cmake`. The HepMC3 example also accepts an
explicit tool directory, input file, and output directory as positional
arguments, in that order. By default, it processes the bundled test fixture
and writes to `lowmc-hepmc3-example-output/`.

## Suggested Order

1. `evaluate_low_current.cpp`
2. `generate_weighted_photons.cpp`
3. `generate_weighted_dielectrons.cpp`
4. `integrate_photon_yield.cpp`
5. `sample_event_multiplicity.cpp`
6. `shape_unweighting.cpp`
7. `hepmc3_afterburner.py`
8. `pythia8_weighted_photons.cpp`

The examples use fixed, visible configurations and intentionally avoid general
command-line parsing, CSV scans, plotting, and tuning. Programs for those tasks
belong under `diagnostics/` or `scripts/`.

The shape-unweighting example returns candidates distributed according to the
Low-photon shape. It does not sample the physical event multiplicity. The
HepMC3 example demonstrates the composed yield, multiplicity, shape, and
real-photon event-record workflow and dielectron generation by Poisson thinning.
Both the Python and Julia versions accept `--mode dielectrons`, pair kinematic
bounds, the current, and an enhancement factor. See the
[afterburner example guide](advanced/hepmc3_afterburner.md) for the corresponding
commands in both languages and the output weight convention.
