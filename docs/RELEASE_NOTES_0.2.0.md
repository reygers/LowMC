# LowMC 0.2.0 release candidate 3

## Changes since release candidate 2

- Weighted photon and dielectron generation uses a single `samples` setting
  in C++, Python, and Julia. The previous weighted `oversamplingFactor` /
  `oversampling_factor` option is removed. To migrate a weighted calculation
  with `samples=N` and factor `F`, request `samples=N*F` and divide C++ raw
  importance weights by the new sample count when filling histograms. Python
  and Julia already return normalized histogram weights. The equivalent
  configuration gives the same sampled momenta and histogram contributions
  for the same seed, up to floating-point rounding in the weights.
- The weighted diagnostic executables likewise accept `--samples` only for
  the sample count. Rebuild C++ applications and the Julia shared library
  against the new release candidate because the weighted configurations and
  the Julia sampling ABI changed.
- Real-photon and dielectron HepMC3 event-record enhancement factors and
  diagnostic Poisson multiplicity sampling retain their existing conventions.
- The weighted-photon example uses named phase-space fields.

## Changes in release candidate 2

- Python and Julia expose weighted sampling, factorized and unfactorized
  real-photon yield integration, and examples driving both HepMC3 afterburners.
  The photon integrator supports energy-dependent acceptance and reports
  coarse/fine estimates and the convergence diagnostic. See the [examples](../examples/README.md).
- The DELPHI hadronic benchmark uses the full L1 shape distance, consistent
  with the manuscript.

## Changes in release candidate 1

- The HepMC3 dielectron afterburner writes prompt electron–positron pairs
  without recoil. It supports the strict leading Low and Lichard currents.
  See the [usage guide](USAGE.md#dielectron-event-record-output) for cuts,
  physical and enhanced rates, and the output convention.
- The [Python interface](PYTHON.md) provides weighted photon and dielectron
  sampling, a PYTHIA 8 event helper, and NumPy output.
- The [Julia examples](../examples/README.md#running-the-julia-examples)
  use the optional Julia interface for weighted radiation. A separate Julia
  example runs the compiled real-photon HepMC3 afterburner.
- The weighted real-photon sampler also accepts an explicit Haissinski
  transverse projection. The covariant leading Low current remains the default.
- The PYTHIA angular-yield diagnostic can export the final adaptive proposal
  cells with the same event as its radiation map.

The release candidate passed the combined HepMC3 and PYTHIA 8 test suite and
the Python and Julia examples on macOS. The dielectron afterburner also wrote
and read back a 100-event PYTHIA 8 sample. Downstream detector simulation
remains to be tested.
