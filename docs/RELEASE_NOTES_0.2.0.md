# LowMC 0.2.0 release candidate 1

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
