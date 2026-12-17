# LowMC in Python

Install from the LowMC source checkout using Python 3.10 or later and a
C++17 compiler. Run the following commands from the repository root.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install .
python examples/basic/generate_weighted_dielectrons.py
```

The install builds the C++ sampling core and installs the `lowmc` Python
module and NumPy. For a direct comparison, build and run the corresponding
[C++ example](../examples/basic/generate_weighted_dielectrons.cpp) with the
same input and seed.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target lowmc_example_weighted_dielectrons
./build/lowmc_example_weighted_dielectrons
```

## Sampling one event

```python
import lowmc

legs = [
    lowmc.ChargedParticle((10.001, 0.0, 10.0, 0.0), charge=+1),
    lowmc.ChargedParticle((10.001, 0.0, -10.0, 0.0), charge=-1),
]
photons = lowmc.sample_photons(
    legs, kt=(0.002, 0.2), eta=(-0.8, 0.8), samples=1000, seed=12345,
)
dielectrons = lowmc.sample_dielectrons(
    legs, mass=(0.15, 0.60), qt=(0.0, 1.0), rapidity=(-0.8, 0.8),
    samples=1000, seed=12346, current="lichard",
)
```

Supply momenta in GeV as `(E, px, py, pz)` and charges in units of the
positron charge. Set `incoming=True` for incoming particles. The default photon
model, `covariant-low`, and both dielectron currents require balanced charge.
Use `sample_photons(..., model="haissinski")` for the transverse real-photon
estimator, including when reconstructed tracks are missing. Photon results
report `net_charge` (outgoing minus incoming charge) and `charge_conserved`.
Each call samples a single event. Use distinct,
reproducible seeds in an event loop. Azimuth covers the full circle by default
and can be restricted with `phi=(min, max)` in radians. The default
dielectron current is `leading-low`. The dielectron sampler uses a proposal
uniform in squared mass and squared pair transverse momentum when the
`qt` range starts at zero, and a logarithmic proposal otherwise.

Samples and weights are returned as NumPy arrays. `photons["photons"]`,
`dielectrons["electrons"]`, and `dielectrons["positrons"]` each have shape
`(samples, 4)` in the same four-vector convention. The two daughter rows at
each index form one pair. Both samplers return a `weights` array. Use these
weights directly when filling a histogram. Their sum estimates the yield
per input event in the sampled window. Apply the corresponding generator
event weight separately when aggregating events.

## Using the PYTHIA 8 Python wrapper

With the PYTHIA 8 Python wrapper available, pass `lowmc.from_pythia(pythia.event)`
as the list of charged legs after each successful `pythia.next()`. The helper
copies the charged beam and final-state
particles using the same selection rules as the C++ PYTHIA adapter. An
unrecognized particle ID triggers an error that identifies the record entry.

The [PYTHIA example](../examples/advanced/pythia8_weighted_radiation.py)
generates a small proton–proton sample and fills a photon transverse-momentum
histogram and a dielectron mass histogram. It works with the `pythia8` module
from PYTHIA or the [`pythia8mc` package](https://pypi.org/project/pythia8mc/)
where wheels are available. Run it with
`python examples/advanced/pythia8_weighted_radiation.py`.

## Adding radiation to HepMC3 event records

With the optional HepMC3 C++ tools built or installed, the
[afterburner example](../examples/advanced/hepmc3_afterburner.md) calls the
compiled photon or dielectron afterburner from Python. Use `--mode dielectrons`
for pair output and specify the desired kinematic window and current. This
file-based workflow also accepts PYTHIA 8 events exported to HepMC3.
