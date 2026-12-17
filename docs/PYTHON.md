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

Both samplers accept `oversampling_factor=F` (a positive integer). The
returned arrays then contain `samples * F` entries, with the factor
`1/F` already included in the histogram weights. The photon sampler also
accepts a `grid=lowmc.GridConfig(...)`. For dielectrons, `proposal="logarithmic"`
or `proposal="uniform-squared"` explicitly selects the kinematic proposal;
the default `proposal="auto"` retains the selection based on the lower
pair-transverse-momentum bound described above.

Samples and weights are returned as NumPy arrays. `photons["photons"]`,
`dielectrons["electrons"]`, and `dielectrons["positrons"]` each have shape
`(samples * F, 4)` in the same four-vector convention (with `F=1` by default). The two daughter rows at
each index form one pair. Both samplers return a `weights` array. Use these
weights directly when filling a histogram. Their sum estimates the yield
per input event in the sampled window. Apply the corresponding generator
event weight separately when aggregating events.

## Integrating the expected real-photon yield

Call `integrate_photon_yield` once for each selected charged event.

```python
grid = lowmc.GridConfig(refinement_levels=7)
result = lowmc.integrate_photon_yield(
    legs, kt=(0.002, 0.2), eta=(-5, 5), grid=grid,
)
print(result["lambda_L"], result["delta_L"], result["status"])

# An energy window makes the kT acceptance depend on pseudorapidity.
energy_result = lowmc.integrate_photon_yield(
    legs, kt=(0.002, 0.2), eta=(-5, 5), grid=grid,
    method="adaptive", energy=(0.02, 0.1), log_kt_bins=16,
)
```

The default `method="factorized"` analytically integrates the logarithmic
transverse-momentum spectrum in a product region and uses adaptive angular
quadrature. `method="adaptive"` uses logarithmic kT bins and accepts optional
photon-energy bounds in GeV. In that case the integrator intersects the energy
window with the kT range at each angular quadrature point. Both accept
`phi=(min, max)` (radians) and `model="covariant-low"` or `"haissinski"`.
General detector selections can be applied to weighted four-vectors.

The result includes `lambda_L` (the expected number per event),
`lambda_L_minus_1` (coarser estimate), `delta_L` (relative difference),
`absolute_difference`, `status` (`"ok"` or `"invalid"`), `method`,
`evaluations`, `grid_cells`, `log_kt_bins`, `net_charge` and
`charge_conserved`. The refined calculation uses one kT bin in factorized
mode and the configured number in adaptive mode. The coarse adaptive estimate
also halves the log-kT bin count. The difference is a convergence diagnostic.
Use `status` and `delta_L` to decide whether to refine the grid for an analysis.

Both yield methods use the C++ defaults `log_kt_bins=24`,
`eta_sub_bins=2`, `phi_sub_bins=2`. `GridConfig` defaults to
`eta_bins=32`, `phi_bins=32`, `refinement_levels=3`, `refine_fraction=0.1`,
`uniform_fraction=0.1`, `refinement_score="target-mass"`,
`variance_probe_bins=3`. Set `refinement_score="variance"` for the
variance-based alternative. The [yield example](../examples/basic/integrate_photon_yield.py)
demonstrates the two integrations on a transverse pion dipole.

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
