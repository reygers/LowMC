"""Compare Python's configured sampling and yield integration to the C++ core."""
from collections import defaultdict
from pathlib import Path
import subprocess
import sys

import numpy as np
import lowmc


ROOT = Path(__file__).resolve().parents[1]


def check(reference):
    data = defaultdict(list)
    for line in subprocess.check_output(
        [reference, ROOT / "fixtures/event4_particles.lowmc"], text=True
    ).splitlines():
        case, mode, *values = line.split()
        data[case, mode].append([float(v) for v in values])
    grid = lowmc.GridConfig(eta_bins=12, phi_bins=14, refinement_levels=2,
                            refine_fraction=0.2, uniform_fraction=0.15,
                            refinement_score="variance", variance_probe_bins=2)
    bounds = dict(kt=(0.002, 0.2), eta=(-5, 5), phi=(0.1, 6.1))
    for case in ("p1", "p10", "p100", "p1000", "event4"):
        legs = [lowmc.ChargedParticle(p[:4], p[4], incoming=bool(p[5]))
                for p in data[case, "leg"]]
        for mode, options in (
            ("factorized", dict(grid=lowmc.GridConfig(refinement_levels=9 if case == "p1000" else 7))),
            ("defaults", {}),
            ("adaptive", dict(method="adaptive", model="haissinski", grid=grid,
                              log_kt_bins=5, eta_sub_bins=3, phi_sub_bins=2)),
            ("energy", dict(method="adaptive", model="haissinski", grid=grid,
                            log_kt_bins=5, eta_sub_bins=3, phi_sub_bins=2, energy=(.05, .17))),
        ):
            r = lowmc.integrate_photon_yield(legs, **bounds, **options)
            assert r["charge_conserved"]
            values = [r[k] for k in ("lambda_L", "lambda_L_minus_1", "delta_L",
                                     "absolute_difference", "evaluations", "grid_cells", "log_kt_bins")]
            np.testing.assert_allclose(values + [r["status"] == "ok"], data[case, mode][0],
                                       rtol=2e-10, atol=1e-14)
        for mode, model in (("photons", "covariant-low"), ("haissinski", "haissinski")):
            r = lowmc.sample_photons(legs, **bounds, samples=12, oversampling_factor=3,
                                     seed=123, grid=grid, model=model)
            np.testing.assert_allclose(np.column_stack((r["photons"], r["weights"])),
                                       data[case, mode], rtol=1e-11, atol=1e-14)
        for current, mode, proposal in (("leading-low", "leading", "logarithmic"),
                                        ("lichard", "lichard", "uniform-squared")):
            r = lowmc.sample_dielectrons(legs, mass=(.02, .2), qt=(.01, .2),
                                        rapidity=(-1, 1), phi=(.2, 5.9), samples=10,
                                        oversampling_factor=2, seed=234, current=current, proposal=proposal)
            np.testing.assert_allclose(
                np.column_stack((r["electrons"], r["positrons"], r["weights"])),
                data[case, mode], rtol=1e-11, atol=1e-14)
    legs = [lowmc.ChargedParticle((2, 1, 0, 0), 1)]
    assert not lowmc.integrate_photon_yield(legs, **bounds, model="haissinski")["charge_conserved"]
    with np.testing.assert_raises_regex(ValueError, "charges must balance"):
        lowmc.integrate_photon_yield(legs, **bounds)
    with np.testing.assert_raises_regex(ValueError, "requires unfactorized"):
        lowmc.integrate_photon_yield(legs, **bounds, model="haissinski", energy=(.05, .17))
    with np.testing.assert_raises(ValueError):
        lowmc.sample_photons(legs, **bounds, samples=2, seed=1, model="haissinski",
                             oversampling_factor=2**31 - 1)
    print("Python/C++ parity: all five events, both photon models and both pair proposals")


if __name__ == "__main__":
    check(sys.argv[1])
