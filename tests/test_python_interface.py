"""Smoke and parity checks against a locally built LowMC C++ executable."""

import argparse
from pathlib import Path
import subprocess
import sys

import numpy as np

import lowmc


ROOT = Path(__file__).resolve().parents[1]


def output_fields(command):
    output = subprocess.check_output(command, text=True)
    return dict(line.split("=", 1) for line in output.splitlines() if "=" in line)


def check_basic_example(cpp_example):
    python = output_fields([
        sys.executable, str(ROOT / "examples/basic/generate_weighted_dielectrons.py"),
    ])
    cpp = output_fields([cpp_example])
    assert python.keys() == cpp.keys()
    for name in python:
        np.testing.assert_allclose(
            np.fromstring(python[name], sep=" "), np.fromstring(cpp[name], sep=" "),
            rtol=1e-11, atol=1e-14, err_msg=name,
        )


def check_sampling():
    particles = [
        lowmc.ChargedParticle((2.0, 1.0, 0.0, 0.0), 1.0),
        lowmc.ChargedParticle((2.0, -1.0, 0.0, 0.0), -1.0),
    ]
    photon_options = dict(kt=(0.01, 0.2), eta=(-1, 1), samples=32, seed=12345)
    photon = lowmc.sample_photons(particles, **photon_options)
    photons, weights = photon["photons"], photon["weights"]
    assert photons.shape == (32, 4) and weights.shape == (32,)
    assert np.isfinite(weights).all() and (weights >= 0).all() and weights.sum() > 0
    np.testing.assert_allclose(photons[:, 0], np.linalg.norm(photons[:, 1:], axis=1))
    full = lowmc.sample_photons(particles, model="haissinski", **photon_options)
    # Round-off in equivalent densities can break adaptive grid ties differently.
    full_weights = full["weights"]
    assert np.isfinite(full_weights).all() and (full_weights >= 0).all()
    yield_difference = abs(full_weights.sum() - weights.sum())
    combined_error = np.sqrt(
        weights.size * (weights.var(ddof=1) + full_weights.var(ddof=1))
    )
    assert yield_difference <= 5 * combined_error
    assert full["charge_conserved"]
    partial = lowmc.sample_photons(particles[:1], model="haissinski", **photon_options)
    assert not partial["charge_conserved"] and partial["net_charge"] == 1.0
    assert np.isfinite(partial["weights"]).all() and (partial["weights"] > 0).all()
    with np.testing.assert_raises_regex(ValueError, "charges must balance"):
        lowmc.sample_photons(particles[:1], **photon_options)

    options = dict(mass=(0.02, 0.2), qt=(0, 0.2), rapidity=(-1, 1), samples=32, seed=12345)
    leading = lowmc.sample_dielectrons(particles, **options)
    lichard = lowmc.sample_dielectrons(particles, current="lichard", **options)
    np.testing.assert_array_equal(leading["electrons"], lichard["electrons"])
    np.testing.assert_array_equal(leading["positrons"], lichard["positrons"])
    assert np.max(np.abs(leading["weights"] - lichard["weights"])) > 0
    for result in (leading, lichard):
        assert result["weights"].shape == (32,)
        assert np.isfinite(result["weights"]).all() and (result["weights"] >= 0).all()
        for daughter in (result["electrons"], result["positrons"]):
            assert daughter.shape == (32, 4)
            mass2 = daughter[:, 0] ** 2 - np.sum(daughter[:, 1:] ** 2, axis=1)
            np.testing.assert_allclose(mass2, 0.00051099895000**2, rtol=1e-8)

    with np.testing.assert_raises_regex(ValueError, "charges must balance"):
        lowmc.sample_dielectrons(particles[:1], **options)
    with np.testing.assert_raises_regex(ValueError, "samples must be positive"):
        lowmc.sample_dielectrons(particles, **(options | {"samples": 0}))


def check_pythia(cpp_diagnostic):
    import pythia8

    pythia = pythia8.Pythia("", False)
    for setting in (
        "Print:quiet = on", "Beams:idA = 2212", "Beams:idB = 2212", "Beams:eCM = 13000.",
        "SoftQCD:nonDiffractive = on", "Random:setSeed = on", "Random:seed = 12345",
    ):
        pythia.readString(setting)
    assert pythia.init()
    for _ in range(20):
        if pythia.next():
            break
    else:
        raise AssertionError("PYTHIA failed to generate an event")

    particles = lowmc.from_pythia(pythia.event)
    photons = lowmc.sample_photons(
        particles, kt=(0.002, 0.2), eta=(-5.0, 5.0), samples=1000, seed=12345,
    )
    output = subprocess.check_output([
        cpp_diagnostic, "--mode", "softqcd", "--events", "1", "--samples", "1000",
    ], text=True)
    row = next(line for line in output.splitlines() if line.startswith("event_index="))
    cpp = dict(token.split("=", 1) for token in row.split())
    incoming = sum(particle.incoming for particle in particles)
    assert incoming == int(cpp["selected_incoming_charged"])
    assert len(particles) - incoming == int(cpp["selected_outgoing_charged"])
    assert sum(p.charge * (-1 if p.incoming else 1) for p in particles) == 0
    np.testing.assert_allclose(photons["weights"].sum(), float(cpp["mean_weight"]), rtol=5e-6)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpp-example", required=True)
    parser.add_argument("--pythia-diagnostic")
    args = parser.parse_args()
    check_sampling()
    check_basic_example(args.cpp_example)
    if args.pythia_diagnostic:
        check_pythia(args.pythia_diagnostic)
