"""Integrate the expected photon yield of a transverse charged-pion dipole."""

import math

import lowmc


p = 10.0
energy = math.hypot(0.13957039, p)
legs = [
    lowmc.ChargedParticle((energy, 0.0, p, 0.0), charge=+1),
    lowmc.ChargedParticle((energy, 0.0, -p, 0.0), charge=-1),
]
window = dict(kt=(0.002, 0.2), eta=(-5, 5), grid=lowmc.GridConfig(refinement_levels=7))
for name, options in (
    ("factorized", {}),
    ("energy_window", dict(method="adaptive", energy=(0.02, 0.1), log_kt_bins=16)),
):
    result = lowmc.integrate_photon_yield(legs, **window, **options)
    print(name, *(f"{key}={result[key]}" for key in ("lambda_L", "lambda_L_minus_1", "delta_L", "status")))
