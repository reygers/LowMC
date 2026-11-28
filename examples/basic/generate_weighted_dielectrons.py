"""The same charged event, configuration, and output as the C++ example."""

from math import sqrt

import lowmc


def main():
    pion_mass = 0.13957039
    momentum = 10.0
    energy = sqrt(momentum * momentum + pion_mass * pion_mass)
    particles = [
        lowmc.ChargedParticle((energy, 0.0, momentum, 0.0), +1.0),
        lowmc.ChargedParticle((energy, 0.0, -momentum, 0.0), -1.0),
    ]
    result = lowmc.sample_dielectrons(
        particles, mass=(0.002, 0.3), qt=(0.002, 0.2), rapidity=(-1.0, 1.0),
        samples=1000, seed=12345, current="leading-low",
    )

    weights = result["weights"]
    print("Example: generate weighted soft dielectrons")
    print(f"selected_particles={len(particles)}")
    print(f"weighted_dielectrons={len(weights)}")
    print(f"event_yield_estimate={weights.sum():.17g}")
    print("first_electron=" + " ".join(f"{value:.17g}" for value in result["electrons"][0]))
    print("first_positron=" + " ".join(f"{value:.17g}" for value in result["positrons"][0]))
    print(f"first_pair_weight={weights[0]:.17g}")


if __name__ == "__main__":
    main()
