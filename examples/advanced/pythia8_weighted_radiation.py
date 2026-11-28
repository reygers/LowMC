"""Generate PYTHIA 8 events and fill weighted Low photon and dielectron histograms."""

import numpy as np

import lowmc

try:
    import pythia8
except ModuleNotFoundError as error:
    if error.name != "pythia8":
        raise
    import pythia8mc as pythia8


def main():
    pythia = pythia8.Pythia("", False)
    for setting in (
        "Print:quiet = on",
        "Beams:idA = 2212",
        "Beams:idB = 2212",
        "Beams:eCM = 13000.",
        "SoftQCD:nonDiffractive = on",
        "Random:setSeed = on",
        "Random:seed = 12345",
    ):
        pythia.readString(setting)
    if not pythia.init():
        raise RuntimeError("PYTHIA initialization failed")

    photon_edges = np.geomspace(0.002, 0.2, 9)
    mass_edges = np.linspace(0.15, 0.60, 10)
    photon_hist = np.zeros(len(photon_edges) - 1)
    mass_hist = np.zeros(len(mass_edges) - 1)
    events = 0
    for attempt in range(100):
        if not pythia.next():
            continue
        particles = lowmc.from_pythia(pythia.event)
        photons = lowmc.sample_photons(
            particles, kt=(photon_edges[0], photon_edges[-1]), eta=(-0.8, 0.8),
            samples=2000, seed=10000 + attempt,
        )
        pairs = lowmc.sample_dielectrons(
            particles, mass=(mass_edges[0], mass_edges[-1]), qt=(0.0, 1.0),
            rapidity=(-0.8, 0.8), current="lichard", samples=2000, seed=20000 + attempt,
        )

        photon_pt = np.hypot(photons["photons"][:, 1], photons["photons"][:, 2])
        pair = pairs["electrons"] + pairs["positrons"]
        mass = np.sqrt(pair[:, 0] ** 2 - np.sum(pair[:, 1:] ** 2, axis=1))
        photon_hist += np.histogram(photon_pt, bins=photon_edges, weights=photons["weights"])[0]
        mass_hist += np.histogram(mass, bins=mass_edges, weights=pairs["weights"])[0]
        events += 1
        if events == 10:
            break
    if events < 10:
        raise RuntimeError("PYTHIA produced fewer than ten events in 100 attempts")

    # Each generated event in this example has equal weight.
    print(f"events={events}")
    print("Photon pT bin edges [GeV]", photon_edges)
    print("Photons per event per bin", photon_hist / events)
    print("Dielectron mass bin edges [GeV]", mass_edges)
    print("Pairs per event per bin", mass_hist / events)


if __name__ == "__main__":
    main()
