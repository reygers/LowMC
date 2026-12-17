"""Low photon and dielectron sampling and real-photon yield integration."""

from ._core import (
    ChargedParticle,
    GridConfig,
    _select_pythia_particles,
    integrate_photon_yield,
    sample_dielectrons,
    sample_photons,
)

__all__ = [
    "ChargedParticle", "GridConfig", "from_pythia", "integrate_photon_yield",
    "sample_dielectrons", "sample_photons",
]


def from_pythia(event):
    """Copy the charged beams and final particles from a PYTHIA 8 event."""
    size = event.size()
    if size < 3:
        raise ValueError("expected a generated PYTHIA event with beam entries")
    candidates = []
    # Entry 0 is the event summary and entries 1 and 2 are the beams.
    for index in range(1, size):
        particle = event[index]
        incoming = index in (1, 2)
        if incoming or particle.isFinal():
            momentum = (particle.e(), particle.px(), particle.py(), particle.pz())
            candidates.append((momentum, particle.id(), index, incoming))
    return _select_pythia_particles(candidates)
