"""Compare the language examples with the native HepMC3 afterburner tools."""

import argparse
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "adapters/hepmc3/tests/fixtures/charge_conserving_event.hepmc3"


def run(command):
    subprocess.run([str(value) for value in command], check=True, capture_output=True, text=True)


def check(tool_dir, julia=None):
    with tempfile.TemporaryDirectory(prefix="lowmc-event-record-parity-") as directory:
        out = Path(directory)
        python = [sys.executable, ROOT / "examples/advanced/hepmc3_afterburner.py",
                  "--tool-dir", tool_dir, "--input", FIXTURE]
        julia_base = [julia, "--startup-file=no",
                      ROOT / "examples/advanced/hepmc3_afterburner.jl", tool_dir, FIXTURE]
        photon_options = ["--kt-min", ".003", "--kt-max", ".17",
                          "--eta-min", "-4", "--eta-max", "4", "--phi-min", "0.1",
                          "--phi-max", "6.1", "--multiplicity-seed", "2", "--shape-seed", "67890",
                          "--enhancement-factor", "10", "--failure-policy", "skip",
                          "--atomic-output", "--min-shape-trials", "1000",
                          "--shape-trials-per-photon", "200", "--max-events", "1"]
        pair_options = ["--mass", ".01", ".15", "--qt", "0", ".2", "--rapidity", "-1", "1",
                        "--current", "lichard", "--seed", "12345",
                        "--enhancement-factor", "10000000", "--max-proposals", "1000000"]
        for mode, executable, filename, options in (
            ("photons", "lowmc_hepmc3_afterburner_diagnostic", "charge_conserving_with_lowmc.hepmc3", photon_options),
            ("dielectrons", "lowmc_hepmc3_dielectron_afterburner",
             "charge_conserving_with_lowmc_dielectrons.hepmc3", pair_options),
        ):
            direct = out / (mode + "-direct.hepmc3")
            if mode == "photons":
                run([tool_dir / executable, *options, FIXTURE, direct])
            else:
                run([tool_dir / executable, FIXTURE, direct, *options])
            python_output = out / (mode + "-python")
            run([*python, "--output-dir", python_output, "--mode", mode, *options])
            assert (python_output / filename).read_bytes() == direct.read_bytes(), mode
            if julia:
                julia_output = out / (mode + "-julia")
                run([*julia_base, julia_output, "--mode", mode, *options])
                assert (julia_output / filename).read_bytes() == direct.read_bytes(), mode
        print("HepMC3 output matches the C++ afterburners byte for byte.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool-dir", type=Path, required=True)
    parser.add_argument("--julia")
    args = parser.parse_args()
    check(args.tool_dir, args.julia)
