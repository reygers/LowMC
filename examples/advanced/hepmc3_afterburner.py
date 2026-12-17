#!/usr/bin/env python3
"""Run the LowMC HepMC3 afterburner example."""

from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
from pathlib import Path


def default_tool_dir() -> Path:
    script = Path(__file__).resolve()
    if (script.parent / "charge_conserving_event.hepmc3").is_file():
        # <prefix>/share/lowmc/examples/hepmc3/hepmc3_afterburner.py
        return script.parents[4] / "bin"
    build_dir = Path(os.environ.get("LOWMC_BUILD_DIR", script.parents[2] / "build"))
    return build_dir / "adapters" / "hepmc3"


def parse_args() -> argparse.Namespace:
    script = Path(__file__).resolve()
    fixture = script.parent / "charge_conserving_event.hepmc3"
    if not fixture.is_file():
        fixture = (script.parents[2] / "adapters/hepmc3/tests/fixtures"
                   / "charge_conserving_event.hepmc3")
    parser = argparse.ArgumentParser(
        description="Run the LowMC HepMC3 afterburner example."
    )
    parser.add_argument(
        "--mode", choices=("photons", "dielectrons"), default="photons",
        help="radiation to append (default: photons)",
    )
    parser.add_argument(
        "--tool-dir",
        type=Path,
        default=default_tool_dir(),
        help="directory containing the installed HepMC3 LowMC command-line tools",
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=fixture,
        help="read-only HepMC3 fixture or input file",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("lowmc-hepmc3-example-output"),
        help="directory where the example output file is written",
    )
    parser.add_argument(
        "--enhancement-factor",
        type=float,
        help="example count enhancement (default: 10 for photons, 1e7 for dielectrons)",
    )
    parser.add_argument("--mass", type=float, nargs=2, default=(0.01, 0.15),
                        metavar=("MIN", "MAX"), help="dielectron mass window in GeV")
    parser.add_argument("--qt", type=float, nargs=2, default=(0.0, 0.2),
                        metavar=("MIN", "MAX"), help="dielectron transverse-momentum window in GeV")
    parser.add_argument("--rapidity", type=float, nargs=2, default=(-1.0, 1.0),
                        metavar=("MIN", "MAX"), help="dielectron rapidity window")
    parser.add_argument("--current", choices=("leading-low", "lichard"), default="leading-low",
                        help="dielectron current (default: leading-low)")
    parser.add_argument("--seed", type=int, default=12345, help="dielectron random seed")
    parser.add_argument("--max-proposals", type=int, default=1000000,
                        help="dielectron proposal budget per event")
    parser.add_argument("--kt-min", type=float, default=0.002)
    parser.add_argument("--kt-max", type=float, default=0.2)
    parser.add_argument("--eta-min", type=float, default=-5.0)
    parser.add_argument("--eta-max", type=float, default=5.0)
    parser.add_argument("--phi-min", type=float, default=0.0)
    parser.add_argument("--phi-max", type=float, default=2 * math.pi)
    parser.add_argument("--failure-policy", choices=("fail", "skip"), default="fail")
    parser.add_argument("--max-events", type=int, help="limit photon-mode input events")
    parser.add_argument("--multiplicity-seed", type=int, default=2)
    parser.add_argument("--shape-seed", type=int, default=67890)
    parser.add_argument("--min-shape-trials", type=int, default=1000)
    parser.add_argument("--shape-trials-per-photon", type=int, default=200)
    atomic = parser.add_mutually_exclusive_group()
    atomic.add_argument("--atomic-output", action="store_false", dest="no_atomic_output",
                        help="publish photon output only after success (default)")
    atomic.add_argument(
        "--no-atomic-output",
        action="store_true",
        help=(
            "use the diagnostic afterburner's streaming output mode instead of "
            "the example default --atomic-output mode"
        ),
    )
    parser.set_defaults(no_atomic_output=False)
    args = parser.parse_args()
    if args.mode == "dielectrons":
        if args.no_atomic_output:
            parser.error("dielectron output always uses atomic publication")
        if args.failure_policy != "fail" or args.max_events is not None:
            parser.error("failure-policy skip and max-events are photon-mode options")
    if args.enhancement_factor is None:
        args.enhancement_factor = 10.0 if args.mode == "photons" else 1e7
    return args


def run_command(command: list[str]) -> str:
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        if result.stdout:
            print(result.stdout, file=sys.stdout, end="")
        if result.stderr:
            print(result.stderr, file=sys.stderr, end="")
        raise subprocess.CalledProcessError(result.returncode, command)
    if result.stderr:
        print(result.stderr, file=sys.stderr, end="")
    return result.stdout


def require_file(path: Path, description: str) -> None:
    if not path.is_file():
        raise FileNotFoundError(f"{description} not found: {path}")


def main() -> int:
    args = parse_args()
    require_file(args.input, "input HepMC3 file")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.mode == "dielectrons":
        afterburner = args.tool_dir / "lowmc_hepmc3_dielectron_afterburner"
        output_path = args.output_dir / "charge_conserving_with_lowmc_dielectrons.hepmc3"
    else:
        afterburner = args.tool_dir / "lowmc_hepmc3_afterburner_diagnostic"
        output_path = args.output_dir / "charge_conserving_with_lowmc.hepmc3"
    require_file(afterburner, "afterburner executable")
    if output_path.exists() and output_path.samefile(args.input):
        raise ValueError("the output must differ from the input HepMC3 file")

    print(f"tool_dir={args.tool_dir}")
    print(f"input={args.input}")
    print(f"output={output_path}")
    print(f"mode={args.mode}")

    if args.mode == "dielectrons":
        command = [
            str(afterburner), str(args.input), str(output_path),
            "--mass", *(str(value) for value in args.mass),
            "--qt", *(str(value) for value in args.qt),
            "--rapidity", *(str(value) for value in args.rapidity),
            "--current", args.current,
            "--enhancement-factor", str(args.enhancement_factor),
            "--seed", str(args.seed),
            "--max-proposals", str(args.max_proposals),
        ]
        print("running_afterburner=1")
        print(run_command(command), end="")
        return 0

    summary = args.tool_dir / "lowmc_hepmc3_output_summary_diagnostic"
    require_file(summary, "summary executable")
    afterburner_command = [
        str(afterburner),
        "--multiplicity-seed",
        str(args.multiplicity_seed),
        "--shape-seed",
        str(args.shape_seed),
        "--min-shape-trials",
        str(args.min_shape_trials),
        "--shape-trials-per-photon",
        str(args.shape_trials_per_photon),
        "--enhancement-factor",
        f"{args.enhancement_factor:.17g}",
        "--kt-min", str(args.kt_min), "--kt-max", str(args.kt_max),
        "--eta-min", str(args.eta_min), "--eta-max", str(args.eta_max),
        "--phi-min", str(args.phi_min), "--phi-max", str(args.phi_max),
        "--failure-policy", args.failure_policy,
        str(args.input),
        str(output_path),
    ]
    if args.max_events is not None:
        afterburner_command[1:1] = ["--max-events", str(args.max_events)]
    if not args.no_atomic_output:
        afterburner_command.insert(1, "--atomic-output")
    summary_command = [str(summary), str(output_path)]

    print(f"atomic_output={0 if args.no_atomic_output else 1}")
    print("running_afterburner=1")
    afterburner_output = run_command(afterburner_command)
    print(afterburner_output, end="")
    print("running_summary=1")
    summary_output = run_command(summary_command)
    print(summary_output, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
