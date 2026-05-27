"""
Build and run compactTRISO cases — single run or Monte Carlo ensemble.

Single run (default folder compactTRISO/):
    python run.py [--cores N] [--seed S] [--failure-time T] [--failure-count C]

Monte Carlo ensemble (N runs in compactTRISO_run000/, …):
    python run.py --n-runs N [--cores N] [--failure-count C]
    Each run gets a random seed and a random failure time sampled uniformly
    across the full irradiation + heating window.  Failure during irradiation
    means the compact matrix accumulates Cs for the remaining irradiation efpd
    PLUS the full heating test — the worst-case pathway for compact-level release.

Post-process ensemble:
    python post.py --pattern "compactTRISO_run*"
"""

import argparse
import os
import random
import subprocess
import sys

from case import build_case, T_IRRAD_END, T_HEAT_END, T_HOLD_1700_START

# Failure-time sampling windows
_T_IRR_FAIL_MIN  = 0.10 * T_IRRAD_END          # ~214 h into irradiation (~9 efpd)
_T_IRR_FAIL_MAX  = T_IRRAD_END - 10 * 3600     # 10 h before end of irradiation
_T_HEAT_FAIL_MIN = T_HOLD_1700_START            # start of 1700°C hold
_T_HEAT_FAIL_MAX = T_HEAT_END - 10 * 3600      # 10 h before end of heating


def _execute(case_folder: str, cores: int) -> None:
    subprocess.run(["./Allrun"], cwd=case_folder, check=True)
    if cores > 1:
        subprocess.run(
            [
                "decomposePar", "-allRegions",
                "-decomposeParDict", "system/decomposeParDict",
                "-force",
            ],
            cwd=case_folder, check=True,
        )
        subprocess.run(
            ["mpirun", "-np", str(cores), "offbeatCompactTRISO", "-parallel"],
            cwd=case_folder, check=True,
        )
    else:
        subprocess.run(["offbeatCompactTRISO"], cwd=case_folder, check=True)


def _run_one(
    case_folder: str,
    cores: int,
    seed: int,
    failure_time: float,
    failure_count: int,
    run_idx: int,
    n_runs: int,
) -> None:
    header = f"Run {run_idx + 1}/{n_runs}"
    print(f"\n{'=' * 60}")
    print(f"{header}  folder={case_folder}")
    print(f"  seed={seed}  t_fail={failure_time / 3600:.1f} h  n_fail={failure_count}")
    print(f"{'=' * 60}\n")

    build_case(
        case_folder,
        failure_events=[(failure_count, failure_time)],
        n_cores=cores,
        random_seed=seed,
    )
    _execute(case_folder, cores)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Build and run compactTRISO cases.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--cores", type=int, default=1,
        help="MPI ranks per case (default: 1 = serial)",
    )
    parser.add_argument(
        "--n-runs", type=int, default=1,
        help="Number of Monte Carlo runs (default: 1)",
    )
    parser.add_argument(
        "--failure-count", type=int, default=1,
        help="Real TRISO particles failing (default: 1, matching HRB-22 Test 3 observation)",
    )
    parser.add_argument(
        "--failure-time", type=float, default=None,
        help="Fixed failure time [s] (overrides --phase sampling)",
    )
    parser.add_argument(
        "--phase", choices=["irr", "heat", "both"], default="heat",
        help=(
            "Phase to sample failure time from (default: heat).\n"
            "  irr:  uniform in [~9 efpd, end of irradiation]\n"
            "  heat: uniform in [start of 1700°C hold, end of heating]\n"
            "  both: uniform over the entire mission window"
        ),
    )
    parser.add_argument(
        "--seed", type=int, default=None,
        help="Fixed random seed (default: random each run)",
    )
    parser.add_argument(
        "--case", default=None,
        help="Case folder override (default: compactTRISO for single run, "
             "compactTRISO_runNNN for ensemble)",
    )
    args = parser.parse_args()

    if args.n_runs < 1:
        parser.error("--n-runs must be ≥ 1")

    # Determine sampling window
    if args.phase == "irr":
        _t_lo, _t_hi = _T_IRR_FAIL_MIN,  _T_IRR_FAIL_MAX
    elif args.phase == "heat":
        _t_lo, _t_hi = _T_HEAT_FAIL_MIN, _T_HEAT_FAIL_MAX
    else:  # both
        _t_lo, _t_hi = _T_IRR_FAIL_MIN,  _T_HEAT_FAIL_MAX

    for i in range(args.n_runs):
        seed = args.seed if args.seed is not None else random.randrange(2**31)
        t_fail = (
            args.failure_time
            if args.failure_time is not None
            else random.uniform(_t_lo, _t_hi)
        )

        if args.case is not None:
            folder = args.case
        elif args.n_runs == 1:
            folder = "compactTRISO"
        else:
            folder = f"compactTRISO_{args.phase}_run{i:03d}"

        _run_one(
            folder, args.cores, seed, t_fail, args.failure_count, i, args.n_runs
        )
