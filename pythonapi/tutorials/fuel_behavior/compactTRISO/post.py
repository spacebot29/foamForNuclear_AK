"""
Post-processing for compactTRISO demonstrator.

Single-case mode (default):
    python post.py [--case compactTRISO]
    Produces two figures (irradiation + heating) with per-TRISO and compact curves.

Multi-case mode (Monte Carlo ensemble):
    python post.py --pattern "compactTRISO_run*"
    Produces one figure showing the compact total Cs release for every run,
    coloured by failure time, plus a mean curve.

Figure layout (single-case):
  Figure 1 — irradiation phase (0 … T_IRRAD_END)
  Figure 2 — heating phase (T_IRRAD_END … T_HEAT_END)
  Each shows:
    · TRISO-level Cs (intact groups, plasma colourmap, thin lines)
    · Failed TRISO Cs (dashed red)
    · Mean intact TRISO (black solid, thick)
    · Compact global FGR — thick navy dashed
"""

import argparse
import glob
import os

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

from case import (
    COMPACT_NR, COMPACT_NZ, COMPACT_RI, COMPACT_RO,
    T_IRRAD_END, T_HEAT_END, T_HEAT_DURATION,
    T_HOLD_1700_START,
    EFPD_IRRAD, TARGET_FIMA, T_IRRAD_K,
)

N_TRISO   = COMPACT_NR * COMPACT_NZ
S_PER_H   = 3600.0
_T_IRR_H  = T_IRRAD_END    / S_PER_H
_T_HEAT_H = T_HEAT_DURATION / S_PER_H


# ── Data readers ───────────────────────────────────────────────────────────────

def _read_dat(case_folder: str, fname: str) -> dict[str, np.ndarray] | None:
    """Read a space-separated .dat file with a '# Time col1 col2…' header."""
    pattern = os.path.join(case_folder, "postProcessing", "fpRelease", "*", fname)
    files = sorted(glob.glob(pattern),
                   key=lambda p: float(os.path.basename(os.path.dirname(p))))
    if not files:
        return None

    headers, rows = [], []
    with open(files[0]) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                headers = s.lstrip("#").split()
                continue
            parts = s.split()
            if len(parts) >= 2:
                rows.append([float(x) for x in parts])

    if not rows:
        return None
    arr = np.array(rows)
    result = {"Time": arr[:, 0]}
    for i, h in enumerate(headers[1:], start=1):
        if i < arr.shape[1]:
            result[h] = arr[:, i]
    return result


def _read_failure_time(case_folder: str) -> float | None:
    """Return failure time [s] from couplingDict, or None."""
    cd_path = os.path.join(case_folder, "constant", "couplingDict")
    if not os.path.exists(cd_path):
        return None
    with open(cd_path) as f:
        for line in f:
            if "failureTimes" in line and "(" in line:
                try:
                    return float(line.split("(")[1].split(")")[0].split()[0])
                except (IndexError, ValueError):
                    pass
    return None


def _phase_mask(t_h: np.ndarray, phase: str) -> np.ndarray:
    if phase == "irr":
        return t_h <= _T_IRR_H
    return t_h >= _T_IRR_H


def _t_plot(t_h: np.ndarray, mask: np.ndarray, phase: str) -> np.ndarray:
    t = t_h[mask]
    return t if phase == "irr" else t - _T_IRR_H


# ── Single-case plots ──────────────────────────────────────────────────────────

def post(case_folder: str = "compactTRISO") -> None:
    failure_h = None
    ft = _read_failure_time(case_folder)
    if ft is not None:
        failure_h = ft / S_PER_H
    failure_heat_h = (failure_h - _T_IRR_H) if failure_h is not None else None

    cmap = plt.cm.plasma
    dr   = (COMPACT_RO - COMPACT_RI) / COMPACT_NR
    radii = [COMPACT_RI + (ir + 0.5) * dr
             for ir in range(COMPACT_NR) for _ in range(COMPACT_NZ)]

    triso_series = []
    all_times, all_cs = None, []
    for k in range(N_TRISO):
        data = _read_dat(case_folder, f"fpRelease_triso_{k}.dat")
        if data is None or "Cs" not in data:
            continue
        t_h = data["Time"] / S_PER_H
        cs  = data["Cs"]
        colour = cmap((radii[k] - COMPACT_RI) / (COMPACT_RO - COMPACT_RI))
        triso_series.append((t_h, cs, colour))
        if all_times is None:
            all_times = t_h
        all_cs.append(cs)

    mean_cs = np.mean(all_cs, axis=0) if all_cs else None

    failed_series = []
    for k in range(N_TRISO):
        data = _read_dat(case_folder, f"fpRelease_failed_triso_{k}.dat")
        if data is None or "Cs" not in data:
            continue
        failed_series.append((data["Time"] / S_PER_H, data["Cs"]))

    compact_data = _read_dat(case_folder, "fpRelease_compact.dat")

    def draw_phase(ax, phase: str):
        for t_h, cs, colour in triso_series:
            mask = _phase_mask(t_h, phase)
            ax.plot(_t_plot(t_h, mask, phase), cs[mask],
                    color=colour, lw=0.8, alpha=0.5)

        for idx, (t_h, cs) in enumerate(failed_series):
            mask = _phase_mask(t_h, phase)
            label = "Failed TRISO" if idx == 0 else None
            ax.plot(_t_plot(t_h, mask, phase), cs[mask],
                    color="tomato", lw=1.4, ls="--", alpha=0.85, label=label)

        # if mean_cs is not None and all_times is not None:
        #     mask = _phase_mask(all_times, phase)
        #     ax.plot(_t_plot(all_times, mask, phase), mean_cs[mask],
        #             color="black", lw=2.0, label="Mean TRISO (intact groups)")

        if compact_data is not None and "TotalCs" in compact_data:
            t_h_c = compact_data["Time"] / S_PER_H
            mask  = _phase_mask(t_h_c, phase)
            ax.plot(_t_plot(t_h_c, mask, phase), compact_data["TotalCs"][mask],
                    color="navy", lw=2.2, ls=(0, (4, 2)),
                    label="Compact global FGR  (boundary / all kernels)")

        if phase == "heat" and failure_heat_h is not None:
            ax.axvline(failure_heat_h, color="darkred", ls=":", lw=1.5,
                       label=f"Failure  ({failure_heat_h:.0f} h into heating)")

        ax.set_yscale("log")
        ax.set_ylim(1e-12, 1.0)
        ax.grid(True, alpha=0.25, which="both")
        ax.legend(fontsize=8, loc="upper left")

    os.makedirs("figures", exist_ok=True)

    fig1, ax1 = plt.subplots(figsize=(8, 5))
    fig1.suptitle(
        f"compactTRISO — Cs release  |  irradiation"
        f"  ({EFPD_IRRAD} efpd at {T_IRRAD_K-273.15:.0f}°C,  {TARGET_FIMA*100:.1f}% FIMA,  HRB-22 Test 3)",
        fontsize=10,
    )
    draw_phase(ax1, "irr")
    ax1.set_xlim(0, _T_IRR_H)
    ax1.set_xlabel("Time  [h]", fontsize=9)
    ax1.set_ylabel("Cs release fraction  [−]", fontsize=9)

    sm = plt.cm.ScalarMappable(
        cmap=cmap,
        norm=matplotlib.colors.Normalize(vmin=COMPACT_RI * 1e3, vmax=COMPACT_RO * 1e3),
    )
    sm.set_array([])
    fig1.colorbar(sm, ax=ax1, pad=0.02).set_label("Radial position  [mm]", fontsize=8)

    out1 = os.path.join("figures", "fpRelease_irradiation.png")
    fig1.savefig(out1, dpi=150, bbox_inches="tight")
    print(f"Figure → {out1}")

    fig2, ax2 = plt.subplots(figsize=(8, 5))
    fig2.suptitle(
        f"compactTRISO — Cs release  |  heating  "
        f"(Case 7a: 20°C → 1650°C → 1700°C,  {_T_HEAT_H:.0f} h total)",
        fontsize=10,
    )
    draw_phase(ax2, "heat")
    ax2.set_xlim(0, _T_HEAT_H)
    ax2.set_xlabel("Time after start of heating  [h]", fontsize=9)
    ax2.set_ylabel("Cs release fraction  [−]", fontsize=9)

    sm2 = plt.cm.ScalarMappable(
        cmap=cmap,
        norm=matplotlib.colors.Normalize(vmin=COMPACT_RI * 1e3, vmax=COMPACT_RO * 1e3),
    )
    sm2.set_array([])
    fig2.colorbar(sm2, ax=ax2, pad=0.02).set_label("Radial position  [mm]", fontsize=8)

    out2 = os.path.join("figures", "fpRelease_heating.png")
    fig2.savefig(out2, dpi=150, bbox_inches="tight")
    print(f"Figure → {out2}")

    plt.show()


# ── Multi-case ensemble plot ───────────────────────────────────────────────────

def post_multi(case_dirs: list[str]) -> None:
    """
    Two figures (irradiation + heating) showing compact TotalCs for all runs.
    Curves are coloured by absolute failure time (from t=0); mean overlaid.
    """
    runs = []   # list of (t_fail_abs_h, t_h, total_cs)
    for folder in sorted(case_dirs):
        data = _read_dat(folder, "fpRelease_compact.dat")
        if data is None or "TotalCs" not in data:
            print(f"  (skipping {folder}: no compact data)")
            continue
        t_h = data["Time"] / S_PER_H
        cs  = data["TotalCs"]
        if cs.size == 0:
            continue
        ft = _read_failure_time(folder)
        t_fail_abs_h = ft / S_PER_H if ft is not None else None
        runs.append((t_fail_abs_h, t_h, cs))

    if not runs:
        print("No compact data found in any case folder.")
        return

    # Shared colourmap: absolute failure time from t=0
    fail_times = [r[0] for r in runs if r[0] is not None]
    t_min = min(fail_times) if fail_times else 0.0
    t_max = max(fail_times) if fail_times else _T_IRR_H + _T_HEAT_H
    norm  = matplotlib.colors.Normalize(vmin=t_min, vmax=max(t_max, t_min + 1))
    # Clip plasma before its bright-yellow tip so late-failure curves stay readable.
    cmap  = matplotlib.colors.LinearSegmentedColormap.from_list(
        "plasma_c", plt.cm.plasma(np.linspace(0, 0.85, 256))
    )

    def _colorbar(fig, ax):
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cb = fig.colorbar(sm, ax=ax, pad=0.02)
        cb.set_label("Failure time from start of irradiation  [h]", fontsize=9)
        # Mark the irradiation/heating boundary on the colorbar
        if t_min < _T_IRR_H < t_max:
            frac = (_T_IRR_H - t_min) / (t_max - t_min)
            cb.ax.axhline(frac, color="white", lw=1.5, ls="--")

    def _draw_multi(ax, phase: str):
        xlim  = (0, _T_IRR_H) if phase == "irr" else (0, _T_HEAT_H)
        t_ref = 0.0           if phase == "irr" else _T_IRR_H
        t_common = np.linspace(*xlim, 2000)
        cs_all = []

        for t_fail_abs_h, t_h, cs in runs:
            mask  = _phase_mask(t_h, phase)
            t_loc = _t_plot(t_h, mask, phase)
            cs_m  = cs[mask]
            if cs_m.size == 0:
                continue

            color = cmap(norm(t_fail_abs_h)) if t_fail_abs_h is not None else "grey"
            ax.plot(t_loc, cs_m, color=color, lw=1.0, alpha=0.7)

            # Mark failure time if it falls in this phase window
            if t_fail_abs_h is not None:
                t_loc_fail = t_fail_abs_h - t_ref
                if xlim[0] <= t_loc_fail <= xlim[1]:
                    ax.axvline(t_loc_fail, color=color, lw=0.7, ls=":", alpha=0.6)

            cs_i = np.interp(t_common, t_loc, cs_m, left=cs_m[0], right=cs_m[-1])
            cs_all.append(cs_i)

        # if cs_all:
        #     ax.plot(t_common, np.mean(cs_all, axis=0), color="black", lw=2.2,
        #             label=f"Mean  (n={len(cs_all)} runs)")

        ax.set_yscale("log")
        ax.set_ylim(1e-12, 1.0)
        ax.set_xlim(*xlim)
        ax.grid(True, alpha=0.25, which="both")
        # ax.legend(fontsize=8, loc="upper left")

    os.makedirs("figures", exist_ok=True)
    title_base = (
        f"compactTRISO — Compact total Cs release  |  {len(runs)} Monte Carlo runs\n"
        f"{EFPD_IRRAD} efpd,  {TARGET_FIMA*100:.1f}% FIMA  —  colour = failure time"
    )

    fig1, ax1 = plt.subplots(figsize=(9, 5))
    fig1.suptitle(title_base + "  |  irradiation phase", fontsize=10)
    _draw_multi(ax1, "irr")
    ax1.set_xlabel("Time  [h]", fontsize=9)
    ax1.set_ylabel("Compact total Cs release fraction  [−]", fontsize=9)
    _colorbar(fig1, ax1)
    out1 = os.path.join("figures", "fpRelease_multi_irradiation.png")
    fig1.savefig(out1, dpi=150, bbox_inches="tight")
    print(f"Figure → {out1}")

    fig2, ax2 = plt.subplots(figsize=(9, 5))
    fig2.suptitle(title_base + "  |  heating phase", fontsize=10)
    _draw_multi(ax2, "heat")
    ax2.set_xlabel("Time after start of heating  [h]", fontsize=9)
    ax2.set_ylabel("Compact total Cs release fraction  [−]", fontsize=9)
    _colorbar(fig2, ax2)
    out2 = os.path.join("figures", "fpRelease_multi_heating.png")
    fig2.savefig(out2, dpi=150, bbox_inches="tight")
    print(f"Figure → {out2}")

    plt.show()


# ── CLI ────────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Post-process compactTRISO results.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--case", default="compactTRISO",
        help="Single case folder (default: compactTRISO)",
    )
    parser.add_argument(
        "--pattern", nargs="+", default=None, metavar="GLOB",
        help="One or more glob patterns for Monte Carlo ensemble, "
             "e.g. 'compactTRISO_irr_run*' 'compactTRISO_heat_run*'",
    )
    args = parser.parse_args()

    if args.pattern is not None:
        import glob as _glob
        case_dirs = []
        for pat in args.pattern:
            case_dirs.extend(_glob.glob(pat))
        case_dirs = sorted(set(d for d in case_dirs if os.path.isdir(d)))
        if not case_dirs:
            print(f"No directories matched patterns {args.pattern}")
        else:
            print(f"Found {len(case_dirs)} case(s): {sorted(case_dirs)}")
            post_multi(case_dirs)
    else:
        post(args.case)
