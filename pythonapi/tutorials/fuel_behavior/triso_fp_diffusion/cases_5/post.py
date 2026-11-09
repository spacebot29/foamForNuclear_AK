"""
Post-processing for IAEA HTGR FP diffusion benchmark case 5 (Cs + Ag,
cyclic irradiation then optional post-irradiation heating).

Usage
-----
    python post.py                    # case_5b and case_5b_1250
    python post.py case_5b            # explicit

Two reference-figure overlays are produced:
  1. Irradiation 0–24 000 h (case 5a part of both runs).
  2. Heating phase only 0–200 h (time-shifted, both runs + case 3a/4a).
Dashed OFFBEAT lines: 1000°C cycles; solid: 1250°C cycles.
Purple: Cs with the D_SiC used by FRESCO-II (1.477e-16 m²/s at 1600°C).

Note on the reference figures (TECDOC-1674 Figs 10.6 and 10.7, FRESCO-II):
  - the thick Cs and Ag curves are a FRESCO-II rerun of case 5 with a maximum
    cycle temperature of 1250 °C, not the 1000 °C of the benchmark;
  - the thin blue "Silver 1000" curve is Ag for the benchmark case 5;
  - in Fig. 10.7 the middle and lower red curves are Cs for case 4a and 3a.
The OFFBEAT curves are labelled with the reference curve they compare to;
case 3a and 4a are read from ../cases_3 and ../cases_4 when available.
The benchmark values for case 5 are in Table 10.10 (used by the tests).
"""

import sys
import os
import glob
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

from _config import CASES as _CASES, T_IRRAD_END, T_HEATING

HERE   = os.path.dirname(os.path.abspath(__file__))
REFDIR = os.path.join(HERE, "..", "reference_figures")

s_per_h = 3600.0

# OFFBEAT curve labels: the reference curve each one compares to
_LABELS = {
    "case_5b Ag":      "OFFBEAT 1000 °C Ag (compare: thin Silver 1000)",
    "case_5b Cs":      "OFFBEAT 1000 °C Cs (no reference curve)",
    "case_5b_1250 Ag": "OFFBEAT 1250 °C Ag (compare: thick Silver)",
    "case_5b_1250 Cs": "OFFBEAT 1250 °C Cs (compare: thick Cesium)",
    "case_5b_fresco Cs":      "OFFBEAT 1000 °C Cs, FRESCO-II D_SiC",
    "case_5b_1250_fresco Cs": "OFFBEAT 1250 °C Cs, FRESCO-II D_SiC (compare: thick Cesium)",
}

# ── Reference figure definitions ─────────────────────────────────────────────
REFERENCE_FIGS = {
    # Full timeline (irradiation 0–24 000 h + heating)
    "full": dict(
        file=os.path.join(REFDIR, "case_5_fractional_Cs_0h_24000h_1e-8_1_log.png"),
        cases=frozenset({"case_5b", "case_5b_1250", "case_5b_fresco", "case_5b_1250_fresco"}),
        xlim=(0, 24000),
        ylim=(1e-8, 1),
        xtick_step=5000,
        xlabel="Time  [h]",
        ylabel="Cs / Ag fractional release  [−]",
        yscale="log",
        time_shift=0.0,
        title="case 5a, 1000 °C and 1250 °C cycles",
        labels=_LABELS,
    ),
    # Heating phase only: x-axis shifted so 0 = start of heating
    "heating": dict(
        file=os.path.join(REFDIR, "case_5_fractional_Cs_0h_200h_1e-8_1_log.png"),
        cases=frozenset({"case_5b", "case_5b_1250", "case_5b_fresco", "case_5b_1250_fresco"}),
        xlim=(0, 200),
        ylim=(1e-8, 1),
        xtick_step=50,
        xlabel="Time after start of heating  [h]",
        ylabel="Cs / Ag fractional release  [−]",
        yscale="log",
        time_shift=T_IRRAD_END,
        title="case 5b, 1000 °C and 1250 °C cycles",
        labels=_LABELS,
        # Other benchmark cases drawn in the same figure: (dir, case, species,
        # heating start [s], label)
        extra=[
            (os.path.join(HERE, "..", "cases_4"), "case_4a", "Cs", 500*86400.0,
             "OFFBEAT 4a Cs", "--", "black"),
            (os.path.join(HERE, "..", "cases_4"), "case_4a_fresco", "Cs", 500*86400.0,
             "OFFBEAT 4a Cs, FRESCO-II D_SiC (compare: Cesium case 4a)", "--", "tab:purple"),
            (os.path.join(HERE, "..", "cases_3"), "case_3a", "Cs", 0.0,
             "OFFBEAT 3a Cs", ":", "black"),
            (os.path.join(HERE, "..", "cases_3"), "case_3a_fresco", "Cs", 0.0,
             "OFFBEAT 3a Cs, FRESCO-II D_SiC (compare: Cesium case 3a)", ":", "tab:purple"),
        ],
    ),
}

_CASE_STYLES = {
    "case_5b":      dict(color="tab:blue", ls="--", lw=2.0),
    "case_5b_1250": dict(color="tab:blue", ls="-",  lw=2.0),
    # FRESCO-II D_SiC variants: Ag is unchanged, so Cs only
    "case_5b_fresco":      dict(color="tab:purple", ls="--", lw=2.0, species=["Cs"]),
    "case_5b_1250_fresco": dict(color="tab:purple", ls="-",  lw=2.0, species=["Cs"]),
}

# Colours chosen to stand out from the red/blue reference curves
_SP_COLORS = {
    "Cs": "gold",
    "Ag": "cyan",
}


def _find_dat(case_id: str) -> str:
    files = glob.glob(os.path.join(
        case_id, "postProcessing", "fpRelease", "*", "writeFpRelease.dat"
    ))
    if not files:
        raise FileNotFoundError(f"No fpRelease dat under {case_id}/postProcessing/")
    files.sort(key=lambda p: float(os.path.basename(os.path.dirname(p))))
    return files[0]


def _read_dat(fpath: str) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    species, rows = [], []
    with open(fpath) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                parts = s.lstrip("#").split()
                if parts and parts[0] == "Time":
                    species = parts[1:]
                continue
            parts = s.split()
            if len(parts) >= 2:
                rows.append([float(v) for v in parts])
    arr = np.array(rows)
    return arr[:, 0], {sp: arr[:, i + 1] for i, sp in enumerate(species)}


def post(case_id: str = "case_5b") -> tuple[np.ndarray, dict[str, np.ndarray]] | None:
    """Plot case_5b: irradiation panel (0–24 000 h) + heating panel (0–200 h).

    The case_5a snapshot (end-of-irradiation release) is read from the same
    simulation output and reported alongside the end-of-heating result.
    """
    cfg = _CASES[case_id]
    expected_5b = cfg.get("expected", {})
    expected_5a = cfg.get("expected_5a", {})

    try:
        fpath = _find_dat(case_id)
    except FileNotFoundError as e:
        print(f"  [{case_id}] skipped: {e}")
        return None

    times, data = _read_dat(fpath)
    times_h = times / s_per_h
    t_irrad_h = T_IRRAD_END / s_per_h                           # 24 000 h
    heat_end_h = (cfg["endTime"] - T_IRRAD_END) / s_per_h       # 200 h

    species_list = list(data.keys())
    n = len(species_list)

    print(f"\n{'─'*60}")
    print(f"  {case_id}  (irradiation → heating @ {T_HEATING:.0f} K)")
    print(f"{'─'*60}")

    # Report end-of-irradiation values (case_5a snapshot)
    print(f"  At end of irradiation (t = {T_IRRAD_END/s_per_h:.0f} h):")
    print(f"  {'Species':>8}  {'Sim value':>12}  {'Expected':>12}  {'Error %':>9}")
    for sp in species_list:
        fracs = data[sp]
        # find closest time index to T_IRRAD_END
        idx_5a = int(np.argmin(np.abs(times - T_IRRAD_END)))
        val_5a = fracs[idx_5a]
        exp_5a = expected_5a.get(sp)
        if exp_5a is not None:
            err = (val_5a - exp_5a) / exp_5a * 100 if exp_5a != 0 else float("nan")
            print(f"  {sp:>8}  {val_5a:>12.6g}  {exp_5a:>12.6g}  {err:>+9.2f}")
        else:
            print(f"  {sp:>8}  {val_5a:>12.6g}  {'N/A':>12}")

    # Report end-of-heating values (case_5b result)
    print(f"\n  At end of heating (t = {cfg['endTime']/s_per_h:.0f} h):")
    print(f"  {'Species':>8}  {'Sim value':>12}  {'Expected':>12}  {'Error %':>9}")
    for sp in species_list:
        fracs = data[sp]
        final = fracs[-1]
        exp_5b = expected_5b.get(sp)
        if exp_5b is not None:
            err = (final - exp_5b) / exp_5b * 100 if exp_5b != 0 else float("nan")
            print(f"  {sp:>8}  {final:>12.6g}  {exp_5b:>12.6g}  {err:>+9.2f}")
        else:
            print(f"  {sp:>8}  {final:>12.6g}  {'N/A':>12}")

    fig, axes = plt.subplots(n, 2, figsize=(10, 4 * n), squeeze=False)
    fig.suptitle(
        f"FP release — case 5  (10 × 100 efpd cyclic + {heat_end_h:.0f} h @ {T_HEATING:.0f} K)",
        fontsize=11,
    )

    for i, sp in enumerate(species_list):
        fracs = data[sp]
        color = _SP_COLORS.get(sp, "tab:blue")
        exp_5b = expected_5b.get(sp)
        exp_5a = expected_5a.get(sp)

        # Irradiation panel (0 → 24 000 h)
        ax_irr = axes[i][0]
        mask_irr = times_h <= t_irrad_h
        ax_irr.plot(times_h[mask_irr], fracs[mask_irr], color=color, lw=1.5, label="Offbeat")
        if exp_5a is not None:
            ax_irr.axhline(exp_5a, color="black", lw=1.2, ls="--",
                           label=f"IAEA ref (5a) = {exp_5a:.4g}")
        ax_irr.set_xlim(0, t_irrad_h)
        ax_irr.set_yscale("log")
        ax_irr.set_ylim(1e-8, 1.0)
        ax_irr.set_xlabel("Time [h]")
        ax_irr.set_ylabel(f"{sp} release fraction [−]")
        ax_irr.set_title(f"{sp} — irradiation (case 5a snapshot)")
        ax_irr.legend(fontsize=8)
        ax_irr.grid(True, alpha=0.3, which="both")

        # Heating panel (0 → 200 h, shifted)
        ax_heat = axes[i][1]
        mask_heat = times_h >= t_irrad_h
        ax_heat.plot(times_h[mask_heat] - t_irrad_h, fracs[mask_heat],
                     color=color, lw=1.5, label="Offbeat")
        if exp_5b is not None:
            ax_heat.axhline(exp_5b, color="black", lw=1.2, ls="--",
                            label=f"IAEA ref (5b) = {exp_5b:.4g}")
        ax_heat.set_xlim(0, heat_end_h)
        ax_heat.set_yscale("log")
        ax_heat.set_ylim(1e-8, 1.0)
        ax_heat.set_xlabel("Time after start of heating [h]")
        ax_heat.set_ylabel(f"{sp} release fraction [−]")
        ax_heat.set_title(f"{sp} — heating (case 5b)")
        ax_heat.legend(fontsize=8)
        ax_heat.grid(True, alpha=0.3, which="both")

    plt.tight_layout()
    os.makedirs("figures", exist_ok=True)
    out = os.path.join("figures", f"fpRelease_{case_id}.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"  Figure → {out}")
    return times, data


def post_overlay(
    case_data: dict[str, tuple[np.ndarray, dict[str, np.ndarray]]],
    ref: dict,
):
    if not os.path.isfile(ref["file"]):
        print(f"  [overlay] reference figure not found: {ref['file']}")
        return

    is_log = ref.get("yscale") == "log"
    time_shift_h = ref.get("time_shift", 0.0) / s_per_h

    if is_log:
        log_ylim = (np.log10(ref["ylim"][0]), np.log10(ref["ylim"][1]))
        img_extent = [*ref["xlim"], *log_ylim]
        plot_ylim = log_ylim
    else:
        img_extent = [*ref["xlim"], *ref["ylim"]]
        plot_ylim = ref["ylim"]

    img = mpimg.imread(ref["file"])
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.imshow(img, extent=img_extent, aspect="auto", origin="upper", zorder=0)

    for case_id, (times, data) in sorted(case_data.items()):
        times_h = times / s_per_h - time_shift_h
        # When time_shift is non-zero, only plot data after the shift point
        mask = times_h >= 0 if time_shift_h > 0 else np.ones(len(times_h), dtype=bool)
        style = _CASE_STYLES.get(case_id, dict(color="black", ls="--", lw=2.0))
        for sp, fracs in data.items():
            if sp not in style.get("species", [sp]):
                continue
            sp_color = style["color"] if "species" in style else _SP_COLORS.get(sp, style["color"])
            y = np.log10(np.where(fracs[mask] > 0, fracs[mask], np.nan)) if is_log else fracs[mask]
            label = ref.get("labels", {}).get(f"{case_id} {sp}", f"{case_id} {sp}")
            ax.plot(times_h[mask], y, color=sp_color, ls=style["ls"], lw=style["lw"],
                    label=label, zorder=2)

    # Other benchmark cases drawn in the same reference figure
    for group_dir, case_id, sp, t0, label, ls, color in ref.get("extra", []):
        try:
            times, data = _read_dat(_find_dat(os.path.join(group_dir, case_id)))
        except FileNotFoundError:
            print(f"  [overlay] {case_id} not found in {group_dir}, skipped")
            continue
        th = (times - t0) / s_per_h
        mask = th >= 0
        y = np.log10(np.where(data[sp][mask] > 0, data[sp][mask], np.nan)) if is_log else data[sp][mask]
        ax.plot(th[mask], y, color=color, ls=ls, lw=1.5, label=label, zorder=2)

    ax.set_xlim(ref["xlim"])
    ax.set_ylim(plot_ylim)
    if "xtick_step" in ref:
        ax.set_xticks(np.arange(ref["xlim"][0], ref["xlim"][1] + 1, ref["xtick_step"]))
    if is_log:
        yticks = np.arange(np.ceil(plot_ylim[0]), np.floor(plot_ylim[1]) + 1)
        ax.set_yticks(yticks)
        ax.set_yticklabels([f"$10^{{{int(t)}}}$" for t in yticks])
    ax.set_xlabel(ref.get("xlabel", "Time [h]"))
    ax.set_ylabel(ref.get("ylabel", "Release fraction [−]"))
    case_ids_str = " & ".join(sorted(case_data.keys()))
    ax.set_title(
        f"IAEA FP diffusion benchmark — {ref.get('title', case_ids_str)} (overlay)\n"
        "thick reference curves: FRESCO-II case 5 with 1250 °C cycles; "
        "FRESCO-II used D_SiC,Cs = 1.477e-16 m²/s at 1600 °C (Eq. 10.9: 1.011e-16)",
        fontsize=10,
    )
    # Legend below the axes so it does not hide the reference curves
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)

    os.makedirs("figures", exist_ok=True)
    stem = os.path.splitext(os.path.basename(ref["file"]))[0]
    out = os.path.join("figures", f"{stem}_overlay.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"  Overlay → {out}")


if __name__ == "__main__":
    case_ids = sys.argv[1:] if len(sys.argv) > 1 else list(_CASES.keys())

    results: dict[str, tuple[np.ndarray, dict]] = {}
    for cid in case_ids:
        result = post(cid)
        if result is not None:
            results[cid] = result

    for ref_key, ref in REFERENCE_FIGS.items():
        available = ref["cases"] & set(results.keys())
        if not available:
            continue
        subset = {cid: results[cid] for cid in available}
        post_overlay(subset, ref)

    plt.show()
