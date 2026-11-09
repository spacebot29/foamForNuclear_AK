"""
Post-processing for the CRP-6 in-pile cases 9-13 (TECDOC-1674 Figs 9.17-9.21).

For each case: total gas pressure, SiC tangential stress at the inner SiC
surface and SiC failure fraction (Weibull, maximum tangential stress, median
strength; dashed: maximum principal stress)
vs burnup, on top of the participant curves digitised from the PDF
(reference_figures/case_<n>_<quantity>.csv, see extractPDFPlotData.py).
Prints the end-of-life values with the participant range and checks the
Weibull output against Pf = 1 - exp(-ln2 (sigmaMax/sigma_median)^m) and the
tangential sigmaMax against the sampled SiC tangential stress.

Usage
-----
    python post.py                  # all cases that have been run
    python post.py case_10 case_11  # subset
    python post.py /path/to/case_11 # a case folder elsewhere
"""

import csv
import glob
import math
import os
import re
import sys
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt

from _config import CASES, DAY

HERE   = os.path.dirname(os.path.abspath(__file__))
REFDIR = os.path.join(HERE, "..", "reference_figures")
sys.path.insert(0, REFDIR)
from axes import get_series_style, OFFBEAT_STYLE

um = 1e-6


def read_log(case_dir):
    """Time (s) and gas pressure (MPa) at the last outer iteration of each step."""
    t, p = [], []
    current, last = None, None
    for line in open(os.path.join(case_dir, "log.offbeat")):
        m = re.match(r"^Time = ([-0-9.eE+]+)", line)
        if m:
            if current is not None and last is not None:
                t.append(current); p.append(last)
            current, last = float(m.group(1)), None
            continue
        m = re.match(r"\tGas pressure: ([-0-9.eE+]+)", line)
        if m:
            last = float(m.group(1))
    if current is not None and last is not None:
        t.append(current); p.append(last)
    return np.array(t), np.array(p)/1e6


def read_sic_stress(case_dir, r_sic):
    """Time (s) and tangential stress (MPa) at the inner SiC surface."""
    files = glob.glob(os.path.join(
        case_dir, "postProcessing", "radialProfile", "*", "line_*.csv"))
    files.sort(key=lambda f: float(os.path.basename(os.path.dirname(f))))
    t, s = [], []
    for f in files:
        d = np.genfromtxt(f, delimiter=",", names=True)
        # First sample inside the SiC (reference coordinates, total Lagrangian)
        i = np.argmax(d["x"] > r_sic)
        t.append(float(os.path.basename(os.path.dirname(f))))
        s.append(d["sigma_3"][i]/1e6)
    return np.array(t), np.array(s)


def read_weibull(case_dir, name="weibullFailure"):
    f = glob.glob(os.path.join(
        case_dir, "postProcessing", "weibullFailure", "*", name + ".dat"))[0]
    with open(f) as fh:
        header = fh.readline().lstrip("#").split()
    data = np.loadtxt(f, comments="#", ndmin=2)
    return {k: data[:, i] for i, k in enumerate(header)}


def read_reference(case_id, quantity):
    n = case_id.split("_")[1]
    series = defaultdict(list)
    with open(os.path.join(REFDIR, f"case_{n}_{quantity}.csv")) as f:
        for row in csv.DictReader(f):
            series[row["series"]].append(
                (float(row["burnup_FIMA"]), float(row["value"])))
    return {k: np.array(v) for k, v in series.items()}


def cell_value(case_dir, time, name, cell):
    """Value in one cell of a written volField (uniform or nonuniform)."""
    text = open(os.path.join(case_dir, time, name)).read()
    body = text[text.index("internalField"):text.index("boundaryField")]
    m = re.match(r"internalField\s+uniform\s+([^;]+);", body)
    if m:
        v = [float(x) for x in m.group(1).strip("() ").split()]
        return np.array(v) if len(v) > 1 else v[0]
    body = body[body.index("(") + 1:body.rindex(")")]
    rows = re.findall(r"\(([^()]*)\)", body)
    if rows:
        return np.array([float(v) for v in rows[cell].split()])
    return float(body.split()[cell])


def swelling_check(case_dir, cfg):
    """PyC swelling strain of the first IPyC cell at the last written time vs
    the integral of the Table 9.8 strain rate (incl. the high-fluence branch)."""
    from _config import SWELLING
    times = [d for d in os.listdir(case_dir)
             if re.fullmatch(r"[0-9.eE+-]+", d) and float(d) > 0]
    last = max(times, key=float)
    cell = 40  # Kernel 20 + Buffer 20 cells
    eps = cell_value(case_dir, last, "epsilonSwelling", cell)
    phi = cell_value(case_dir, last, "fastFluence", cell)*1e4/1e25

    def integral(A, x):
        return sum(a/(i + 1)*x**(i + 1) for i, a in enumerate(A))

    c = SWELLING[cfg["swelling"]]
    pt = c.get("transitionFluence", math.inf)
    expected = []
    for low, high in [("radialCoefficients", "radialCoefficientsHigh"),
                      ("tangentialCoefficients", "tangentialCoefficientsHigh")]:
        e = integral(c[low], min(phi, pt))
        if phi > pt:
            e += integral(c[high], phi) - integral(c[high], pt)
        expected.append(e)
    err = max(abs(eps[0] - expected[0]), abs(eps[3] - expected[1]))
    print(f"  IPyC swelling at {phi:.3f}e25 n/m2: radial {eps[0]:.6g} "
          f"(expected {expected[0]:.6g}), tangential {eps[3]:.6g} "
          f"(expected {expected[1]:.6g})")
    return err


def eol_range(series, fima):
    """Range of the participants' values at end of life (curves that reach it)."""
    v = [xy[-1, 1] for xy in series.values() if xy[-1, 0] > 0.95*fima]
    return (min(v), max(v)) if v else (math.nan, math.nan)


def post(case_dir):
    case_id = os.path.basename(os.path.normpath(case_dir))
    cfg = CASES[case_id]
    tEnd = cfg["efpd"]*DAY
    fima = cfg["FIMA"]
    r_sic = (cfg["kernelDiameter"]/2 + cfg["Buffer"] + cfg["IPyC"])*um

    tp, p = read_log(case_dir)
    ts, s = read_sic_stress(case_dir, r_sic)
    w = read_weibull(case_dir)
    wp = read_weibull(case_dir, "weibullPrincipal")

    def bu(t):
        return fima*t/tEnd

    # Weibull check: maximum-stress method with the median strength
    m, s50 = cfg["sicModulus"], cfg["sicStrength"]*1e6
    pf = -np.expm1(-math.log(2)*(np.maximum(w["sigmaMax_SiC"], 0)/s50)**m)
    err = np.max(np.abs(pf - w["Pf_SiC"])/np.maximum(pf, 1e-30))

    # Largest tensile tangential stress of the SiC at the last time vs the
    # sampled profile (the SiC tangential stress is largest at its inner surface)
    errT = abs(w["sigmaMax_SiC"][-1]/1e6 - max(s[-1], 0.0))

    fig, ax = plt.subplots(3, 1, figsize=(7, 11), sharex=True)
    panels = [
        ("failure_fraction", bu(w["Time"]), w["PfMax_SiC"], "SiC failure fraction"),
        ("gas_pressure", bu(tp), p, "Total gas pressure (MPa)"),
        ("SiC_tangential_stress", bu(ts), s, "SiC tangential stress (MPa)"),
    ]
    summary = {}
    for a, (quantity, x, y, label) in zip(ax, panels):
        ref = read_reference(case_id, quantity)
        for name, xy in ref.items():
            a.plot(xy[:, 0], xy[:, 1], label=name, **get_series_style(name))
        a.plot(x, y, label="OFFBEAT", **OFFBEAT_STYLE)
        if quantity == "failure_fraction":
            a.plot(bu(wp["Time"]), wp["PfMax_SiC"], color=OFFBEAT_STYLE["color"],
                   ls="--", label="OFFBEAT, max principal stress")
            # The TECDOC figures stop at 1e-10
            a.axhline(1e-10, color="grey", lw=0.8, ls=":")
            a.set_yscale("log")
            a.set_ylim(1e-16, 1)
        a.set_ylabel(label)
        a.grid(True, alpha=0.3)
        a.legend(fontsize=7, ncol=2)
        summary[quantity] = (y[-1], eol_range(ref, fima))
    ax[-1].set_xlabel("Burnup (% FIMA)")
    ax[-1].set_xlim(0, fima*1.02)
    fig.suptitle(f"CRP-6 {case_id.replace('_', ' ')}: OFFBEAT vs participants "
                 "(TECDOC-1674 §9.3)")
    fig.tight_layout()
    # Figures next to the case folder
    figdir = os.path.join(os.path.dirname(os.path.abspath(case_dir)), "figures")
    os.makedirs(figdir, exist_ok=True)
    out = os.path.join(figdir, f"{case_id}_crp6.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)

    print(f"\n{case_id}: {len(tp)} time steps, EOL {fima} % FIMA, figure {out}")
    for quantity, (v, (lo, hi)) in summary.items():
        inside = "inside" if lo <= v <= hi else "outside"
        print(f"  {quantity:24s} OFFBEAT {v:10.4g}   participants {lo:.4g} .. {hi:.4g}"
              f"  ({inside})")
    print(f"  SiC min tangential stress {s.min():.1f} MPa at {bu(ts[np.argmin(s)]):.2f} % FIMA")
    print(f"  SiC PfMax: tangential {w['PfMax_SiC'][-1]:.3g}, "
          f"max principal {wp['PfMax_SiC'][-1]:.3g}")
    print(f"  IPyC PfMax {w['PfMax_IPyC'][-1]:.3g}")
    print(f"  SiC tangential sigmaMax {w['sigmaMax_SiC'][-1]/1e6:.2f} MPa, "
          f"sampled {s[-1]:.2f} MPa: difference {errT:.2g} MPa")
    print(f"  Weibull check (SiC): max relative error {err:.2g}")
    errSw = swelling_check(case_dir, cfg)
    print(f"  Swelling check: max absolute error {errSw:.2g}")
    return err < 1e-5 and errSw < 1e-6 and errT < 1.0


if __name__ == "__main__":
    # Arguments: case ids (folders next to this script) or case folder paths
    args = sys.argv[1:] or [c for c in CASES if os.path.isdir(os.path.join(HERE, c))]
    dirs = [a if os.path.isdir(a) and a not in CASES else os.path.join(HERE, a)
            for a in args]
    ok = all([post(d) for d in dirs])
    print("Test passed" if ok else "Test failed")
    sys.exit(0 if ok else 1)
