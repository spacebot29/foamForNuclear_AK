#!/usr/bin/env python3
"""
Compares the finished runs of a tied-friction verification folder with the
reference (frictionReference.py + independent contact pressure) and writes
the figures. Run from the case folder:  python3 ../checkCases.py
Prints 'Test passed' or 'Test failed' (exit code 1).

Measures (each slice, each time step):
  T    friction force at the slice centre, in units of the largest stick
       value of the history; the reference uses the contact pressure and gap
       of the run
  eps  axial strain of fuel and clad, in units of the largest strain
  p    contact pressure of the run against the exact Lame solution for the
       overlap of the run (penalty contact)
The friction force is also compared with a top-down sweep
(frictionReference.sweep_offbeat, same loads), which judges each face by the
slices above it only: it shows where that simpler method would be off.
"""

import importlib
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.getcwd())

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import postTools as pt
from runCases import runName


def figure(case, variant, results):
    """T(z) at some steps for the finest slicing, and error against step."""
    N = max(results)
    res = results[N]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))

    nSteps = len(res["t"])
    for s, c in zip(case.PLOT_STEPS, ("C0", "C1", "C2", "C3")):
        s = min(s, nSteps) - 1
        ax[0].plot(res["Tref"][s], res["z"]*1e3, "-", color=c,
                   label="reference, step %d" % (s + 1))
        ax[0].plot(res["T"][s], res["z"]*1e3, "o", color=c, ms=4, mfc="none")

    ax[0].plot([], [], "o", color="k", ms=4, mfc="none", label="OFFBEAT")
    ax[0].set_xlabel("friction force T at the slice centre [N]")
    ax[0].set_ylabel("height z [mm]")
    ax[0].set_title("%s, %d slices" % (variant, N))
    ax[0].legend(fontsize=7)
    ax[0].grid(alpha=0.3)

    for N, res in sorted(results.items()):
        diff = np.abs(res["T"] - res["Tref"])
        ax[1].semilogy(res["t"], diff[:, :-1].max(axis=1) + 1e-12, "o-",
                       ms=3, label="%d slices, all but the bottom slice" % N)

    ax[1].semilogy(res["t"], diff[:, -1] + 1e-12, "k--",
                   label="bottom slice (%d slices)" % N)
    ax[1].set_xlabel("time step")
    ax[1].set_ylabel("max |T OFFBEAT - T reference| [N]")
    ax[1].legend(fontsize=7)
    ax[1].grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig("T_profile_%s.png" % variant, dpi=130)
    plt.close(fig)


def main():
    case = importlib.import_module("case")
    ok = True

    print("Case %s: friction force T [N] at the slice centres, strains and "
          "pressure against the reference" % case.NAME)
    print("%-10s %6s %10s %12s %12s %10s %10s %12s" %
          ("variant", "slices", "err T", "bottom [N]", "rest of T", "err eps",
           "err p", "T vs sweep"))

    for variant, options in case.VARIANTS.items():
        results = {}

        for N in case.SLICES:
            path = runName(N, variant)
            r = case.rod(N, **options)
            T = case.temperatures(N)
            res = pt.evaluate(path, r, T, len(T) - 1)
            sweep = pt.evaluate(path, r, T, len(T) - 1, method="sweep")
            results[N] = res

            if callable(case.CONTACT):
                contactOk = case.CONTACT(res)
            else:
                contactOk = res["contact"] == case.CONTACT

            passed = (res["errT"] < case.TOL["T"]
                      and res["errEps"] < case.TOL["eps"]
                      and res["errP"] < case.TOL["p"]
                      and contactOk)
            expected = variant in getattr(case, "EXPECTED_FAIL", [])
            if expected:
                note = " (expected, see README)" if not passed else \
                       " <-- expected to fail, now within tolerance"
            else:
                note = "" if passed else " <-- outside tolerance"
                ok = ok and passed
            if not contactOk:
                note += " (contact pattern not as expected)"

            print("%-10s %6d %10.2e %12.3f %12.2e %10.2e %10.2e %12.2e %s" %
                  (variant, N, res["errT"], res["errTbottom"],
                   res["errTrest"], res["errEps"], res["errP"],
                   sweep["errT"], note))

        figure(case, variant, results)

    print("err T, T vs sweep: force against the Coulomb solution and against "
          "the top-down sweep,\nin units of the largest stick value; bottom: "
          "bottom slice in N")
    print("Tolerances: T %g, strain %g, pressure %g (relative)" %
          (case.TOL["T"], case.TOL["eps"], case.TOL["p"]))

    if ok:
        print("Test passed")
        return 0

    print("Test failed")
    return 1


if __name__ == "__main__":
    sys.exit(main())
