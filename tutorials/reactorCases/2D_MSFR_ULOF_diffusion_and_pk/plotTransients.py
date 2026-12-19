#!/usr/bin/env python3
"""Plot the ULOF transients of 2D_MSFR_ULOF_diffusion_and_pk from the logs.

Reads transient_diff/log.GeN-Foam and transient_PK/log.GeN-Foam (either may
be missing) and plots, against the time since the start of the transient,
the total power and the maximum fuel-salt temperature. The reactivity is
plotted for the point-kinetics case, which prints it.

Usage: python3 plotTransients.py [output.png]
"""

import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NUM = r"([-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)"


def readLog(fileName):
    """Return lists of time, power, reactivity (pcm) and max T, one entry per
    time step, taking the last value printed in each step."""
    times, powers, rhos, TMaxs = [], [], [], []
    power = rho = TMax = None
    time = None

    def store():
        if time is not None and power is not None:
            times.append(time)
            powers.append(power)
            rhos.append(rho)
            TMaxs.append(TMax)

    with open(fileName, errors="replace") as f:
        for line in f:
            m = re.match(r"^Time = " + NUM, line)
            if m:
                store()
                time = float(m.group(1))
                continue
            m = re.match(r"^power: " + NUM, line)
            if m:
                power = float(m.group(1))
                continue
            m = re.match(r"^\s*totalPower = " + NUM, line)
            if m:
                power = float(m.group(1))
                continue
            m = re.match(r"^\s*totalReactivity\s*= " + NUM, line)
            if m:
                rho = float(m.group(1))
                continue
            m = re.match(r"^T \(avg min max\) = " + NUM + " " + NUM + " " + NUM,
                         line)
            if m:
                TMax = float(m.group(3))
    store()
    return times, powers, rhos, TMaxs


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "ULOF.png"
    cases = [("transient_diff", "diffusion"), ("transient_PK", "point kinetics")]

    fig, (ax1, ax2, ax3) = plt.subplots(3, sharex=True, figsize=(7, 9))
    ax1.set_ylabel("Total power (MW)")
    ax2.set_ylabel("Maximum fuel-salt T (K)")
    ax3.set_ylabel("PK reactivity (pcm)")
    ax3.set_xlabel("Time since the start of the pump coast-down (s)")

    found = False
    for case, label in cases:
        logFile = os.path.join(case, "log.GeN-Foam")
        if not os.path.isfile(logFile):
            print("Skipping " + case + ": no " + logFile)
            continue
        t, P, rho, TMax = readLog(logFile)
        if not t:
            print("Skipping " + case + ": no time steps in " + logFile)
            continue
        found = True
        t0 = t[0]
        dt = [x - t0 for x in t]
        ax1.plot(dt, [p/1e6 for p in P], label=label)
        ax2.plot(dt, TMax, label=label)
        if any(r is not None for r in rho):
            ax3.plot([x for x, r in zip(dt, rho) if r is not None],
                     [r for r in rho if r is not None], label=label)

    if not found:
        print("No transient log found: run ./Allrun first")
        return 1

    for ax in (ax1, ax2, ax3):
        ax.grid(True)
        ax.legend()
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print("Written " + out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
