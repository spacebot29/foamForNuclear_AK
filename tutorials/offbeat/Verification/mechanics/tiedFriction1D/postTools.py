#!/usr/bin/env python3
"""
Reads the friction debug output of rheologyByMaterial (DebugSwitches
byMaterial 1) from log.offbeat and runs the reference history on the same
loads. Slices are ordered from the top of the fuel stack down, as printed.
"""

import gzip
import os
import numpy as np

import frictionReference as ref

COLS = ["z", "T", "stick", "capacity", "gap", "pc", "Fface",
        "epsF", "epsC", "depsF", "depsC", "Nfuel"]


def readProfiles(logFile, N):
    """Last block of every time step: returns (times, data[nt, N, 12])."""
    opener = gzip.open if logFile.endswith(".gz") else open
    blocks = {}
    order = []
    cur = None
    rows = []

    with opener(logFile, "rt") as f:
        for line in f:
            if line.startswith("frictionProfile time"):
                if cur is not None and len(rows) == N:
                    blocks[cur] = np.array(rows)
                cur = float(line.split()[2])
                if cur not in blocks and cur not in order:
                    order.append(cur)
                rows = []
            elif line.startswith("frictionProfile ") and cur is not None:
                rows.append([float(x) for x in line.split()[1:]])
            elif cur is not None and rows:
                if len(rows) == N:
                    blocks[cur] = np.array(rows)
                cur = None
                rows = []

    if cur is not None and len(rows) == N:
        blocks[cur] = np.array(rows)

    times = np.array(sorted(blocks))
    data = np.array([blocks[t] for t in times])
    return times, data


def referenceHistory(r, TFuel, TClad, p, gap, method="exact"):
    """Reference friction history for the temperatures of every step.

    TFuel, TClad, p, gap: arrays [nSteps, N] ordered from the top of the stack
    down (contact pressure and gap from the run). Loads: gas pressure on the
    fuel and clad ends, and the spring between them (force = springModulus x
    (fuel minus clad elongation + springPreCompression), compressing the
    fuel), solved together with the friction in each step. Without
    fuelColumnTension the fuel column carries no tension: T is bounded by
    the spring and gas load. Returns T[nSteps, N] and the fuel/clad strains.
    """
    N = r.N
    h = np.full(N, r.h)
    EAf = r.EF*r.AF
    EAc = r.EC*r.AC
    C = np.full(N, 1.0/EAf + 1.0/EAc)

    gasF = -r.pGas*np.pi*r.Rf**2
    gasC = r.pGas*np.pi*r.Rci**2

    hist = ref.History(N, method)
    out = []
    epsF = []
    epsC = []
    spring = 0.0

    for s in range(len(TFuel)):
        thF = r.alphaF*(np.asarray(TFuel[s]) - r.Tref)
        thC = r.alphaC*(np.asarray(TClad[s]) - r.Tref)

        cap = np.where(gap[s] < 0, r.mu*np.abs(p[s])*2*np.pi*r.Rf*r.h, 0.0)

        # Spring force from the elongations it causes (fixed point; the
        # spring is soft compared with the rod, a few passes are enough)
        TOld = hist.T.copy()
        mismatchOld = hist.mismatch.copy()

        for it in range(20):
            hist.T = TOld.copy()
            hist.mismatch = mismatchOld.copy()

            extF = gasF - spring
            extC = gasC + spring

            S = -(extF/EAf - extC/EAc + thF - thC)/C
            U = None if r.fuelColumnTension else np.full(N, -extF)

            T = hist.step(S, C, cap, h, U)

            eF = (extF + T)/EAf + thF
            eC = (extC - T)/EAc + thC

            springNew = r.springModulus*max(
                np.sum(h*(eF - eC)) + r.springPreCompression, 0.0)

            if abs(springNew - spring) <= 1e-12*max(abs(springNew), 1.0):
                break
            spring = springNew

        out.append(T)
        epsF.append(eF)
        epsC.append(eC)

    return np.array(out), np.array(epsF), np.array(epsC)


def lamePressure(r, TFuel, TClad, gapWidth, pCool):
    """Interface pressure for the slice temperatures and the coolant
    pressure pCool[step] (exact, nu = 0). The contact of the case is a
    penalty contact with a small overlap (gapWidth < 0), so the pressure is
    the exact one for the effective gap gap - gapWidth."""
    return np.array([[ref.contactPressure(r.Rf, r.gap - gapWidth[s][j], r.Rco,
                                          r.EF, r.EC,
                                          r.alphaF*(TFuel[s][j] - r.Tref),
                                          r.alphaC*(TClad[s][j] - r.Tref),
                                          pCool[s])
                      for j in range(len(TFuel[s]))]
                     for s in range(len(TFuel))])


def evaluate(path, r, temperatures, nSteps, method="exact"):
    """Compare one finished run with the reference. temperatures =
    list[step] of (fuel, clad) temperature lists, bottom up. Returns a dict with
    the arrays (slices from the top down) and the error measures."""
    logFile = path + "/log.offbeat"
    if not os.path.exists(logFile):
        logFile += ".gz"

    t, data = readProfiles(logFile, r.N)

    if len(t) != nSteps:
        raise RuntimeError("%s: %d time steps in the log, expected %d"
                           % (path, len(t), nSteps))

    col = {c: i for i, c in enumerate(COLS)}
    Trun = data[:, :, col["T"]]
    p = data[:, :, col["pc"]]
    gap = data[:, :, col["gap"]]
    epsF = data[:, :, col["epsF"]]
    epsC = data[:, :, col["epsC"]]
    z = data[0, :, col["z"]]

    # Temperatures of steps 1..nSteps, top down
    TF = np.array([temperatures[s][0] for s in range(1, nSteps + 1)])[:, ::-1]
    TC = np.array([temperatures[s][1] for s in range(1, nSteps + 1)])[:, ::-1]

    Tref, epsFref, epsCref = referenceHistory(r, TF, TC, p, gap, method)

    # Largest stick value of the history (without the spring): scale of
    # the friction force
    EAf = r.EF*r.AF
    EAc = r.EC*r.AC
    C = 1.0/EAf + 1.0/EAc
    extF = -r.pGas*np.pi*r.Rf**2
    extC = r.pGas*np.pi*r.Rci**2
    S = -(extF/EAf - extC/EAc + r.alphaF*(TF - r.Tref)
          - r.alphaC*(TC - r.Tref))/C
    scale = np.abs(S).max()

    # Interface stress of the run: contact pressure plus the gap gas
    # pressure, which also acts on the touching surfaces
    contact = gap < 0
    pL = lamePressure(r, TF, TC, gap, [r.pCoolAt(ti) for ti in t])
    pErr = np.where(contact, np.abs(p + r.pGas - pL)/np.where(contact, pL, 1), 0)
    errP = pErr.max()

    out = dict(t=t, z=z, T=Trun, Tref=Tref, p=p, pLame=pL, gap=gap,
               epsF=epsF, epsC=epsC, epsFref=epsFref, epsCref=epsCref,
               scale=scale, TF=TF, TC=TC)
    out["errT"] = np.abs(Trun - Tref).max()/scale
    out["errTbottom"] = np.abs(Trun - Tref)[:, -1].max()
    out["errTrest"] = np.abs(Trun - Tref)[:, :-1].max()/scale
    epsScale = max(np.abs(epsFref).max(), np.abs(epsCref).max())
    out["errEps"] = max(np.abs(epsF - epsFref).max(),
                        np.abs(epsC - epsCref).max())/epsScale
    out["errP"] = errP
    out["pErr"] = pErr
    out["contact"] = bool(contact.all())
    out["fuelForce"] = data[:, :, col["Nfuel"]]
    return out
