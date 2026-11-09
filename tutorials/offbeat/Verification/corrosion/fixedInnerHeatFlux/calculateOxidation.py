"""
Reference oxide thickness for the fixedInnerHeatFlux case.

Integrates the same equations as the oxideLayer corrosion model with the
EpriKwuCe kinetics, for a 1D steady heat flux through the oxide:

- heat flux at the cladding outer surface q = lhgr/(2 pi r_out), with the
  lhgr history of constant/solverDict;
- oxide outer surface temperature Tb = T0 + q/h (convectiveHTC on cladOuter);
- oxide conductivity evaluated at Tb, from the Kingery fit (default) or the
  MATPRO linear fit (argument MATPRO);
- oxide layer HTC corrected for the consumed metal (Pilling-Bedworth 1.56):
  alpha_ox = 1/(d/kox - d/(1.56 kMetal)), d = average of old and new thickness;
- metal/oxide interface temperature Ti = Tb + q/alpha_ox;
- EpriKwuCe cubic pre-transition and linear post-transition kinetics.

The time step is small enough for the result to be independent of it.

Usage: python3 calculateOxidation.py [Kingery|MATPRO]
"""

import math
import sys

# Case parameters
rOut = math.hypot(5.324188977e-3, 0.09293406428e-3)     # m
T0 = 600.0                  # K, coolant temperature
h = 2e4                     # W/m2/K, coolant HTC
kMetal = 16.0               # W/m/K, cladding conductivity
phi = 1e13                  # fast flux
Rpb = 1.56                  # Pilling-Bedworth ratio

# lhgr history (days, W/m)
timePoints = [0.0, 1.0, 1000.0, 1e6]
lhgrPoints = [0.0, 130e2, 100e2, 100e2]

endTime = 1000.0            # days
dt = 0.01                   # days

# EpriKwuCe parameters (as in EpriKwuCe.C)
C1 = 1e-18*6.3e9                                    # m3/day
C2 = 1e-6*(8.04e7 + 2.59e8*pow(7.46e-15*phi, 0.24)) # m/day
Q1R = 32289/1.9872                                  # K
Q2R = 27354/1.9872                                  # K
Q3R = 10763/1.9872                                  # K


def kOxide(T):
    if koxModel == "MATPRO":
        return 0.835 + 1.81e-4*T
    return 1.9599 - (2.41e-4 - (6.43e-7 - 1.946e-10*T)*T)*T


def lhgr(t):
    for i in range(len(timePoints) - 1):
        if t <= timePoints[i + 1]:
            f = (t - timePoints[i])/(timePoints[i + 1] - timePoints[i])
            return lhgrPoints[i] + f*(lhgrPoints[i + 1] - lhgrPoints[i])
    return lhgrPoints[-1]


def kinetics(S0, Ti, dt):
    Strans = 21.4*math.exp(-Q3R/Ti - 0.0117*Ti)

    if S0 < Strans:
        dtTrans = (Strans**3 - S0**3)/(C1*math.exp(-Q1R/Ti))

        if dtTrans >= dt:
            return (C1*math.exp(-Q1R/Ti)*dt + S0**3)**(1.0/3.0)

        return Strans + C2*math.exp(-Q2R/Ti)*(dt - dtTrans)

    return S0 + C2*math.exp(-Q2R/Ti)*dt


def history(model="Kingery"):
    """Oxide thickness [m] and interface temperature [K] every dt [days]."""
    global koxModel
    koxModel = model

    t = 0.0
    S = 0.0
    Ti = T0
    times, thickness, interfaceT = [0.0], [0.0], [T0]

    while t < endTime - 1e-9:
        t += dt

        q = lhgr(t)/(2*math.pi*rOut)
        Tb = T0 + q/h
        kox = kOxide(Tb)

        # Fixed-point iterations on the new thickness
        S0 = S
        for i in range(100):
            Sprev = S
            d = max(0.5*(S0 + S), 1e-15)
            alphaOx = 1.0/(d/kox - d/(Rpb*kMetal))
            Ti = Tb + q/alphaOx
            S = kinetics(S0, Ti, dt)

            if abs(S - Sprev) <= 1e-12*S:
                break

        times.append(t)
        thickness.append(S)
        interfaceT.append(Ti)

    return times, thickness, interfaceT


koxModel = "Kingery"

if __name__ == "__main__":
    times, thickness, interfaceT = history(
        sys.argv[1] if len(sys.argv) > 1 else "Kingery")

    print("Final oxide thickness: %.5e m" % thickness[-1])
    print("Final interface temperature: %.3f K" % interfaceT[-1])
