#!/usr/bin/env python3
"""
Checks of the hydrideReorientation case: a 1 cm Zircaloy block with
200 wt.ppm hydrogen under 300 MPa uniaxial tension along x, cooled from
673 K to 373 K at 1 K/min, reheated to 573 K and cooled again. The hoop
stress about the z axis is 300 sin^2(theta) MPa, from 0.8 to 299 MPa over
the 100 cells.

Reference: the Desquines law integrated over the precipitation history.
In each time step the hydrides precipitated (dCpp > 0) become radial in the
fraction (sigma - sigma0)/(sigma100 - sigma0), clipped to [0, 1]; dissolving
hydrides (dCpp < 0) leave the radial fraction unchanged. T and Cpp come from
the probe, the hoop stress of each cell from sigmaCyl.

1. radialHydrides of every cell matches the reference at the end of the first
   cooling (22200 s) and at the end (46200 s);
2. cells below the lowest threshold sigma0 have no radial hydrides, cells
   above sigma100 have only radial hydrides;
3. the radial fraction does not change while the hydrides dissolve.
"""

import re
import numpy as np

R = 8.31446

# Kammenzind TSSd (Ctot = TSSd at T_TSSd)
TSSd0, Qd = 66000.0, 32144.0


def read_internal(time, name):
    s = open(f'{time}/{name}').read()
    m = re.search(r'internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(', s)
    n = int(m.group(1))
    rows = re.findall(r'^\(?([-+0-9.eE ]+)\)?$', s[m.end():], re.M)[:n]
    return np.array([[float(v) for v in r.split()] for r in rows]).squeeze()


def probe(name):
    lines = open(f'postProcessing/samples/0/{name}').read().split('\n')
    rows = [l.replace('(', ' ').replace(')', ' ').split()
            for l in lines if l.strip() and not l.startswith('#')]
    return np.array(rows, dtype=float).T


def reference(sigma, T, Cpp, Ctot):
    """Radial hydrides (wt.ppm) after each step for hoop stress sigma (MPa),
    constant or one value per step."""
    sigma = np.broadcast_to(sigma, T.shape)
    RH = np.zeros_like(T)
    rh, Cpp0 = 0.0, 0.0
    for k in range(len(T)):
        dC = Cpp[k] - Cpp0
        if dC < 0:
            rh += dC*(rh/Cpp0 if Cpp0 > 0 else 0)
        elif dC > 0 and sigma[k] > 0:
            s100 = 65*(1 - np.exp(-Ctot[k]/65)) + 110
            Ttssd = Qd/(R*np.log(TSSd0/Ctot[k])) - 273.15
            s0 = 0.02*Ctot[k] - 0.3862*min(T[k] - 273.15, Ttssd) + 186.9
            if sigma[k] > s100:
                f = 1
            elif sigma[k] < s0:
                f = 0
            else:
                f = (sigma[k] - s0)/(s100 - s0)
            rh += f*dC
        rh = max(rh, 0)
        RH[k] = rh
        Cpp0 = Cpp[k]
    return RH


t, T = probe('T')
Cpp = probe('Cpp')[1]
Ctot = Cpp + probe('Css')[1]
fracProbe = probe('fracRHy')[1]
RHProbe = probe('radialHydrides')[1]

# Hoop stress (MPa) of the probe cell in each step; it varies by about
# 0.02 MPa with the convergence of the mechanics
sigmaProbe = probe('sigmaCyl')[4]/1e6

sigma = read_internal('46200', 'sigmaCyl')[:, 3]/1e6

passed = True


def check(label, value, tol):
    global passed
    ok = value <= tol
    passed = passed and ok
    print(f'{label}: {value:.3g} (tolerance {tol:g})'
          + ('' if ok else '  <-- FAILED'))


# Probe cell (45 degrees, hoop stress 150 MPa), over the whole history
check('Max |radialHydrides - reference| in the probe cell (wt.ppm)',
      np.max(np.abs(RHProbe - reference(sigmaProbe, T, Cpp, Ctot))), 1e-6)

# Other cells: final stress, and Cpp up to 0.03 wt.ppm from the probe cell
for time in ['22200', '46200']:
    k = np.argmin(np.abs(t - float(time)))
    RH = read_internal(time, 'radialHydrides')
    ref = np.array([reference(s, T, Cpp, Ctot)[k] for s in sigma])
    check(f'Max |radialHydrides - reference| over all cells at {time} s (wt.ppm)',
          np.max(np.abs(RH - ref)), 0.05)

# Threshold limits over the whole precipitation range
precip = np.diff(np.concatenate(([0], Cpp))) > 0
s0min = np.min(0.02*Ctot[precip] - 0.3862*(T[precip] - 273.15) + 186.9)
s100 = 65*(1 - np.exp(-200/65)) + 110
frac = read_internal('46200', 'fracRHy')
RH = read_internal('46200', 'radialHydrides')
print(f'Lowest sigma0 {s0min:.1f} MPa, sigma100 {s100:.1f} MPa')
check('Max radialHydrides below sigma0 (wt.ppm)',
      np.max(RH[sigma < s0min], initial=0), 0)
check('Max |fracRHy - 1| above sigma100',
      np.max(np.abs(frac[sigma > s100] - 1), initial=0), 1e-6)

# Steps in which the hydrides dissolve (mostly the reheat)
dissolving = np.diff(Cpp) < 0
check(f'Max change of fracRHy over the {np.sum(dissolving)} dissolving steps',
      np.max(np.abs(np.diff(fracProbe)[dissolving])), 1e-8)

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)
