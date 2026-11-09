#!/usr/bin/env python3
"""
Checks of the heatingCooling case (200 wt.ppm, cooling 650 -> 300 K at
100, 10, 1 and 0.1 K/min, heating at 1 K/min in between), with the BISON
TSSd and TSSp curves:

1. hydrogen is conserved: Css + Cpp = 200 wt.ppm at all times;
2. at the end of each heating (650 K) the hydrides are dissolving, so Css
   lies on TSSd;
3. at the end of each cooling (300 K) the hydrides are precipitating, so
   Css lies on TSSp;
4. the peak supersaturation max(Css/TSSp) of a cooling does not increase
   when the cooling is slower (nucleation has more time to keep up).
"""

import numpy as np

R = 8.31446
eV = 1.6022e-19*6.0221e23       # J/mol

# BISON TSS curves
TSSd = lambda T: 1.02e5*np.exp(-0.37*eV/(R*T))
TSSp = lambda T: 30853.0*np.exp(-0.26*eV/(R*T))

C0 = 200.0

# Cooling (start, end, label) and heating (start, end) time windows (s)
coolings = [(0, 210, '100 K/min'), (21210, 23310, '10 K/min'),
            (44310, 65310, '1 K/min'), (86310, 296310, '0.1 K/min')]
heatings = [(210, 21210), (23310, 44310), (65310, 86310)]


def probe(name):
    return np.loadtxt(f'postProcessing/samples/0/{name}').T


t, T = probe('T')
Css = probe('Css')[1]
Cpp = probe('Cpp')[1]

passed = True


def check(label, error, tol):
    global passed
    ok = error <= tol
    passed = passed and ok
    print(f'{label}: {100*error:.3f}% (tolerance {100*tol:g}%)'
          + ('' if ok else '  <-- FAILED'))


check('Max hydrogen balance error', np.max(np.abs(Css + Cpp - C0))/C0, 1e-4)

for t0, t1 in heatings:
    w = np.where((t >= t0) & (t <= t1))[0]
    i = w[np.argmax(T[w])]
    check(f'Css/TSSd - 1 at t = {t[i]:.0f} s (T = {T[i]:.1f} K)',
          abs(Css[i]/TSSd(T[i]) - 1), 0.01)

peaks = []
for t0, t1, label in coolings:
    i = np.argmin(np.abs(t - t1))
    check(f'Css/TSSp - 1 at the end of the {label} cooling (T = {T[i]:.1f} K)',
          abs(Css[i]/TSSp(T[i]) - 1), 0.02)

    m = (t >= t0) & (t <= t1)
    peaks.append(np.max(Css[m]/TSSp(T[m])))

print('Peak Css/TSSp per cooling: '
      + ', '.join(f'{l} {p:.3f}' for (t0, t1, l), p in zip(coolings, peaks)))

if np.all(np.diff(peaks) <= 0.005):
    print('Peak supersaturation does not increase for slower cooling')
else:
    print('Peak supersaturation increases for slower cooling  <-- FAILED')
    passed = False

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)
