#!/usr/bin/env python3
"""
Checks of the La Croix benchmark (254 wt.ppm, three heating/cooling
cycles):

1. hydrogen is conserved: Css + Cpp = 254 wt.ppm at all times;
2. the hydrogen in solution follows the measured Css(T) curves: each cycle
   is split at its highest temperature into a heating and a cooling branch,
   the computed Css is interpolated at the measured temperatures of the same
   branch, and the root-mean-square difference over all measured points must
   stay within the scatter of the measurements.
"""

import numpy as np
import pandas

C0 = 254.0
rmsTol = 12.0                       # wt.ppm, about 5% of C0
cycles = [0, 4444, 7710, 12000]     # s


def probe(name):
    return np.loadtxt(f'postProcessing/samples/0/{name}').T


t, T = probe('T')
T = T - 273.15
Css = probe('Css')[1]
Cpp = probe('Cpp')[1]

passed = True

error = np.max(np.abs(Css + Cpp - C0))/C0
print(f'Max hydrogen balance error: {100*error:.4f}% (tolerance 0.02%)')
passed = passed and error < 2e-4

errors = []
for k, (t0, t1) in enumerate(zip(cycles[:-1], cycles[1:])):
    m = (t >= t0) & (t <= t1)
    Ts, Cs = T[m], Css[m]
    i = np.argmax(Ts)

    exp = pandas.read_excel('experimentalData.xlsx', sheet_name=f'cycle{k+1}')
    Te, Ce = exp['T (C)'].values, exp['Css (ppm)'].values
    j = np.argmax(Te)

    branches = [('heating', Ts[:i+1], Cs[:i+1], Te[:j+1], Ce[:j+1]),
                ('cooling', Ts[i:], Cs[i:], Te[j:], Ce[j:])]

    for name, Tb, Cb, Tm, Cm in branches:
        o = np.argsort(Tb)
        inside = (Tm >= Tb.min()) & (Tm <= Tb.max())
        diff = np.interp(Tm[inside], Tb[o], Cb[o]) - Cm[inside]
        errors.extend(diff)
        print(f'Cycle {k+1} {name}: {inside.sum()} points, '
              f'RMS difference {np.sqrt(np.mean(diff**2)):.1f} wt.ppm')

errors = np.array(errors)
rms = np.sqrt(np.mean(errors**2))
print(f'RMS difference over {len(errors)} measured points: {rms:.1f} wt.ppm '
      f'(tolerance {rmsTol:g} wt.ppm)')
passed = passed and rms < rmsTol

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)
