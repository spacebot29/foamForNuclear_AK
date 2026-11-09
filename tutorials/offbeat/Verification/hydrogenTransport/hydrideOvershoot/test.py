#!/usr/bin/env python3
"""
Checks of the hydrideOvershoot case (10 mm bar at 600 K; left half
Css 150 + Cpp 100 wt.ppm, right half Css 20 + Cpp 50 wt.ppm; time step
1000 s, about 16 times the diffusion time of one cell):

1. the dissolution limiter of HNGD acts (cells whose hydrides all dissolve
   in one step);
2. hydrogen is conserved: mean Css + Cpp = 160 wt.ppm at all written times;
3. no negative concentrations;
4. at 3e6 s the bar is in equilibrium: Css = TSSd(600 K) everywhere, with
   TSSd from the BISON formula;
5. at 1e5 s the large-step solution agrees with the small-step one (10 s):
   Css within 0.5 wt.ppm and hydride inventory within 0.5%.
"""

import glob
import os
import numpy as np

R = 8.31446
eV = 1.6022e-19*6.0221e23       # J/mol
T = 600.0
TSSd = 1.02e5*np.exp(-0.37*eV/(R*T))
C0 = 0.5*(150 + 100) + 0.5*(20 + 50)


def profile(case, timeName):
    path = glob.glob(f'{case}/postProcessing/graphs/{timeName}/line_*.xy')[0]
    names = os.path.basename(path)[len('line_'):-len('.xy')].split('_')
    data = np.loadtxt(path).T
    return data[0], dict(zip(names, data[1:]))


passed = True


def check(label, ok):
    global passed
    passed = passed and ok
    print(label + ('' if ok else '  <-- FAILED'))


# 1. Cells limited by HNGD (debug switch)
nExhausted = 0
with open('log.offbeat') as f:
    for line in f:
        if line.startswith('HNGD: hydrides fully dissolved in'):
            nExhausted += int(line.split()[5])

check(f'Cells whose hydrides all dissolved in one step: {nExhausted}',
      nExhausted > 0)

# 2.-3. Conservation and positivity at all written times
times = sorted(os.listdir('postProcessing/graphs'), key=float)
balance = 0.0
minC = 0.0
for t in times:
    x, f = profile('.', t)
    balance = max(balance, abs(np.mean(f['Css'] + f['Cpp'])/C0 - 1))
    minC = min(minC, f['Css'].min(), f['Cpp'].min())

check(f'Max hydrogen balance error over {len(times)} times: '
      f'{100*balance:.5f}% (tolerance 0.01%)', balance < 1e-4)
check(f'Lowest concentration: {minC:g} wt.ppm (must not be negative)',
      minC > -1e-8)

# 4. Equilibrium
x, f = profile('.', times[-1])
error = np.max(np.abs(f['Css']/TSSd - 1))
check(f'At t = {float(times[-1]):g} s: max |Css/TSSd - 1| = {100*error:.4f}% '
      f'(TSSd = {TSSd:.2f} wt.ppm, tolerance 0.1%)', error < 1e-3)

# 5. Large against small time step
x, big = profile('.', '100000')
x, small = profile('smallStep', '100000')
dCss = np.max(np.abs(big['Css'] - small['Css']))
inv = np.sum(big['Cpp'])/np.sum(small['Cpp']) - 1
check(f'At t = 1e5 s, 1000 s against 10 s step: max |dCss| = {dCss:.3f} '
      f'wt.ppm (tolerance 0.5), hydride inventory {100*inv:+.3f}% '
      f'(tolerance 0.5%)', dCss < 0.5 and abs(inv) < 5e-3)

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)
