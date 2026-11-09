#!/usr/bin/env python3
"""
Checks of the Sawatzky case (64 wt.ppm, 25.4 mm specimen between 430 and
727 K for 41 days, zero-flux ends):

1. hydrogen is conserved: the mean total concentration stays 64 wt.ppm;
2. in the hot single-phase region the hydrogen in solution approaches the
   steady thermal-diffusion profile Css ~ exp(Q*/(R T)): the slope of
   ln(Css) against 1/T for T > 700 K gives back the heat of transport Q*
   of the input (Q* in HSolverOptions);
3. hydrogen moves to the cold end, where hydrides are present.
"""

import glob
import os
import numpy as np

R = 8.31446
C0 = 64.0
Tfit = 700.0
endTime = '3542400'

with open('constant/solverDict') as f:
    Qstar = next(float(l.split()[1].rstrip(';')) for l in f
                 if l.split() and l.split()[0] == 'Q*')

path = glob.glob(f'postProcessing/graphs/{endTime}/line_*.xy')[0]
names = os.path.basename(path)[len('line_'):-len('.xy')].split('_')
data = np.loadtxt(path).T
x = data[0]
f = dict(zip(names, data[1:]))
T, Css, Cpp, Ctot = f['T'], f['Css'], f['Cpp'], f['Ctot']

passed = True

trapezoid = getattr(np, 'trapezoid', None) or np.trapz
Cmean = trapezoid(Ctot, x)/(x[-1] - x[0])
error = abs(Cmean/C0 - 1)
print(f'Mean total hydrogen after 41 days: {Cmean:.4f} wt.ppm, '
      f'error {100*error:.4f}% (tolerance 0.01%)')
passed = passed and error < 1e-4

m = (Cpp < 1e-6) & (T > Tfit)
slope = np.polyfit(1/T[m], np.log(Css[m]), 1)[0]
error = abs(slope*R/Qstar - 1)
print(f'Q* fitted on the single-phase region above {Tfit:.0f} K '
      f'({m.sum()} points): {slope*R:.0f} J/mol, input {Qstar:.0f} J/mol, '
      f'error {100*error:.2f}% (tolerance 2%)')
passed = passed and error < 0.02

iCold = np.argmin(T)
iHot = np.argmax(T)
print(f'Total hydrogen at the cold end {Ctot[iCold]:.1f} wt.ppm '
      f'(hydrides {Cpp[iCold]:.1f}), at the hot end {Ctot[iHot]:.1f} wt.ppm')
passed = passed and Ctot[iCold] > C0 > Ctot[iHot] and Cpp[iCold] > 0

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)
