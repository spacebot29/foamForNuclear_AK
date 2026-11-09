#!/usr/bin/env python3
"""
Checks of the fixedInnerHeatFlux case: oxide thickness at the end against
calculateOxidation.py (Kingery oxide conductivity) and
calculateOxidationMatpro.py (MATPRO oxide conductivity).
"""

import numpy as np

# References from calculateOxidation.py and calculateOxidationMatpro.py
references = {'Kingery': 2.18648e-05, 'MATPRO': 2.39924e-05}
tolerance = 1e-3

passed = True

for name, ref in references.items():
    oxide = np.loadtxt(f'oxide_{name}.out')[-1, 1]
    error = oxide/ref - 1
    ok = abs(error) <= tolerance
    passed = passed and ok
    print(f'{name} oxide conductivity: oxide thickness {oxide:.6g} m, '
          f'expected {ref:.6g} m, error {100*error:.4f}% '
          f'(tolerance {100*tolerance:g}%)' + ('' if ok else '  <-- FAILED'))

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)
