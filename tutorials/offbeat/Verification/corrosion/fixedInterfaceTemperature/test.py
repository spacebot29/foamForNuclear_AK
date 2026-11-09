#!/usr/bin/env python3
"""
Checks of the fixedInterfaceTemperature case: oxide thickness at the end for
each low-temperature kinetics model against calculateOxidation.py.
"""

import numpy as np

# References from calculateOxidation.py
references = {'EPRI-KWU-CE': 2.15908e-06,
              'MATPRO-CORROS-PWR': 7.92590e-06,
              'MATPRO-CORROS-BWR': 1.87644e-05}
tolerance = 1e-3

passed = True

for model, ref in references.items():
    oxide = np.loadtxt(f'oxide_{model}.out')[-1, 1]
    error = oxide/ref - 1
    ok = abs(error) <= tolerance
    passed = passed and ok
    print(f'{model}: oxide thickness {oxide:.6g} m, expected {ref:.6g} m, '
          f'error {100*error:.4f}% (tolerance {100*tolerance:g}%)'
          + ('' if ok else '  <-- FAILED'))

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)
