#!/usr/bin/env python3
"""
Checks of the fixedInterfaceTemperature case: oxide thickness at the end for
each low-temperature kinetics model against calculateOxidation.py.
"""

import numpy as np

# References from calculateOxidation.py
references = {'EpriKwuCe': 2.15908e-06,
              'MatproCorrosPwr': 7.92590e-06,
              'MatproCorrosBwr': 1.87644e-05}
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

# Plot: OFFBEAT against the analytic solution
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    import sys
    sys.dont_write_bytecode = True     # no __pycache__ in the case
    from calculateOxidation import models, oxide as analytic

    INK, MUTED = '#0b0b0b', '#52514e'
    colors = ['#2a78d6', '#eb6834', '#1baf7a']

    fig, ax = plt.subplots(figsize=(6, 4))
    tRef = np.linspace(0, 800, 801)

    for (model, coeffs), c in zip(models.items(), colors):
        ax.plot(tRef, [1e6*analytic(*coeffs, t=t) for t in tRef], color=c,
                lw=2, label=model + ' analytic')
        data = np.loadtxt(f'oxide_{model}.out')
        ax.plot(data[::4, 0], 1e6*data[::4, 1], 'o', ms=4, mfc='none',
                color=c, label=model + ' OFFBEAT')

    ax.set_xlabel('Time [days]', color=INK)
    ax.set_ylabel('Oxide thickness [µm]', color=INK)
    ax.tick_params(colors=MUTED)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig('oxideThickness.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if passed:
    print('Test passed')
else:
    print('Test failed')
    exit(1)
