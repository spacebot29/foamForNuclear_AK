#!/usr/bin/env python3
"""
Checks of the fixedInnerHeatFlux case: oxide thickness at the end against
calculateOxidation.py, with the Kingery (default) and the MATPRO oxide
conductivity.
"""

import numpy as np

# References: python3 calculateOxidation.py [Kingery|MATPRO]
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

# Plot: OFFBEAT against the reference integration
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    import sys
    sys.dont_write_bytecode = True     # no __pycache__ in the case
    from calculateOxidation import history

    INK, MUTED = '#0b0b0b', '#52514e'
    colors = ['#2a78d6', '#eb6834', '#1baf7a']

    fig, ax = plt.subplots(figsize=(6, 4))

    for name, c in zip(references, colors):
        tRef, SRef, TiRef = history(name)
        ax.plot(tRef[::100], 1e6*np.array(SRef[::100]), color=c, lw=2,
                label=f'{name} oxide conductivity, reference')
        data = np.loadtxt(f'oxide_{name}.out')
        ax.plot(data[::40, 0], 1e6*data[::40, 1], 'o', ms=4, mfc='none',
                color=c, label=f'{name} oxide conductivity, OFFBEAT')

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
