#!/bin/env python3
import re
import sys
import numpy as np

# Parameters (as in baseCase: constant/solverDict, system/setFieldsDict, 0/D)
E = 2e11
sigmaW = 123.5e6       # cracking stress of the weak cell
Gf = 11
L = 2e-4               # bar length
uEnd = 2.5e-7          # end displacement at t = 1
meshes = (4, 8, 16)

# Tolerances: stress relative to sigmaW, energy relative to Gf
maxStressError = 1e-3
maxEnergyError = 1e-3


def reference(u):
    """End stress of a bar with one softening crack (linear law): the crack
    opening w = h e is independent of the cell size h."""
    uPeak = sigmaW*L/E
    wU = 2*Gf/sigmaW                      # opening at zero stress
    sigma = np.where(
        u <= uPeak,
        E*u/L,
        (u - wU)/(L/E - wU/sigmaW))
    return np.maximum(sigma, 0)


def readEndStress(n):
    """Time and axial stress on the loaded end."""
    t, s = [], []
    path = 'N%d/postProcessing/endStress/0/surfaceFieldValue.dat' % n
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            t.append(float(line.split()[0]))
            s.append(float(re.findall(r'\(([^)]*)\)', line)[0].split()[0]))
    return np.array(t), np.array(s)


passed = True
curves = {}

for n in meshes:
    t, sigma = readEndStress(n)
    u = uEnd*t
    curves[n] = (u, sigma)

    stressError = np.max(np.abs(sigma - reference(u)))/sigmaW

    # Dissipated energy per unit crack area (trapezoidal rule from u = 0),
    # equal to Gf once the crack is fully open
    uu = np.concatenate(([0], u))
    ss = np.concatenate(([0], sigma))
    energy = np.sum(0.5*(ss[1:] + ss[:-1])*np.diff(uu))
    energyError = abs(energy - Gf)/Gf

    print('N = %2d, h = %.1f um: stress error / sigmaW %.2e, '
          'dissipated energy %.4f J/m2 (error %.2e)'
          % (n, 1e6*L/n, stressError, energy, energyError))

    passed = passed and stressError < maxStressError \
        and energyError < maxEnergyError

# Plot
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    INK, MUTED = '#0b0b0b', '#52514e'
    colors = ['#eb6834', '#1baf7a', '#eda100']
    markers = ['o', 's', '^']

    fig, ax = plt.subplots(figsize=(6, 4))
    uRef = np.linspace(0, uEnd, 2001)
    ax.plot(1e9*uRef, 1e-6*reference(uRef), color='#2a78d6', lw=2,
            label='analytical')
    for (n, (u, sigma)), c, m in zip(curves.items(), colors, markers):
        k = slice(n//4 - 1, None, 6)
        ax.plot(1e9*u[k], 1e-6*sigma[k], m, ms=4.5, mfc='none', color=c,
                label='OFFBEAT, %d cells' % n)
    ax.set_xlabel('End displacement [nm]', color=INK)
    ax.set_ylabel('End stress [MPa]', color=INK)
    ax.set_xlim(0, 1e9*uEnd)
    ax.tick_params(colors=MUTED)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc='upper right')
    fig.tight_layout()
    fig.savefig('stress_displacement.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if passed:
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
