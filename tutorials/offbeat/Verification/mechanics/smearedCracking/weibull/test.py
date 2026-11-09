#!/bin/env python3
import math
import re
import sys
import numpy as np

# Parameters (as in baseCase: constant/solverDict, system/blockMeshDict)
sigmaCr = 130e6
m = 10
V0 = 6.25e-14
V = 25e-6**3

# Weibull scale of the cells: mean sigmaCr at the reference volume, size
# factor (V0/V)^(1/m)
scale = sigmaCr/math.gamma(1 + 1/m)*(V0/V)**(1/m)
meanRef = scale*math.gamma(1 + 1/m)
stdRef = scale*math.sqrt(math.gamma(1 + 2/m) - math.gamma(1 + 1/m)**2)


def readField(path):
    """Internal field values of a volScalarField file."""
    text = open(path).read()
    body = text[text.index('internalField'):text.index('boundaryField')]
    values = body[body.index('(') + 1:body.rindex(')')]
    return np.array([float(v) for v in values.split()])


serial = readField('serial/0.01/crackingStress')
parallel = readField('parallel/0.01/crackingStress')
n = len(serial)

# Kolmogorov-Smirnov distance to the Weibull distribution, 5 % level
s = np.sort(serial)
F = 1 - np.exp(-(s/scale)**m)
i = np.arange(1, n + 1)
ksDistance = max(np.max(i/n - F), np.max(F - (i - 1)/n))
ksLimit = 1.36/math.sqrt(n)

# Sample mean within three standard errors
meanError = abs(serial.mean() - meanRef)/(stdRef/math.sqrt(n))

# Serial and parallel sampling must agree
parallelDiff = np.max(np.abs(serial - parallel))

print('Cells: %d' % n)
print('Mean %.2f MPa (expected %.2f), std %.2f MPa (expected %.2f)'
      % (1e-6*serial.mean(), 1e-6*meanRef, 1e-6*serial.std(),
         1e-6*stdRef))
print('Mean error / standard error: %.2f' % meanError)
print('KS distance: %.4f (5 %% limit %.4f)' % (ksDistance, ksLimit))
print('Maximum serial - parallel difference: %.3e Pa' % parallelDiff)

# Plot
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    INK, MUTED = '#0b0b0b', '#52514e'
    BLUE, ORANGE = '#2a78d6', '#eb6834'

    fig, ax = plt.subplots(figsize=(6, 4))
    bins = np.linspace(70e6, 200e6, 27)
    ax.hist(1e-6*serial, bins=1e-6*bins, density=True, color=BLUE,
            alpha=0.8, ec='white', lw=2, label='OFFBEAT cells')
    x = np.linspace(70e6, 210e6, 400)
    pdf = m/scale*(x/scale)**(m - 1)*np.exp(-(x/scale)**m)
    ax.plot(1e-6*x, 1e6*pdf, color=ORANGE, lw=2,
            label='Weibull, m = %d' % m)
    ax.set_xlabel('Cracking stress [MPa]', color=INK)
    ax.set_ylabel('Probability density [1/MPa]', color=INK)
    ax.tick_params(colors=MUTED)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc='upper left')
    fig.tight_layout()
    fig.savefig('weibull.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if ksDistance < ksLimit and meanError < 3 and parallelDiff < 1e-6*serial.mean():
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
