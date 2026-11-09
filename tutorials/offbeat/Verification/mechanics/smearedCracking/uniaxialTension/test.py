#!/bin/env python3
import re
import sys
import numpy as np

# Parameters (as in constant/solverDict)
E = 2e11
sigmaCr = 130e6
Gf = 11
h = 1e-4
eU = 2*Gf/(sigmaCr*h)

# Tolerances
maxStressError = 1e-3   # relative to sigmaCr
maxEnergyError = 1e-2   # relative to Gf/h


def softening(e):
    return sigmaCr*max(1 - e/eU, 0)


def reference(strain):
    """1D smeared crack under uniaxial stress for a given strain history."""
    sigma = np.zeros(len(strain))
    crack = np.zeros(len(strain))
    cracked = False
    eMax = 0.0

    for i, eps in enumerate(strain):
        sigmaT = E*eps

        if not cracked and sigmaT > sigmaCr:
            cracked = True

        e = 0.0
        if cracked and sigmaT > 0:
            e = -1
            if eMax > 0:
                e = sigmaT/(E + softening(eMax)/eMax)
                if e > eMax:
                    e = -1
            if e < 0:
                e = max((sigmaT - sigmaCr)/(E - sigmaCr/eU), 0)
                if e >= eU:
                    e = eps

        eMax = max(eMax, e)
        crack[i] = e
        sigma[i] = E*(eps - e)

    return sigma, crack


# Read OFFBEAT cell values: time, sigma, epsilon, crackStrainLocal
data = []
with open('postProcessing/cellValues/0/volFieldValue.dat') as f:
    for line in f:
        if line.startswith('#'):
            continue
        groups = re.findall(r'\(([^)]*)\)', line)
        t = float(line.split()[0])
        sigma = [float(v) for v in groups[0].split()]
        epsilon = [float(v) for v in groups[1].split()]
        crack = [float(v) for v in groups[2].split()]
        data.append([t, sigma[0], epsilon[0], crack[0]])

data = np.array(data)
time, sigmaXX, epsXX, eCrack = data.T

# Compare with the reference solution
sigmaRef, eRef = reference(epsXX)
stressError = np.max(np.abs(sigmaXX - sigmaRef))/sigmaCr

# Dissipated energy: work done on the cell, all elastic energy is recovered
# once the crack is fully open
s = np.concatenate(([0], sigmaXX))
eps = np.concatenate(([0], epsXX))
work = np.sum(0.5*(s[1:] + s[:-1])*np.diff(eps))
energyError = abs(work - Gf/h)/(Gf/h)

print('Maximum stress error / sigmaCr: %.2e' % stressError)
print('Dissipated energy: %.4e J/m3 (Gf/h = %.4e J/m3)' % (work, Gf/h))
print('Relative energy error: %.2e' % energyError)

# Plot
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    epsRef = np.linspace(0, 1, 2001)
    epsPath = np.concatenate((
        1e-3*epsRef, 1e-3 - 1.2e-3*epsRef, -2e-4 + 2.7e-3*epsRef))
    sigmaPath, _ = reference(epsPath)

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(1e3*epsPath, 1e-6*sigmaPath, color='#eb6834', lw=2,
            label='Analytical (1D)')
    ax.plot(1e3*epsXX[::4], 1e-6*sigmaXX[::4], 'o', ms=4, mfc='none',
            color='#2a78d6', label='OFFBEAT')
    ax.axhline(0, color='#52514e', lw=0.5)
    ax.set_xlabel('Axial strain [10$^{-3}$]', color='#0b0b0b')
    ax.set_ylabel('Axial stress [MPa]', color='#0b0b0b')
    ax.tick_params(colors='#52514e')
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    ax.grid(color='#e5e4df', lw=0.5)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig('sigma_epsilon.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if stressError < maxStressError and energyError < maxEnergyError:
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
