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

# Linear creep: strain rate B*sigma/sigmaC per hour, sigma in MPa
B = 5e-4
sigmaC = 100

# Tolerances
maxStressError = 1e-3   # relative to sigmaCr
maxStrainError = 1e-3   # relative to eU


def softening(e):
    return sigmaCr*max(1 - e/eU, 0)


def reference(time, strain):
    """1D smeared crack with linear creep under uniaxial stress.

    Each time step is solved monolithically (crack and creep together) with
    backward Euler for the creep strain, as OFFBEAT does at convergence.
    """
    n = len(time)
    sigma = np.zeros(n)
    crack = np.zeros(n)
    creep = np.zeros(n)

    eMax = 0.0
    epsCreep = 0.0
    tOld = 0.0

    for i in range(n):
        # Creep compliance of the step [1/Pa]
        k = B*(time[i] - tOld)/3600/(sigmaC*1e6)
        c = 1/E + k
        A = strain[i] - epsCreep

        # Closed (or uncracked) crack
        s = A/c
        e = 0.0
        limit = sigmaCr if eMax == 0 else 0.0

        if s > limit:
            sMax = softening(eMax)

            if eMax > 0 and sMax > 0:
                # Secant unloading/reloading below eMax
                s = A/(c + eMax/sMax)
                e = s*eMax/sMax

            if eMax == 0 or sMax == 0 or e > eMax:
                # Softening branch
                e = (A - sigmaCr*c)/(1 - sigmaCr*c/eU)
                s = softening(e)

                if e >= eU:
                    e = A
                    s = 0.0

        eMax = max(eMax, e)
        epsCreep += k*s
        tOld = time[i]

        sigma[i] = s
        crack[i] = e
        creep[i] = epsCreep

    return sigma, crack, creep


# Read OFFBEAT cell values: time, sigma, epsilon, crackStrainLocal, epsilonCreep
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
        creep = [float(v) for v in groups[3].split()]
        data.append([t, sigma[0], epsilon[0], crack[0], creep[0]])

data = np.array(data)
time, sigmaXX, epsXX, eCrack, eCreep = data.T

# Compare with the reference solution
sigmaRef, crackRef, creepRef = reference(time, epsXX)
stressError = np.max(np.abs(sigmaXX - sigmaRef))/sigmaCr
crackError = np.max(np.abs(eCrack - crackRef))/eU
creepError = np.max(np.abs(eCreep - creepRef))/eU

print('Maximum stress error / sigmaCr: %.2e' % stressError)
print('Maximum crack strain error / eU: %.2e' % crackError)
print('Maximum creep strain error / eU: %.2e' % creepError)

# Plot
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
    th = time/3600

    ax = axes[0]
    ax.plot(th, 1e-6*sigmaRef, color='#eb6834', lw=2,
            label='Reference (1D, monolithic)')
    ax.plot(th[::40], 1e-6*sigmaXX[::40], 'o', ms=4, mfc='none',
            color='#2a78d6', label='OFFBEAT')
    ax.axhline(1e-6*sigmaCr, color='#52514e', lw=0.5, ls='--')
    ax.set_ylabel('Axial stress [MPa]', color='#0b0b0b')
    ax.legend(frameon=False)

    ax = axes[1]
    ax.plot(th, 1e3*epsXX, color='#52514e', lw=1, label='Total strain')
    ax.plot(th, 1e3*crackRef, color='#eb6834', lw=2, label='Crack strain')
    ax.plot(th, 1e3*creepRef, color='#1baf7a', lw=2, label='Creep strain')
    ax.plot(th[::40], 1e3*eCrack[::40], 'o', ms=4, mfc='none',
            color='#2a78d6', label='OFFBEAT')
    ax.plot(th[::40], 1e3*eCreep[::40], 'o', ms=4, mfc='none',
            color='#2a78d6')
    ax.set_xlabel('Time [h]', color='#0b0b0b')
    ax.set_ylabel('Axial strain [10$^{-3}$]', color='#0b0b0b')
    ax.legend(frameon=False, ncol=2)

    for ax in axes:
        ax.axhline(0, color='#52514e', lw=0.5)
        ax.tick_params(colors='#52514e')
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.grid(color='#e5e4df', lw=0.5)

    fig.tight_layout()
    fig.savefig('history.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if (
    stressError < maxStressError
    and crackError < maxStrainError
    and creepError < maxStrainError
):
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
