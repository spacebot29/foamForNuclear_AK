#!/bin/env python3
import re
import sys
import numpy as np

# Parameters (as in baseCase/constant/solverDict)
E = 2e11
nu = 0.3
sigmaCr = 130e6
Gf = 11
h = 5e-4
mu = E/(2*(1 + nu))

# Linear softening with the cracking stress lowered so that the softening
# slope is 0.9*2*mu
sigmaRed = np.sqrt(2*Gf*0.9*2*mu/h)
eU = 2*Gf/(sigmaRed*h)

# Tolerances
maxStressError = 1e-6   # relative to sigmaCr
maxEnergyError = 1e-3   # relative to the expected dissipated energy


def reference(strain, abrupt):
    """1D smeared crack under uniaxial stress for a given strain history:
    linear softening from sigmaRed, or abrupt drop to zero at sigmaCr."""
    sCr = sigmaCr if abrupt else sigmaRed
    sigma = np.zeros(len(strain))
    eMax = 0.0

    for i, eps in enumerate(strain):
        sigmaT = E*eps
        e = 0.0

        if sigmaT > 0 and (eMax > 0 or sigmaT > sCr):
            if abrupt:
                # No stress across an open crack
                e = eps
            else:
                e = -1
                if eMax > 0:
                    # Secant to the origin
                    kS = sCr*max(1 - eMax/eU, 0)/eMax
                    e = sigmaT/(E + kS)
                    if e > eMax:
                        e = -1
                if e < 0:
                    # Softening curve
                    e = max((sigmaT - sCr)/(E - sCr/eU), 0)
                    if e >= eU:
                        e = eps

        eMax = max(eMax, e)
        sigma[i] = E*(eps - e)

    return sigma


def read(variant):
    """Time, axial stress and axial strain of the cell."""
    data = []
    path = '%s/postProcessing/cellValues/0/volFieldValue.dat' % variant
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            groups = re.findall(r'\(([^)]*)\)', line)
            data.append([float(line.split()[0]),
                         float(groups[0].split()[0]),
                         float(groups[1].split()[0])])
    return np.array(data).T


passed = True
results = {}

# Expected dissipated energy: Gf/h for linear softening; for the abrupt
# drop, the elastic energy at cracking sigmaCr^2/(2E) (time step limit, not
# checked)
for variant, abrupt, energyRef in (
        ('reduceStrength', False, Gf/h),
        ('abrupt', True, sigmaCr**2/(2*E))):
    time, sigma, eps = read(variant)
    sigmaRef = reference(eps, abrupt)
    stressError = np.max(np.abs(sigma - sigmaRef))/sigmaCr

    # Dissipated energy up to t = 1 (crack fully open, no elastic energy)
    k = time <= 1 + 1e-9
    s = np.concatenate(([0], sigma[k]))
    e = np.concatenate(([0], eps[k]))
    energy = np.sum(0.5*(s[1:] + s[:-1])*np.diff(e))
    energyError = abs(energy - energyRef)/energyRef

    print('%s: peak stress %.2f MPa, stress error / sigmaCr %.2e, '
          'dissipated energy %.4e J/m3 (expected %.4e, error %.2e)'
          % (variant, 1e-6*sigma.max(), stressError, energy, energyRef,
             energyError))

    results[variant] = (eps, sigma)
    passed = passed and stressError < maxStressError \
        and (abrupt or energyError < maxEnergyError)

print('Lowered cracking stress: %.2f MPa' % (1e-6*sigmaRed))

# Plot
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    INK, MUTED = '#0b0b0b', '#52514e'
    colors = {'reduceStrength': '#2a78d6', 'abrupt': '#eb6834'}
    labels = {'reduceStrength': 'linear, lowered strength',
              'abrupt': 'abrupt'}

    tRef = np.linspace(0, 3, 3001)
    epsPath = np.interp(tRef, [0, 1, 2, 3], [0, 1.02e-3, 0, -5e-4])

    fig, ax = plt.subplots(figsize=(6, 4))
    for variant, (eps, sigma) in results.items():
        ax.plot(1e3*epsPath,
                1e-6*reference(epsPath, variant == 'abrupt'),
                color=colors[variant], lw=2,
                label=labels[variant] + ', analytical')
        ax.plot(1e3*eps[::5], 1e-6*sigma[::5], 'o', ms=4, mfc='none',
                color=colors[variant], label=labels[variant] + ', OFFBEAT')
    ax.axhline(sigmaCr*1e-6, color=MUTED, lw=0.8, ls=':')
    ax.text(1.0, sigmaCr*1e-6, r'$\sigma_{cr}$', color=MUTED, fontsize=9,
            va='bottom', ha='right')
    ax.axhline(0, color=MUTED, lw=0.5)
    ax.set_xlabel('Axial strain [10$^{-3}$]', color=INK)
    ax.set_ylabel('Axial stress [MPa]', color=INK)
    ax.tick_params(colors=MUTED)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc='lower right')
    fig.tight_layout()
    fig.savefig('sigma_epsilon.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if passed:
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
