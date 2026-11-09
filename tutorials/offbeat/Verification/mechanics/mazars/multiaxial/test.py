#!/bin/env python3
import os
import re
import sys
import numpy as np

# Parameters (as in constant/solverDict and 0/T): default UO2 correlations
# of the mazars model at T = 1550 K
E = 2e11
nu = 0.3
T = 1550
At, Bt = 3.5, 1750
Ac = -0.004*T + 6.492
Bc = -0.8*T + 1398.4
epsT0, epsC0 = 1e-5, 1e-3
k = 1.0
dMax = 0.99

# excludeAxialCmpt as set in constant/solverDict: the principal strain and
# stress along z (here exactly z, as there is no xz or yz strain) do not
# drive damage, and sigma_zz is not damaged
excludeAxial = re.search(r'excludeAxialCmpt\s+(true|yes|on)\s*;',
                         open('constant/solverDict').read()) is not None

mu = E/(2*(1 + nu))
lam = E*nu/((1 + nu)*(1 - 2*nu))

# Imposed strain history (as in 0/D): time, (xx, yy, zz, xy) in 1e-3
strainTable = [
    (0, (0.0, 0.0, 0.0, 0.0)),
    (1, (0.5, 0.3, -0.15, 0.0)),
    (2, (-0.5, 0.2, 0.1, 0.6)),
    (3, (-3.0, 0.5, 0.5, 0.3)),
    (4, (0.0, 0.0, 0.0, 0.0)),
    (5, (0.0, 0.8, -0.24, 0.0)),
]

# Tolerances relative to the largest stress magnitude
maxStressError = 1e-6
maxDamageError = 1e-6
maxBoundaryError = 1e-8


def strain(t):
    times = [r[0] for r in strainTable]
    c = [np.interp(t, times, [1e-3*r[1][i] for r in strainTable])
         for i in range(4)]
    return np.array([[c[0], c[3], 0], [c[3], c[1], 0], [0, 0, c[2]]])


def reference(times):
    """Stress, damage and triaxial factor of the mu model, one time step per
    output time."""
    Yt, Yc = epsT0, epsC0
    sigmas, ds, rs = [], [], []

    for t in times:
        eps = strain(t)

        # Principal strains, z last, and undamaged principal stresses
        e = np.append(np.linalg.eigvalsh(eps[:2, :2]), eps[2, 2])
        s = 2*mu*e + lam*e.sum()

        if excludeAxial:
            e[2] = 0
            s[2] = 0

        I = e.sum()
        J = 0.5*((e[0] - e[1])**2 + (e[1] - e[2])**2 + (e[2] - e[0])**2)

        # Equivalent strains and their maxima
        epsT = I/(2*(1 - 2*nu)) + np.sqrt(J)/(2*(1 + nu)) if I > 0 else 0
        epsC = I/(5*(1 - 2*nu)) + 6*np.sqrt(J)/(5*(1 + nu)) if I < 0 else 0
        Yt = max(Yt, epsT)
        Yc = max(Yc, epsC)

        # Triaxial factor from the effective principal stresses
        r = min(np.maximum(s, 0).sum()/np.abs(s).sum(), 1) \
            if np.abs(s).max() > 1e-12*190e9 else 0

        # Damage
        A = At*(2*r**2*(1 - 2*k) - r*(1 - 4*k)) + Ac*(2*r**2 - 3*r + 1)
        p = r**(r**2 - 2*r + 2)
        B = p*Bt + (1 - p)*Bc
        Y0 = r*epsT0 + (1 - r)*epsC0
        Y = r*Yt + (1 - r)*Yc
        d = 1 - (1 - A)*Y0/Y - A*np.exp(-B*(Y - Y0))
        d = min(max(d, 0), dMax)

        sigma0 = 2*mu*eps + lam*np.trace(eps)*np.eye(3)
        sigma = (1 - d)*sigma0

        if excludeAxial:
            sigma[2, 2] = sigma0[2, 2]

        sigmas.append(sigma)
        ds.append(d)
        rs.append(r)

    return np.array(sigmas), np.array(ds), np.array(rs)


def symmTensor(s):
    return np.array([[s[0], s[1], s[2]], [s[1], s[3], s[4]],
                     [s[2], s[4], s[5]]])


# Read OFFBEAT cell values: time, sigma, damage, triaxialFactor
time, sigma, damage, triax = [], [], [], []
with open('postProcessing/cellValues/0/volFieldValue.dat') as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        s = [float(v) for v in re.findall(r'\(([^)]*)\)', line)[0].split()]
        sigma.append(symmTensor(s))
        time.append(float(line.split()[0]))
        tail = line.split(')')[-1].split()
        damage.append(float(tail[0]))
        triax.append(float(tail[1]))

time = np.array(time)
sigma = np.array(sigma)
damage = np.array(damage)
triax = np.array(triax)

# Compare with the reference solution
sigmaRef, dRef, rRef = reference(time)
sigmaScale = np.max(np.abs(sigmaRef))
stressError = np.max(np.abs(sigma - sigmaRef))/sigmaScale
damageError = np.max(np.abs(damage - dRef))

# The strain is homogeneous, so the stress on every boundary face must equal
# the cell stress (the faces have their own damage update)
boundaryError = 0
for t in range(1, 6):
    text = open(os.path.join(str(t), 'sigma')).read()
    cell = symmTensor([float(v) for v in re.search(
        r'internalField\s+uniform\s+\(([^)]*)\)', text).group(1).split()])
    faces = text[text.index('boundaryField'):]
    for v in re.findall(r'value\s+uniform\s+\(([^)]*)\)', faces):
        face = symmTensor([float(x) for x in v.split()])
        boundaryError = max(boundaryError,
                            np.max(np.abs(face - cell))/sigmaScale)

if excludeAxial:
    print('excludeAxialCmpt true')
print('Maximum stress error / max|sigma|: %.2e' % stressError)
print('Maximum damage error: %.2e' % damageError)
print('Maximum boundary face stress deviation / max|sigma|: %.2e'
      % boundaryError)
print('Triaxial factor range in mixed states: %.2f - %.2f'
      % (triax[(triax > 0.01) & (triax < 0.99)].min(),
         triax[(triax > 0.01) & (triax < 0.99)].max()))

# Plot
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    INK, MUTED, GRID = '#0b0b0b', '#52514e', '#e5e4df'
    colors = ['#2a78d6', '#eb6834', '#1baf7a']

    tRef = np.linspace(0, 5, 1001)
    sigmaPath, dPath, rPath = reference(tRef)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    k = slice(None, None, 10)

    ax = axes[0]
    components = [((0, 0), r'$\sigma_{xx}$'), ((1, 1), r'$\sigma_{yy}$'),
                  ((0, 1), r'$\sigma_{xy}$')]
    if excludeAxial:
        components[2] = ((2, 2), r'$\sigma_{zz}$')
    for ((i, j), lab), c in zip(components, colors):
        ax.plot(tRef, 1e-6*sigmaPath[:, i, j], color=c, lw=2,
                label=lab + ' reference')
        ax.plot(time[k], 1e-6*sigma[k, i, j], 'o', ms=4, mfc='none',
                color=c, label=lab + ' OFFBEAT')
    ax.set_ylabel('Stress [MPa]', color=INK)
    ax.legend(frameon=False, fontsize=8, loc='lower left')

    ax = axes[1]
    for y, yOF, lab, c in ((dPath, damage, 'damage d', colors[0]),
                           (rPath, triax, 'triaxial factor r', colors[1])):
        ax.plot(tRef, y, color=c, lw=2, label=lab + ' reference')
        ax.plot(time[k], yOF[k], 'o', ms=4, mfc='none', color=c,
                label=lab + ' OFFBEAT')
    ax.set_ylabel('[-]', color=INK)
    ax.set_ylim(-0.05, 1.25)
    ax.legend(frameon=False, fontsize=8, loc='upper left', ncol=2)

    stages = ['tension', 'shear', 'compress', 'unload', 'tension y']
    for ax in axes:
        for t in range(1, 5):
            ax.axvline(t, color=GRID, lw=1)
        for t, lab in enumerate(stages):
            ax.text(t + 0.5, 1.02, lab, transform=ax.get_xaxis_transform(),
                    ha='center', fontsize=8, color=MUTED)
        ax.axhline(0, color=MUTED, lw=0.5)
        ax.set_xlabel('Time [s]', color=INK)
        ax.set_xlim(0, 5)
        ax.tick_params(colors=MUTED)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig('stress_damage_excludeAxial.png' if excludeAxial
                else 'stress_damage.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if stressError < maxStressError and damageError < maxDamageError \
        and boundaryError < maxBoundaryError:
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
