#!/bin/env python3
import re
import sys
import numpy as np

# Parameters (as in constant/solverDict): concrete of the Kupfer tests,
# Mazars et al. (2015), Table 1
E = 3e10
nu = 0.21
At, Bt, Ac, Bc = 1, 1e4, 1.25, 517
epsT0, epsC0 = 1.1e-4, 3e-4
k = 1.0
dMax = 0.99

mu = E/(2*(1 + nu))
lam = E*nu/((1 + nu)*(1 - 2*nu))

# Imposed axial strain history (as in 0/D), points of Fig. 2 of the paper;
# lateral strains are -nu times the axial one (uniaxial stress)
strainTable = [
    (0, 'O', 0), (1, 'A', 1.1e-4), (2, 'B', 3e-4), (3, 'O', 0),
    (4, 'C', -1e-3), (5, 'D', -2.5e-3), (6, 'O', 0), (7, 'B', 3e-4),
    (8, 'E', 5e-4), (9, 'O', 0), (10, 'D', -2.5e-3), (11, 'F', -4e-3),
]

# Tolerances: stresses relative to the tensile strength, damage absolute
maxStressError = 1e-6
maxDamageError = 1e-6


def strain(t):
    ex = np.interp(t, [r[0] for r in strainTable], [r[2] for r in strainTable])
    return np.diag([ex, -nu*ex, -nu*ex])


def reference(times):
    """Stress, damage and triaxial factor of the mu model (Eqs. 9-21 of the
    paper), one time step per output time."""
    Yt, Yc = epsT0, epsC0
    sigmas, ds, rs = [], [], []

    for t in times:
        eps = strain(t)
        e = np.linalg.eigvalsh(eps)
        I = e.sum()
        J = 0.5*((e[0] - e[1])**2 + (e[1] - e[2])**2 + (e[2] - e[0])**2)

        # Equivalent strains and their maxima (Eqs. 9-12)
        epsT = I/(2*(1 - 2*nu)) + np.sqrt(J)/(2*(1 + nu)) if I > 0 else 0
        epsC = I/(5*(1 - 2*nu)) + 6*np.sqrt(J)/(5*(1 + nu)) if I < 0 else 0
        Yt = max(Yt, epsT)
        Yc = max(Yc, epsC)

        # Triaxial factor from the effective principal stresses (Eq. 14)
        s = 2*mu*e + lam*I
        r = min(np.maximum(s, 0).sum()/np.abs(s).sum(), 1) \
            if np.abs(s).max() > 1e-12*190e9 else 0

        # Damage (Eqs. 13, 15, 16, 20, 21)
        A = At*(2*r**2*(1 - 2*k) - r*(1 - 4*k)) + Ac*(2*r**2 - 3*r + 1)
        p = r**(r**2 - 2*r + 2)
        B = p*Bt + (1 - p)*Bc
        Y0 = r*epsT0 + (1 - r)*epsC0
        Y = r*Yt + (1 - r)*Yc
        d = 1 - (1 - A)*Y0/Y - A*np.exp(-B*(Y - Y0))
        d = min(max(d, 0), dMax)

        sigmas.append((1 - d)*(2*mu*eps + lam*np.trace(eps)*np.eye(3)))
        ds.append(d)
        rs.append(r)

    return np.array(sigmas), np.array(ds), np.array(rs)


# Read OFFBEAT cell values: time, sigma, damage, triaxialFactor
time, sigma, damage = [], [], []
with open('postProcessing/cellValues/0/volFieldValue.dat') as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        s = [float(v) for v in re.findall(r'\(([^)]*)\)', line)[0].split()]
        sigma.append([[s[0], s[1], s[2]], [s[1], s[3], s[4]],
                      [s[2], s[4], s[5]]])
        time.append(float(line.split()[0]))
        damage.append(float(line.split(')')[-1].split()[0]))

time = np.array(time)
sigma = np.array(sigma)
damage = np.array(damage)

# Compare with the reference solution. The damage is compared only where
# the stress is not zero (at zero strain r = 0 by definition)
sigmaRef, dRef, rRef = reference(time)
ft = E*epsT0
stressError = np.max(np.abs(sigma - sigmaRef))/ft
loaded = np.array([abs(strain(t)[0, 0]) > 1e-12 for t in time])
damageError = np.max(np.abs(damage - dRef)[loaded])

print('Maximum stress error / ft: %.2e' % stressError)
print('Maximum damage error: %.2e' % damageError)
print('Peak tensile stress: %.2f MPa' % (1e-6*sigma[:, 0, 0].max()))
print('Peak compressive stress: %.2f MPa' % (1e-6*sigma[:, 0, 0].min()))

# Plot
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    INK, MUTED = '#0b0b0b', '#52514e'
    BLUE, ORANGE = '#2a78d6', '#eb6834'

    tRef = np.linspace(0, 11, 2201)
    sigmaPath, dPath, _ = reference(tRef)
    epsPath = np.array([strain(t)[0, 0] for t in tRef])
    epsOF = np.array([strain(t)[0, 0] for t in time])

    fig, axes = plt.subplots(1, 2, figsize=(10, 4),
                             gridspec_kw={'width_ratios': [3, 2]})

    ax = axes[0]
    ax.plot(1e3*epsPath, 1e-6*sigmaPath[:, 0, 0], color=BLUE, lw=2,
            label='reference')
    k = slice(None, None, 10)
    ax.plot(1e3*epsOF[k], 1e-6*sigma[k, 0, 0], 'o', ms=4, mfc='none',
            color=ORANGE, label='OFFBEAT')
    # Zoom on the tension part
    axIn = ax.inset_axes([0.07, 0.42, 0.42, 0.5])
    axIn.plot(1e3*epsPath, 1e-6*sigmaPath[:, 0, 0], color=BLUE, lw=2)
    axIn.plot(1e3*epsOF[k], 1e-6*sigma[k, 0, 0], 'o', ms=4, mfc='none',
              color=ORANGE)
    axIn.set_xlim(-0.05, 0.55)
    axIn.set_ylim(-0.3, 3.8)
    axIn.set_title('tension (zoom)', fontsize=8, color=MUTED)
    axIn.tick_params(colors=MUTED, labelsize=7)

    # Label each point of the path at its first visit
    for t, lab, ex in strainTable:
        if t in (3, 6, 7, 9, 10):
            continue
        i = int(round(200*t))
        target = axIn if t in (0, 1, 2, 8) else ax
        target.annotate(lab, (1e3*ex, 1e-6*sigmaPath[i, 0, 0]),
                        textcoords='offset points', xytext=(5, 4),
                        fontsize=9, color=INK)
    ax.set_xlabel(r'Axial strain $\varepsilon_{xx}$ [10$^{-3}$]', color=INK)
    ax.set_ylabel(r'Axial stress $\sigma_{xx}$ [MPa]', color=INK)
    ax.legend(frameon=False, fontsize=8, loc='lower right')

    ax = axes[1]
    ax.plot(tRef, dPath, color=BLUE, lw=2, label='reference')
    ax.plot(time[k], damage[k], 'o', ms=4, mfc='none', color=ORANGE,
            label='OFFBEAT')
    ax.set_xlabel('Time [s]', color=INK)
    ax.set_ylabel('Damage d [-]', color=INK)
    ax.set_xlim(0, 11)
    ax.legend(frameon=False, fontsize=8, loc='lower right')

    for ax in axes:
        ax.axhline(0, color=MUTED, lw=0.5)
        ax.tick_params(colors=MUTED)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig('stress_damage.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if stressError < maxStressError and damageError < maxDamageError:
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
