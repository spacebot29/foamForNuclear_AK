#!/bin/env python3
import re
import sys
import numpy as np

# Parameters (as in constant/solverDict)
E = 2e11
nu = 0.3
sigmaCr = 130e6
Gf = 11
h = 5e-5
beta = 0.2
eF = Gf/(sigmaCr*h)

mu = E/(2*(1 + nu))
lam = E*nu/((1 + nu)*(1 - 2*nu))
C3 = lam*np.ones((3, 3)) + 2*mu*np.eye(3)

# Imposed strain history (as in 0/D): time, (xx, yy, zz, xy) in 1e-3
strainTable = [
    (0, (0.0, 0.0, 0.0, 0.0)),
    (1, (2.0, -0.4, -0.8, 0.0)),
    (2, (2.0, -0.4, -0.8, 1.0)),
    (3, (2.0, 2.5, -0.8, 1.0)),
    (4, (0.0, 0.0, 0.0, 0.0)),
    (5, (-1.0, 0.0, 0.0, 0.0)),
]

# Tolerance on stresses, relative to sigmaCr
maxStressError = 1e-4


def strain(t):
    times = [r[0] for r in strainTable]
    c = [np.interp(t, times, [1e-3*r[1][k] for r in strainTable])
         for k in range(4)]
    return np.array([[c[0], c[3], 0], [c[3], c[1], 0], [0, 0, c[2]]])


def f(e):
    """Exponential softening: normal stress on the softening curve."""
    return sigmaCr*np.exp(-e/eF)


def F(e):
    """Integral of f."""
    return -sigmaCr*eF*np.exp(-e/eF)


def crackStrains(sN, eMax):
    """Minimise the convex crack energy of the three planes, e >= 0
    (projected Newton). sN are the uncracked normal stresses."""
    S = np.where(eMax > 0, f(eMax)/np.maximum(eMax, 1e-300), 0)

    # Secant branch only below an existing maximum; a new crack starts on
    # the softening curve at sigmaCr
    def secant(e):
        return (eMax > 0) & (e <= eMax)

    def psi(e):
        phi = np.where(
            e <= eMax, 0.5*S*e**2, 0.5*S*eMax**2 + F(e) - F(eMax))
        return 0.5*e @ C3 @ e - sN @ e + np.sum(phi)

    def grad(e):
        return C3 @ e - sN + np.where(secant(e), S*e, f(e))

    def hess(e):
        return C3 + np.diag(np.where(secant(e), S, -f(e)/eF))

    e = np.zeros(3)
    for it in range(200):
        g = grad(e)
        free = (e > 0) | (g < 0)
        if not free.any() or np.max(np.abs(g[free])) < 1e-9*sigmaCr:
            return e
        d = np.zeros(3)
        d[free] = -np.linalg.solve(hess(e)[np.ix_(free, free)], g[free])
        # Backtracking on the energy; near the solution, where the energy
        # change is below round-off, on the projected gradient
        def gProj(x):
            gx = grad(x)
            return np.max(np.abs(np.where((x > 0) | (gx < 0), gx, 0)))

        t = 1.0
        while True:
            eNew = np.maximum(e + t*d, 0)
            if psi(eNew) <= psi(e) + 1e-4*g @ (eNew - e) \
                    or gProj(eNew) < 0.5*gProj(e) or t < 1e-12:
                break
            t *= 0.5
        e = eNew
    raise RuntimeError('reference crack solve did not converge')


def reference(times):
    """Stress history of the fixed smeared crack model, one time step per
    output time."""
    R = None
    eMax = np.zeros(3)
    sigmas, cracks = [], []

    for t in times:
        eps = strain(t)
        sigmaUnc = 2*mu*eps + lam*np.trace(eps)*np.eye(3)

        frame = R
        if frame is None:
            val, vec = np.linalg.eigh(sigmaUnc)
            if val.max() > sigmaCr:
                frame = vec[:, np.argsort(val)[::-1]].T

        e = np.zeros(3)
        sigma = sigmaUnc
        if frame is not None:
            sL = frame @ sigmaUnc @ frame.T
            e = crackStrains(np.diag(sL).copy(), eMax)
            eMaxNew = np.maximum(eMax, e)
            cracked = eMaxNew > 0

            # Normal stresses from the crack strains, shear reduced by beta
            # on cracked planes
            sNew = sL.copy()
            sNew[np.diag_indices(3)] = np.diag(sL) - C3 @ e
            for i, j in ((0, 1), (0, 2), (1, 2)):
                if cracked[i] or cracked[j]:
                    sNew[i, j] = sNew[j, i] = beta*sL[i, j]
            sigma = frame.T @ sNew @ frame

            if cracked.any():
                R = frame
            eMax = eMaxNew

        sigmas.append(sigma)
        cracks.append(e)

    return np.array(sigmas), np.array(cracks)


# Read OFFBEAT cell values: time, sigma, crackStrainLocal, crackFrame,
# nCrackPlanes
time, sigma, crack, frame, nPlanes = [], [], [], [], []
with open('postProcessing/cellValues/0/volFieldValue.dat') as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        groups = re.findall(r'\(([^)]*)\)', line)
        time.append(float(line.split()[0]))
        s = [float(v) for v in groups[0].split()]
        sigma.append([[s[0], s[1], s[2]], [s[1], s[3], s[4]],
                      [s[2], s[4], s[5]]])
        crack.append([float(v) for v in groups[1].split()])
        frame.append([float(v) for v in groups[2].split()])
        nPlanes.append(float(line.split(')')[-1]))

time = np.array(time)
sigma = np.array(sigma)
crack = np.array(crack)
frame = np.array(frame).reshape(-1, 3, 3)
nPlanes = np.array(nPlanes)

# Compare with the reference solution
sigmaRef, crackRef = reference(time)
stressError = np.max(np.abs(sigma - sigmaRef))/sigmaCr

# Crack frame must stay along x, y, z once the first crack opened
cracked = nPlanes > 0.5
frameError = np.max(np.abs(np.abs(frame[cracked]) - np.eye(3)))

print('Maximum stress error / sigmaCr: %.2e' % stressError)
print('Maximum crack frame deviation from (x, y, z): %.2e' % frameError)
print('Crack planes at the end: %d' % round(nPlanes[-1]))

# Plot
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    INK, MUTED, GRID = '#0b0b0b', '#52514e', '#e5e4df'
    colors = ['#2a78d6', '#eb6834', '#1baf7a']

    tRef = np.linspace(0, 5, 1001)
    sigmaPath, crackPath = reference(tRef)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    k = slice(None, None, 10)

    ax = axes[0]
    for (i, j), lab, c in zip(
            ((0, 0), (1, 1), (0, 1)),
            (r'$\sigma_{xx}$', r'$\sigma_{yy}$', r'$\sigma_{xy}$'), colors):
        ax.plot(tRef, 1e-6*sigmaPath[:, i, j], color=c, lw=2,
                label=lab + ' reference')
        ax.plot(time[k], 1e-6*sigma[k, i, j], 'o', ms=4, mfc='none',
                color=c, label=lab + ' OFFBEAT')
    ax.axhline(sigmaCr*1e-6, color=MUTED, lw=0.8, ls=':')
    ax.text(5, sigmaCr*1e-6, r'$\sigma_{cr}$', color=MUTED, fontsize=9,
            va='bottom', ha='right')
    ax.set_ylabel('Stress [MPa]', color=INK)
    ax.set_ylim(-300, 200)

    ax = axes[1]
    for i, lab, c in zip((0, 1), ('$e_1$ (normal x)', '$e_2$ (normal y)'),
                         colors):
        ax.plot(tRef, 1e3*crackPath[:, i], color=c, lw=2,
                label=lab + ' reference')
        ax.plot(time[k], 1e3*crack[k, i], 'o', ms=4, mfc='none', color=c,
                label=lab + ' OFFBEAT')
    ax.set_ylabel('Crack strain [10$^{-3}$]', color=INK)

    stages = ['x tension', 'shear', 'y tension', 'unload', 'compress']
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
    axes[0].legend(frameon=False, fontsize=8, loc='lower left')
    axes[1].legend(frameon=False, fontsize=8, loc='upper left')
    fig.tight_layout()
    fig.savefig('stress_crack.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if stressError < maxStressError and frameError < 1e-10 \
        and round(nPlanes[-1]) == 2:
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
