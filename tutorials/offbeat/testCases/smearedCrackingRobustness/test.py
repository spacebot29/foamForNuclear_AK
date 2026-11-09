#!/bin/env python3
import math
import os
import re
import sys
import numpy as np

# Parameters (as in the pelletDisk baseCase)
R = 4.0965e-3
k = 3
qMax = 2.8603e8
tMax = 4000

# Opening above which a surface cell is part of an open crack [m]
wMin = 0.1e-6

# Open stretches closer than this along the surface are one crack [m]: a
# crack can open along two neighbouring rows of cells
gapMin = 0.3e-3

# Runs: name, label, full disk
runs = [
    ('seed7', 'quarter, seed 7 (reference)', False),
    ('seed1', 'quarter, seed 1', False),
    ('seed2', 'quarter, seed 2', False),
    ('seed3', 'quarter, seed 3', False),
    ('fine', 'quarter, seed 7, 2x finer mesh', False),
    ('full', 'full disk, seed 7, 2x coarser mesh', True),
]

# Tolerances, from dT = 250 K, where the reference has its final 8 cracks
dTCheck = 250
nCracksRange = (5, 12)  # radial cracks in the full pellet
tolU = 0.05             # u_R relative to the reference run
tolW = 0.08             # total surface opening relative to the reference


def deltaT(t):
    """Centre-to-surface temperature difference, dT = q R^2/(4 k)."""
    return qMax*t/tMax*R**2/(4*k)


def readField(path):
    """Internal field of an ascii volField (one row per cell); None if
    uniform."""
    text = open(path).read()
    body = text[text.index('internalField'):text.index('boundaryField')]
    if 'nonuniform' not in body:
        return None
    body = body[body.index('(') + 1:body.rindex(')')]
    if '(' in body:
        rows = re.findall(r'\(([^()]*)\)', body)
        return np.array([[float(v) for v in r.split()] for r in rows])
    return np.array([float(v) for v in body.split()])


def readPatch(path, patch):
    """Face values of a vector field on a patch (one row per face)."""
    text = open(path).read()
    body = text[text.index('boundaryField'):]
    body = body[body.index('\n    ' + patch + '\n'):]
    body = body[:body.index('\n    }')]
    m = re.search(r'\bvalue\s+uniform\s+\(([^()]*)\)', body)
    if m:
        return np.array([[float(v) for v in m.group(1).split()]])
    m = re.search(r'\bvalue\s+nonuniform\s+List<vector>\s+(\d+)', body)
    rows = re.findall(r'\(([^()]*)\)', body[m.end():])[:int(m.group(1))]
    return np.array([[float(v) for v in r.split()] for r in rows])


def times(case):
    out = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if t > 0:
            out.append((t, d))
    return sorted(out)


def radialDisplacement(case, d):
    """Mean radial displacement of the outer surface (a rigid translation
    of the full disk averages out)."""
    Cf = readPatch(os.path.join(case, '0', 'C'), 'outer')
    D = readPatch(os.path.join(case, d, 'D'), 'outer')
    r = np.hypot(Cf[:, 0], Cf[:, 1])
    return np.mean((D[:, 0]*Cf[:, 0] + D[:, 1]*Cf[:, 1])/r)


def hoop(T, c, s):
    """Hoop component of a symmTensor field (xx xy xz yy yz zz)."""
    return T[:, 0]*s*s - 2*T[:, 1]*s*c + T[:, 3]*c*c


def surfaceCells(C):
    """Outermost ring of cells, sorted by angle."""
    r = np.hypot(C[:, 0], C[:, 1])
    theta = np.arctan2(C[:, 1], C[:, 0])
    rOut = r.max()
    surf = np.where(r > rOut - (R - rOut))[0]
    surf = surf[np.argsort(theta[surf])]
    return surf, r, theta


def crackCount(w, full):
    """Radial cracks in the full pellet from the openings of the surface
    cells. Quarter: a crack inside counts 4 times, one touching a symmetry
    plane twice. Full disk: the ring is closed."""
    o = w > wMin
    if not o.any():
        return 0
    if full and o.all():
        return 1
    if full:
        # Start the ring at a closed cell
        o = np.roll(o, -int(np.argmin(o)))
    starts = np.where(o & ~np.r_[False, o[:-1]])[0]
    ends = np.where(o & ~np.r_[o[1:], False])[0]

    # Merge stretches separated by fewer than gapMin of closed surface
    nGap = gapMin/(R*(2*math.pi if full else 0.5*math.pi)/len(o))
    runs = [[starts[0], ends[0]]]
    for a, b in zip(starts[1:], ends[1:]):
        if a - runs[-1][1] - 1 < nGap:
            runs[-1][1] = b
        else:
            runs.append([a, b])
    if full:
        if len(runs) > 1 and len(o) - runs[-1][1] - 1 + runs[0][0] < nGap:
            runs.pop()
        return len(runs)

    n = 0
    for a, b in runs:
        n += 2 if (a == 0 or b == len(o) - 1) else 4
    return n


results = {}
for case, label, full in runs:
    C = readField(os.path.join(case, '0', 'C'))
    surf, r, theta = surfaceCells(C)
    c, s = np.cos(theta), np.sin(theta)
    dTheta = (2*math.pi if full else 0.5*math.pi)/len(surf)
    rows = []
    for t, d in times(case):
        eps = readField(os.path.join(case, d, 'crackStrain'))
        w = np.zeros(len(surf)) if eps is None \
            else hoop(eps[surf], c[surf], s[surf])*r[surf]*dTheta
        rows.append((deltaT(t), crackCount(w, full),
                     w.sum()*(1 if full else 4),
                     radialDisplacement(case, d)))
    results[case] = rows

print('Radial cracks in the full pellet and pellet radial displacement')
print('  %-32s' % 'dT [K]'
      + ''.join('%8.0f' % x[0] for x in results['seed7']))
for case, label, full in runs:
    print('  %-32s' % label
          + ''.join('%8d' % x[1] for x in results[case]))
print('  Total surface crack opening, full pellet [um]')
for case, label, full in runs:
    print('  %-32s' % label
          + ''.join('%8.2f' % (1e6*x[2]) for x in results[case]))
print('  Pellet radial displacement [um]')
for case, label, full in runs:
    print('  %-32s' % label
          + ''.join('%8.3f' % (1e6*x[3]) for x in results[case]))

ref = results['seed7']
nMin, nMax = 1000, 0
errU = 0
errW = 0
for case, label, full in runs:
    for x, xRef in zip(results[case], ref):
        if round(x[0]) >= dTCheck:
            nMin, nMax = min(nMin, x[1]), max(nMax, x[1])
            errU = max(errU, abs(x[3] - xRef[3])/xRef[3])
            errW = max(errW, abs(x[2] - xRef[2])/xRef[2])
print('dT >= %d K: cracks %d to %d, max difference to the reference: '
      'u_R %.4f, total opening %.4f' % (dTCheck, nMin, nMax, errU, errW))

# Plots
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    INK, MUTED = '#0b0b0b', '#52514e'
    COLORS = ['#0b0b0b', '#2a78d6', '#1f9e74', '#eb6834', '#8a5cc2',
              '#d4a017']

    def style(ax):
        ax.tick_params(colors=MUTED, labelsize=8)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)

    # Crack count and radial displacement versus power
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for (case, label, full), col in zip(runs, COLORS):
        x = np.array(results[case])
        q = 4e-3*math.pi*k*x[:, 0]
        axs[0].step(q, x[:, 1], where='post', color=col, lw=1.5,
                    label=label)
        axs[1].plot(x[:, 0], 1e6*x[:, 3], 'o-', color=col, ms=4, lw=1,
                    label=label)
    axs[0].set_xlabel('Linear heat rate $4 \\pi k \\Delta T$ [kW/m]',
                      color=INK)
    axs[0].set_ylabel('Number of radial cracks', color=INK)
    axs[0].set_ylim(bottom=0)
    axs[1].set_xlabel('$\\Delta T$ centre - surface [K]', color=INK)
    axs[1].set_ylabel('Pellet radial displacement [um]', color=INK)
    axs[0].legend(frameon=False, fontsize=7, loc='lower right')
    for ax in axs:
        style(ax)
    fig.tight_layout()
    fig.savefig('crack_count.png', dpi=150)

    # Crack patterns at the end of the ramp
    fig, axs = plt.subplots(2, 3, figsize=(10, 7))
    for ax, (case, label, full) in zip(axs.flat, runs):
        C = readField(os.path.join(case, '0', 'C'))
        th = np.arctan2(C[:, 1], C[:, 0])
        eps = readField(os.path.join(case, times(case)[-1][1],
                                     'crackStrain'))
        eTT = hoop(eps, np.cos(th), np.sin(th))
        ax.scatter(1e3*C[:, 0], 1e3*C[:, 1], c=1e3*eTT,
                   s=5 if len(C) < 5000 else 1.5, cmap='Reds', vmin=0,
                   vmax=np.percentile(1e3*eTT, 99.5))
        ax.set_aspect('equal')
        ax.set_title('%s: %d cracks' % (label, results[case][-1][1]),
                     color=INK, fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
        for side in ax.spines.values():
            side.set_visible(False)
    fig.suptitle('Hoop crack strain at dT = %.0f K' % ref[-1][0],
                 color=INK, fontsize=10)
    fig.tight_layout()
    fig.savefig('crack_patterns.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if nCracksRange[0] <= nMin and nMax <= nCracksRange[1] and errU < tolU \
        and errW < tolW:
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
