#!/bin/env python3
import math
import os
import re
import sys
import numpy as np

# Parameters (as in baseCase: constant/solverDict, system/blockMeshDict)
R = 4.0965e-3
k = 3
E = 2e11
nu = 0.3
alpha = 1e-5
sigmaCr = 130e6
Ts = 600
qMax = 2.8603e8
tMax = 4000

# Opening above which a surface cell is part of an open crack [m]
wMin = 0.1e-6

# Tolerances
tolT = 0.05             # temperature [K]
tolStress = 0.01        # elastic stresses, fraction of sigmaCr
tolMicro = 0.10         # abrupt micro vs macro u_R, dT >= 200 K
tolClosedStress = 0.02  # abrupt micro vs closed form, fraction of sigmaCr
tolClosedU = 0.01       # abrupt micro vs closed form u_R, relative
tolResolved = 0.05      # 8 resolved vs 8 smeared cracks, dT >= 200 K
tol3D = 1e-3            # 3D cylinder vs 2D disk, fraction of the largest value


def deltaT(t):
    """Centre-to-surface temperature difference, dT = q R^2/(4 k)."""
    return qMax*t/tMax*R**2/(4*k)


def closedForm(rho, dT, gps):
    """Abrupt radial cracks smeared over the circumference: where a crack
    is open the hoop stress is zero, hence (free surface) also the radial
    stress, and the uncracked core r < rc is a free cylinder with drop
    dT rc^2. Its surface reaches sigmaCr at rc^2 = dTOnset/dT. Returns
    rc, the stresses (rr, tt, zz) at rho and u_R. gps: zero axial force,
    epsZ = alpha dT/2 (unchanged by the cracks); else epsZ = 0."""
    dTOnset = 2*(1 - nu)*sigmaCr/(alpha*E)
    rc = min(1.0, math.sqrt(dTOnset/dT))
    f = alpha*E*dT*rc**2/(4*(1 - nu))
    epsZ = alpha*dT/2 if gps else 0.0

    def stresses(x):
        inner = x <= rc
        srr = np.where(inner, f*((x/rc)**2 - 1), 0.0)
        stt = np.where(inner, f*(3*(x/rc)**2 - 1), 0.0)
        szz = nu*(srr + stt) + E*(epsZ - alpha*dT*(1 - x**2))
        return srr, stt, szz

    # u_R: hoop strain at rc, then the radial strain integrated outwards
    x = np.linspace(rc, 1, 2001)
    srr, stt, szz = stresses(x)
    th = alpha*dT*(1 - x**2)
    eRR = (srr - nu*(stt + szz))/E + th
    eTT = (stt[0] - nu*(srr[0] + szz[0]))/E + th[0]
    uR = R*(rc*eTT + np.sum(0.5*(eRR[1:] + eRR[:-1])*np.diff(x)))
    return (rc,) + stresses(rho) + (uR,)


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
    """Mean radial displacement of the outer surface."""
    Cf = readPatch(os.path.join(case, '0', 'C'), 'outer')
    D = readPatch(os.path.join(case, d, 'D'), 'outer')
    r = np.hypot(Cf[:, 0], Cf[:, 1])
    return np.mean((D[:, 0]*Cf[:, 0] + D[:, 1]*Cf[:, 1])/r)


def polar(C):
    r = np.hypot(C[:, 0], C[:, 1])
    theta = np.arctan2(C[:, 1], C[:, 0])
    return r, theta, np.cos(theta), np.sin(theta)


def hoop(T, c, s):
    """Hoop component of a symmTensor field (xx xy xz yy yz zz)."""
    return T[:, 0]*s*s - 2*T[:, 1]*s*c + T[:, 3]*c*c


def radial(T, c, s):
    return T[:, 0]*c*c + 2*T[:, 1]*s*c + T[:, 3]*s*s


def crackCount(w):
    """Radial cracks in the full pellet from the openings of the surface
    cells of the quarter: a crack touching a symmetry plane is shared
    with the mirrored quarter."""
    o = w > wMin
    starts = np.where(o & ~np.r_[False, o[:-1]])[0]
    ends = np.where(o & ~np.r_[o[1:], False])[0]
    n = 0
    for a, b in zip(starts, ends):
        n += 2 if (a == 0 or b == len(o) - 1) else 4
    return n


# Onset: temperature, elastic stresses, first crack
case = 'onset'
C = readField(os.path.join(case, '0', 'C'))
r, theta, c, s = polar(C)
rho = r/R

errT = 0
errStress = 0
tFirst = None
for t, d in times(case):
    dT = deltaT(t)
    T = readField(os.path.join(case, d, 'T'))
    errT = max(errT, np.max(np.abs(T - (Ts + dT*(1 - rho**2)))))

    eps = readField(os.path.join(case, d, 'crackStrain'))
    cracked = eps is not None and np.abs(eps).max() > 0
    if cracked and tFirst is None:
        tFirst = (tPrev, t)
    if not cracked:
        # Plane strain, parabolic temperature (Timoshenko)
        f = alpha*E*dT/(4*(1 - nu))
        sigma = readField(os.path.join(case, d, 'sigma'))
        errStress = max(
            errStress,
            np.max(np.abs(radial(sigma, c, s) - f*(rho**2 - 1))),
            np.max(np.abs(hoop(sigma, c, s) - f*(3*rho**2 - 1))))
    tPrev = t

# First crack when the hoop stress at the outermost cell centre reaches
# sigmaCr: dT = 2 (1 - nu) sigmaCr/(alpha E) * 2/(3 rho^2 - 1)
dTSurface = 2*(1 - nu)*sigmaCr/(alpha*E)
dTCell = dTSurface*2/(3*rho.max()**2 - 1)
onsetOk = tFirst is not None \
    and deltaT(tFirst[0]) < dTCell <= deltaT(tFirst[1])

print('Onset (uniform cracking stress)')
print('  Max temperature error: %.3e K' % errT)
print('  Max elastic stress error / sigmaCr: %.3e' % (errStress/sigmaCr))
print('  First crack: surface dT %.2f K, outermost cell centre %.2f K'
      % (dTSurface, dTCell))
if tFirst is not None:
    print('  OFFBEAT: no crack at dT %.2f K, crack at dT %.2f K'
          % (deltaT(tFirst[0]), deltaT(tFirst[1])))

# Macro: crack count and opening along the surface
case = 'macro'
C = readField(os.path.join(case, '0', 'C'))
r, theta, c, s = polar(C)
surf = np.where(r > R - 0.06e-3)[0]
surf = surf[np.argsort(theta[surf])]
dTheta = 0.5*math.pi/len(surf)

print('Macro (Weibull cracking stress)')
macro = []
for t, d in times(case):
    eps = readField(os.path.join(case, d, 'crackStrain'))
    w = np.zeros(len(surf)) if eps is None \
        else hoop(eps[surf], c[surf], s[surf])*r[surf]*dTheta
    macro.append((deltaT(t), crackCount(w), w, radialDisplacement(case, d)))
    print('  dT %6.1f K  linear heat rate %5.1f kW/m  cracks %3d  '
          'max opening %5.2f um  u_R %6.3f um'
          % (macro[-1][0], 4e-3*math.pi*k*macro[-1][0], macro[-1][1],
             1e6*w.max(), 1e6*macro[-1][3]))

# Micro: 1D wedge, compare the mean radial displacement with macro
print('Micro (1D, smeared radial cracks) vs macro radial displacement')
microCases = ['micro_abrupt', 'micro_linear']
micro = {m: [] for m in microCases}
errMicro = 0
for dT, n, w, uMacro in macro:
    line = '  dT %6.1f K  macro %6.3f um' % (dT, 1e6*uMacro)
    for m in microCases:
        d = [x[1] for x in times(m) if abs(deltaT(x[0]) - dT) < 1e-6][0]
        u = radialDisplacement(m, d)
        micro[m].append(u)
        line += '  %s %6.3f' % (m.split('_')[1], 1e6*u)
        if m == 'micro_abrupt' and round(dT) >= 200:
            errMicro = max(errMicro, abs(u - uMacro)/uMacro)
    print(line)
print('  Max relative difference abrupt micro - macro (dT >= 200 K): %.3f'
      % errMicro)

# Abrupt micro vs closed form, plane strain and generalized plane strain
print('Abrupt micro vs closed form (cells more than 2 cells from the front)')
errClosedStress = 0
errClosedU = 0
closed = {}
for m, gps in [('micro_abrupt', False), ('micro_gps', True)]:
    Cm = readField(os.path.join(m, '0', 'C'))
    rm, thetam, cm, sm = polar(Cm)
    rhom = rm/R
    closed[m] = []
    for t, d in times(m):
        dT = deltaT(t)
        rc, srr, stt, szz, uR = closedForm(rhom, dT, gps)
        sigma = readField(os.path.join(m, d, 'sigma'))
        far = np.abs(rhom - rc) > 2.0/len(rm)
        err = max(np.max(np.abs(radial(sigma, cm, sm) - srr)[far]),
                  np.max(np.abs(hoop(sigma, cm, sm) - stt)[far]),
                  np.max(np.abs(sigma[:, 5] - szz)[far]))/sigmaCr
        u = radialDisplacement(m, d)
        errClosedStress = max(errClosedStress, err)
        errClosedU = max(errClosedU, abs(u - uR)/uR)
        closed[m].append((dT, uR))
        print('  %-12s dT %6.1f K  rc/R %5.3f  stress error / sigmaCr %.3f  '
              'u_R %6.3f um (closed form %6.3f)  surface sigma_zz %6.1f MPa'
              % (m, dT, rc, err, 1e6*u, 1e6*uR,
                 1e-6*sigma[np.argmax(rm), 5]))
print('  Max stress error / sigmaCr: %.3f, max relative u_R error: %.4f'
      % (errClosedStress, errClosedU))

# Eight resolved cracks on the full disk vs eight smeared cracks on the
# wedge: radial displacement and opening of one crack
print('Eight resolved (full disk) vs eight smeared (wedge) radial cracks')
nCracks = 8
Cr = readField(os.path.join('full_N8', '0', 'C'))
rr, thetar, cr, sr = polar(Cr)
Vr = readField(os.path.join('full_N8', '0', 'V'))
Ar = Vr*math.pi*R**2/Vr.sum()
weak = readField(os.path.join('full_N8', '0', 'crackingStress')) < 2*sigmaCr

# Each crack: its row of cells from the centre out, with the cell width
# across the row (area over radial spacing)
rows = []
for kc in range(nCracks):
    ang = (kc + 0.5)*2*math.pi/nCracks
    near = np.abs((thetar - ang + math.pi) % (2*math.pi) - math.pi) \
        < math.pi/nCracks
    idx = np.where(weak & near)[0]
    idx = idx[np.argsort(rr[idx])]
    rows.append((idx, Ar[idx]/np.gradient(rr[idx])))

Cw = readField(os.path.join('micro_N8', '0', 'C'))
rw = Cw[:, 0]

def resolvedOpening(d):
    """Opening of each crack at the radii of the first row (the rows near
    the centre do not have the same number of cells)."""
    rRow = rr[rows[0][0]]
    eps = readField(os.path.join('full_N8', d, 'crackStrain'))
    if eps is None:
        return np.zeros((nCracks, len(rRow))), rRow
    eTT = hoop(eps, cr, sr)
    return np.array([np.interp(rRow, rr[idx], eTT[idx]*width)
                     for idx, width in rows]), rRow

def smearedOpening(d):
    eps = readField(os.path.join('micro_N8', d, 'crackStrain'))
    eTT = np.zeros(len(rw)) if eps is None else eps[:, 3]
    return eTT*2*math.pi*rw/nCracks

errResolvedU = 0
errResolvedW = 0
resolved = []
for t, d in times('micro_N8'):
    dT = deltaT(t)
    w8, rRow = resolvedOpening(d)
    wRes = w8[:, -1].mean()
    spread = np.ptp(w8[:, -1])
    wSme = np.interp(rRow[-1], rw, smearedOpening(d))
    uRes = radialDisplacement('full_N8', d)
    uSme = radialDisplacement('micro_N8', d)
    resolved.append((dT, uRes, uSme, d))
    if round(dT) >= 200:
        errResolvedU = max(errResolvedU, abs(uRes - uSme)/uSme)
        errResolvedW = max(errResolvedW, abs(wRes - wSme)/wSme)
    print('  dT %6.1f K  u_R %6.3f / %6.3f um  opening of one crack at r/R '
          '%.3f %5.2f / %5.2f um (spread over the 8 cracks %.2e um)'
          % (dT, 1e6*uRes, 1e6*uSme, rRow[-1]/R, 1e6*wRes, 1e6*wSme,
             1e6*spread))
print('  Max relative difference resolved - smeared (dT >= 200 K): '
      'u_R %.3f, opening %.3f' % (errResolvedU, errResolvedW))

# The same eight cracks on a 3D cylinder in plane strain: every layer of
# cells as the 2D disk
print('Eight resolved cracks, 3D cylinder (2 layers) vs 2D disk')
C3 = readField(os.path.join('full_N8_3D', '0', 'C'))
map3 = np.array([np.argmin(np.hypot(Cr[:, 0] - x, Cr[:, 1] - y))
                 for x, y, z in C3])

err3DD = 0
err3DCrack = 0
crackZZ = 0
for t, d in times('full_N8'):
    D2 = readField(os.path.join('full_N8', d, 'D'))
    D3 = readField(os.path.join('full_N8_3D', d, 'D'))
    e2 = readField(os.path.join('full_N8', d, 'crackStrain'))
    e3 = readField(os.path.join('full_N8_3D', d, 'crackStrain'))
    dD = np.abs(D3[:, :2] - D2[map3, :2]).max()/np.abs(D2[:, :2]).max()
    dE = 0 if e2 is None else \
        np.abs(e3[:, [0, 1, 3]] - e2[map3][:, [0, 1, 3]]).max() \
        / max(np.abs(e2).max(), 1e-12)
    zz = 0 if e3 is None else np.abs(e3[:, [2, 4, 5]]).max()
    err3DD = max(err3DD, dD)
    err3DCrack = max(err3DCrack, dE)
    crackZZ = max(crackZZ, zz)
    print('  dT %6.1f K  u_R %6.3f / %6.3f um  max difference: displacement '
          '%.1e, crack strain %.1e; axial crack strain %.1e'
          % (deltaT(t), 1e6*radialDisplacement('full_N8_3D', d),
             1e6*radialDisplacement('full_N8', d), dD, dE, zz))

# Plots
try:
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt

    INK, MUTED = '#0b0b0b', '#52514e'
    BLUE, ORANGE, GREEN = '#2a78d6', '#eb6834', '#1f9e74'

    def style(ax):
        ax.tick_params(colors=MUTED, labelsize=8)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)

    dT = np.array([m[0] for m in macro])
    q = 4e-3*math.pi*k*dT

    # Crack pattern at the end of the ramp
    eps = readField(os.path.join('macro', times('macro')[-1][1],
                                 'crackStrain'))
    eTT = hoop(eps, c, s)
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    sc = ax.scatter(1e3*C[:, 0], 1e3*C[:, 1], c=1e3*eTT, s=7,
                    cmap='Reds', vmin=0, vmax=np.percentile(1e3*eTT, 99.5))
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label('hoop crack strain [$10^{-3}$]', color=INK, fontsize=9)
    cb.ax.tick_params(colors=MUTED, labelsize=8)
    ax.set_aspect('equal')
    ax.set_xlabel('x [mm]', color=INK)
    ax.set_ylabel('y [mm]', color=INK)
    ax.set_title('Macro, dT = %.0f K (%.0f kW/m)' % (dT[-1], q[-1]),
                 color=INK, fontsize=10)
    style(ax)
    fig.tight_layout()
    fig.savefig('crack_pattern.png', dpi=150)

    # Crack count versus power
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.step(q, [m[1] for m in macro], where='post', color=BLUE, lw=2,
            label='OFFBEAT macro (full pellet)')
    ax.plot([40], [16], 'o', color=ORANGE, ms=8,
            label='Oguma (1983), FEM: 16 cracks at 40 kW/m')
    ax.errorbar([20], [10], yerr=[3], fmt='s', color=GREEN, ms=7, capsize=4,
                label='Sercombe et al. (2012), PIE after base irr.')
    ax.set_xlabel('Linear heat rate $4 \\pi k \\Delta T$ [kW/m]', color=INK)
    ax.set_ylabel('Number of radial cracks', color=INK)
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, fontsize=8, loc='upper left')
    style(ax)
    fig.tight_layout()
    fig.savefig('crack_count.png', dpi=150)

    # Radial displacement
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(dT, 1e6*(1 + nu)*alpha*dT*R/2, color=MUTED, lw=1.5, ls='--',
            label='elastic, no cracks (plane strain)')
    ax.plot(dT, 1e6*np.array([m[3] for m in macro]), 'o', color=BLUE, ms=6,
            label='macro (discrete cracks)')
    for m, col, lab in [('micro_abrupt', ORANGE, 'micro, abrupt softening'),
                        ('micro_linear', GREEN,
                         'micro, linear softening, lowered strength')]:
        ax.plot(dT, 1e6*np.array(micro[m]), color=col, lw=1.5, label=lab)
    ax.plot(dT, 1e6*np.array([x[1] for x in closed['micro_abrupt']]), 'x',
            color=INK, ms=6, label='closed form, abrupt')
    ax.plot(dT, 1e6*np.array([radialDisplacement('micro_gps', d)
                              for t, d in times('micro_gps')]),
            color=ORANGE, lw=1.5, ls=':',
            label='micro, abrupt, generalized plane strain')
    ax.plot(dT, 1e6*np.array([x[1] for x in closed['micro_gps']]), '+',
            color=INK, ms=7, label='closed form, generalized plane strain')
    ax.set_xlabel('$\\Delta T$ centre - surface [K]', color=INK)
    ax.set_ylabel('Pellet radial displacement [um]', color=INK)
    ax.legend(frameon=False, fontsize=8, loc='upper left')
    style(ax)
    fig.tight_layout()
    fig.savefig('radial_displacement.png', dpi=150)

    # Stress profiles of the generalized plane strain slice at the end
    m = 'micro_gps'
    Cm = readField(os.path.join(m, '0', 'C'))
    rm, thetam, cm, sm = polar(Cm)
    sigma = readField(os.path.join(m, times(m)[-1][1], 'sigma'))
    x = np.linspace(0, 1, 401)
    rc, srr, stt, szz, uR = closedForm(x, dT[-1], True)
    fig, ax = plt.subplots(figsize=(6, 4))
    for comp, ref, col, lab in [
            (radial(sigma, cm, sm), srr, BLUE, 'radial'),
            (hoop(sigma, cm, sm), stt, ORANGE, 'hoop'),
            (sigma[:, 5], szz, GREEN, 'axial')]:
        ax.plot(x, 1e-6*ref, color=col, lw=1.5, label=lab + ', closed form')
        ax.plot(rm/R, 1e-6*comp, 'o', color=col, ms=3,
                label=lab + ', OFFBEAT')
    ax.axhline(1e-6*sigmaCr, color=MUTED, lw=1, ls='--')
    ax.text(0.02, 1e-6*sigmaCr + 8, 'cracking stress', color=MUTED,
            fontsize=8)
    ax.axvline(rc, color=MUTED, lw=1, ls=':')
    ax.set_xlabel('r/R', color=INK)
    ax.set_ylabel('Stress [MPa]', color=INK)
    ax.set_title('Generalized plane strain slice, dT = %.0f K' % dT[-1],
                 color=INK, fontsize=10)
    ax.legend(frameon=False, fontsize=7, loc='upper left', ncol=2)
    style(ax)
    fig.tight_layout()
    fig.savefig('slice_stress.png', dpi=150)

    # Opening of one crack along the radius, resolved vs smeared
    fig, ax = plt.subplots(figsize=(6, 4))
    for (dTp, uRes, uSme, d), col in zip(
            [x for x in resolved if round(x[0]) in (200, 300, 400)],
            [BLUE, ORANGE, GREEN]):
        w8, rRow = resolvedOpening(d)
        ax.plot(rRow/R, 1e6*w8.mean(axis=0), 'o', color=col, ms=3,
                label='dT %.0f K, 8 resolved cracks' % dTp)
        ax.plot(rw/R, 1e6*smearedOpening(d), color=col, lw=1.5,
                label='dT %.0f K, 8 smeared cracks (wedge)' % dTp)
    ax.set_xlabel('r/R', color=INK)
    ax.set_ylabel('Opening of one crack [um]', color=INK)
    ax.set_xlim(0, 1)
    ax.legend(frameon=False, fontsize=7, loc='upper left')
    style(ax)
    fig.tight_layout()
    fig.savefig('resolved_cracks.png', dpi=150)
except ImportError:
    print('matplotlib not found, no plot produced')

if errT < tolT and errStress < tolStress*sigmaCr and onsetOk \
        and errMicro < tolMicro and errClosedStress < tolClosedStress \
        and errClosedU < tolClosedU and errResolvedU < tolResolved \
        and errResolvedW < tolResolved and err3DD < tol3D \
        and err3DCrack < tol3D and crackZZ < tol3D*sigmaCr/E:
    print('Test passed')
else:
    print('Test failed')
    sys.exit(1)
