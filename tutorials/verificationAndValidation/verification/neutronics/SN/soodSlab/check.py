"""
Checks of the SN slab benchmarks (run by Allrun).

Usage: python3 check.py <cells> ... <problem>:<quadrature> ...
(the runs run/<problem>-<quadrature>/n<cells>, meshes coarse to fine, each
twice as fine as the one before)

One group, slab of thickness 2 r_c, vacuum on both faces. With the polar
cosines mu_d = Uz/|U| and the weights w_d (sum 1) of the quadrature of the
run, the SN equations of the slab are
    mu_d dpsi_d/dz + St psi_d = sum_l (2l + 1) Ss_l P_l(mu_d) phi_l
                                + nuSf phi_0/k,
    phi_l = sum_d w_d P_l(mu_d) psi_d
(the directions with the same mu_d have the same solution; the harmonics
with m > 0 vanish). Three references, computed here:
  - discrete: the same equations on the cells of the run with the upwind
    streaming of SNNeutronics (face value of the upstream cell, zero
    incoming flux): keff must equal it to round-off;
  - continuous in space: diamond difference on 400 and 800 cells,
    extrapolated with order 2: the observed order of the keff error of the
    runs must be 1, and keff extrapolated with order 1 must equal it;
  - transport: keff 1 (LA-13511, "unity to at least five decimal places")
    for the SN equations continuous in space with the double-Gauss set,
    within 1e-5 (PUa-1-0-SL: 1.4e-6) and 5e-5 (PUa-1-2-SL, whose r_c is
    given with 5 digits: 1.4e-5); 16 polar points per half-range instead of
    8 move these values by 5e-7 and 7e-7, and 5e-6 cm on r_c moves keff by
    4.4e-6, so that most of the difference is within the accuracy of the
    benchmark values; for the full-range Gauss-Legendre S8 set, reported
    only.
Tolerances set before the runs with the same Python solver on the
half-thickness of the benchmarks, double Gauss: continuous SN keff
0.9999986 (PUa-1-0-SL) and 0.9999859 (PUa-1-2-SL); upwind keff error
3.3e-4 and 2.9e-4 at 400 cells, order 1.005, keff extrapolated with order 1
from 200 and 400 cells 2.2e-6 and 2.6e-6 from the continuous value.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402

args = sys.argv[1:]
meshes = [int(a) for a in args if ':' not in a]
runs = [a.split(':') for a in args if ':' in a]


def legendre(l, x):
    p0, p1 = 1.0, x
    if l == 0:
        return 1.0
    for n in range(1, l):
        p0, p1 = p1, ((2*n + 1)*x*p1 - n*p0)/(n + 1)
    return p1


def read_quadrature(path):
    """Polar cosines (both signs) and weights (sum 1) of a quadrature file."""
    text = open(path).read()

    def values(name):
        m = re.search(name + r'\s+nonuniform\s+List<scalar>\s+\d+\s*\(([^)]*)\)',
                      text)
        return [float(x) for x in m.group(1).split()]

    ux, uy, uz, w = (values(n) for n in ('directionUxOct', 'directionUyOct',
                                         'directionUzOct',
                                         'directionWeightsOct'))
    mus = [z/math.sqrt(x*x + y*y + z*z) for x, y, z in zip(ux, uy, uz)]
    total = 2*sum(w)
    return mus + [-m for m in mus], [x/total for x in w]*2


def keff_sn(mus, ws, st, ss, nsf, thick, n, scheme, tol=1e-13):
    """keff of the slab, upwind ('step') or diamond difference."""
    h = thick/n
    L = len(ss)
    Pl = [[legendre(l, m) for l in range(L)] for m in mus]
    phi = [[1.0]*n] + [[0.0]*n for _ in range(L - 1)]
    k = 1.0
    fis = [nsf*x for x in phi[0]]
    for outer in range(1000):
        for inner in range(2000):
            new = [[0.0]*n for _ in range(L)]
            for pl, m, w in zip(Pl, mus, ws):
                q = [fis[i]/k + sum((2*l + 1)*ss[l]*pl[l]*phi[l][i]
                                    for l in range(L)) for i in range(n)]
                a = abs(m)/h
                psi_in = 0.0
                for i in (range(n) if m > 0 else range(n - 1, -1, -1)):
                    if scheme == 'step':
                        psic = (q[i] + a*psi_in)/(a + st)
                        psi_in = psic
                    else:
                        psi_out = (q[i] + (a - st/2)*psi_in)/(a + st/2)
                        psic = 0.5*(psi_in + psi_out)
                        psi_in = psi_out
                    for l in range(L):
                        new[l][i] += w*pl[l]*psic
            change = max(abs(x - y) for x, y in zip(new[0], phi[0]))
            phi = new
            if change < tol*max(phi[0]):
                break
        newfis = [nsf*x for x in phi[0]]
        knew = k*sum(newfis)/sum(fis)
        done = abs(knew - k) < tol*k
        k, fis = knew, newfis
        if done:
            return k
    raise RuntimeError('keff_sn: not converged')


checks = v.Checks('SN slab benchmarks of LA-13511, one group')
for problem, quadrature in runs:
    runDir = f'run/{problem}-{quadrature}'
    first = f'{runDir}/n{meshes[0]}'
    nuclearData = f'{first}/constant/neutroRegion/nuclearData'
    removal = v.read_group_list(nuclearData, 'sigmaRemoval')[0]
    nsf = v.read_group_list(nuclearData, 'nuSigmaEff')[0]
    ss = []
    while f'scatteringMatrixP{len(ss)}' in open(nuclearData).read():
        ss.append(v.read_matrix(nuclearData,
                                f'scatteringMatrixP{len(ss)}')[0][0])
    st = removal + ss[0]
    thick = v.read_scalar(f'{first}/system/neutroRegion/blockMeshDict', 'dz')
    mus, ws = read_quadrature(f'{first}/constant/neutroRegion/quadratureSet')
    kd = [keff_sn(mus, ws, st, ss, nsf, thick, n, 'diamond') for n in (400, 800)]
    kCont = v.richardson(kd[0], kd[1], 2)
    doubleGauss = 'doubleGauss' in quadrature
    levels = len(set(round(m, 4) for m in mus if m > 0))
    print(f'{problem}, {quadrature}: {len(mus)//2} directions per octant, '
          f'{levels} polar cosines per half-range, P{len(ss) - 1}; '
          f'continuous SN keff {kCont:.10f} (benchmark 1)')
    print(f'{"cells":>6} {"keff":>18} {"discrete":>18} {"difference":>11} '
          f'{"error":>11} {"order":>7}')
    keffs, errors = [], []
    for i, n in enumerate(meshes):
        case = f'{runDir}/n{n}'
        history = v.keff_history(f'{case}/log.GeN-Foam')
        keff = history[-1]
        kDisc = keff_sn(mus, ws, st, ss, nsf, thick, n, 'step')
        keffs.append(keff)
        errors.append((keff - kCont)/kCont)
        order = v.observed_order(errors[i-1], errors[i]) if i else math.nan
        print(f'{n:>6} {keff:>18.15f} {kDisc:>18.15f} '
              f'{(keff - kDisc)/kDisc:>11.2e} {errors[i]:>11.3e} '
              f'{order:>7.4f}')
        checks.add(f'{problem} {quadrature} {n} cells: keff = discrete',
                   keff, kDisc, 1e-9, relative=True)
    checks.add(f'{problem} {quadrature}: observed order',
               v.observed_order(errors[-2], errors[-1]), 1.0, 0.1)
    checks.add(f'{problem} {quadrature}: keff extrapolated with order 1',
               v.richardson(keffs[-2], keffs[-1], 1), kCont, 1e-5,
               relative=True)
    if doubleGauss:
        checks.add(f'{problem} {quadrature}: continuous SN keff against the '
                   'benchmark', kCont, 1.0,
                   1e-5 if problem == 'PUa-1-0-SL' else 5e-5, relative=True)
    print()
sys.exit(checks.report())
