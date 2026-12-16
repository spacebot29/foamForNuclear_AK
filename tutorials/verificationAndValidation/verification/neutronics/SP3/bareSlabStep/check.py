"""
Checks of the SP3 bare-slab transient (run by Allrun).
Usage: python3 check.py <deltaT> ... (the time steps of run/dt<deltaT>, coarse
to fine, each half the one before)

Reference (sp3amplitude.py): Phi0, Phi2 and the precursors keep the shape
sin(pi z/L), an eigenvector of the discrete Laplacian (mu = (4/h^2)
sin^2(pi h/(2L))), and their amplitudes solve M dX/dt + K X = 0 with the
equations of SP3Neutronics; the initial state is the discrete eigenvector of
the eigenvalue stage, the precursors at equilibrium with the fission before
the step. Checks: keff of the eigenvalue stage against the discrete SP3
value; P/P0 at 0.5 and 1 s after the step (from uniform/reactorState) against
implicit Euler on that system on every time step (the solver's scheme, its
iterations converged to 1e-10), and against the exact solution with the
observed order (1) and the value extrapolated with order 1.
Tolerances set before the runs from the model: implicit Euler errors 6.0e-7
(0.5 s) and 1.2e-6 (1 s) at deltaT 0.00125 s, values extrapolated with order
1 within 2e-8 (0.5 s) and 4.2e-8 (1 s) of the exact ones (tolerance 1e-7).
"""

import math
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
sys.path.insert(0, here)
import sp3amplitude  # noqa: E402
import verification as v  # noqa: E402

steps = sys.argv[1:] or ['0.01', '0.005', '0.0025', '0.00125']
eigen = 'run/eigen'
data0 = f'{eigen}/constant/neutroRegion/nuclearData'
data1 = f'run/dt{steps[0]}/constant/neutroRegion/nuclearData'
D = v.read_group_list(data0, 'D')[0]
Sr = v.read_group_list(data0, 'sigmaRemoval')[0]
St = Sr + v.read_matrix(data0, 'scatteringMatrixP0')[0][0]
before = v.read_group_list(data0, 'nuSigmaEff')[0]
after = v.read_group_list(data1, 'nuSigmaEff')[0]
IV = v.read_group_list(data1, 'IV')[0]
beta = v.read_group_list(data1, 'Beta')[0]
lam = v.read_group_list(data1, 'lambda')[0]
L = v.read_scalar(f'{eigen}/system/neutroRegion/blockMeshDict', 'dz')
n = len(v.read_field(f'{eigen}/1/neutroRegion/flux0'))
mu = 4/(L/n)**2*math.sin(math.pi/(2*n))**2

keff = v.read_keff(eigen, '1')
model = sp3amplitude.Model(D, Sr, St, before, after, keff, IV, beta, lam, mu)
kDisc = sp3amplitude.Model(D, Sr, St, before, before, 1.0, IV, beta, lam,
                           mu).keffEigen
times = (0.5, 1.0)
exact = [model.exact(t) for t in times]
print(f'eigenvalue stage: keff {keff:.15f}, discrete SP3 {kDisc:.15f}')
print(f'exact: P/P0 {exact[0]:.12f} (0.5 s), {exact[1]:.12f} (1 s)\n')
print(f'{"deltaT":>10} {"P(0.5)/P0":>16} {"Euler":>16} {"error":>11} '
      f'{"P(1)/P0":>16} {"Euler":>16} {"error":>11}')

checks = v.Checks('Bare-slab transient, one-group SP3, step of 100 pcm')
checks.add('keff of the eigenvalue stage = discrete SP3', keff, kDisc, 1e-10,
           relative=True)
values = [[], []]
for dt in steps:
    case = f'run/dt{dt}'
    P0, P1, P2 = (v.read_scalar(f'{case}/{t}/uniform/reactorState', 'power')
                  for t in ('1', '1.5', '2'))
    euler = model.implicit_euler(float(dt), times)
    row = []
    for x, P, t, r in zip(values, (P1/P0, P2/P0), times, exact):
        x.append(P)
        row.append(f'{P:>16.12f} {euler[t]:>16.12f} {(P - r)/r:>11.3e}')
        checks.add(f'P({t} s)/P0 = implicit Euler, deltaT {dt}', P, euler[t],
                   1e-8, relative=True)
    print(f'{dt:>10} ' + ' '.join(row))
for name, x, r in zip(('P(0.5 s)/P0', 'P(1 s)/P0'), values, exact):
    e = [(xi - r)/r for xi in x]
    checks.add(f'observed order of the error of {name}',
               v.observed_order(e[-2], e[-1]), 1.0, 0.2)
    checks.add(f'{name} extrapolated with order 1',
               v.richardson(x[-2], x[-1], 1), r, 1e-7, relative=True)
sys.exit(checks.report())
