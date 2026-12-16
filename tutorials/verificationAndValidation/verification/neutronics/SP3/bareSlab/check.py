"""
Checks of the SP3 bare-slab case (run by Allrun).

Usage: python3 check.py <cells> ... (the meshes of run/n<cells>, coarse to
fine, each twice as fine as the one before)

SP3 in eigenvalue mode (SP3Neutronics, one group, discontinuity factor 1),
with Phi0 = phi0 + 2 phi2 and Phi2, F = nuSigmaEff (Phi0 - 2 Phi2):
    -D lap(Phi0) + Sr (Phi0 - 2 Phi2) = F/k
    -D2 lap(Phi2) + SR2 Phi2 - (2/3) Sr Phi0 + (2/3) F/k = 0
with D2 = 3/(7 St), SR2 = (5/3) St + (4/3) Sr, St = Sr + (in-group scattering).
With zero flux on both moments, sin(pi z/L) at the cell centres is an
eigenvector of both discrete Laplacians with eigenvalue mu_h =
(4/h^2) sin^2(pi h/(2L)) (the half-cell distance to the face acts as an
antisymmetric ghost cell); for the continuous problem mu = (pi/L)^2. The
mode amplitudes (a, b) then solve A x = (1/k) u v^T x, A = [[D mu + Sr,
-2 Sr], [-(2/3) Sr, D2 mu + SR2]], u = (1, -2/3), v = nuSigmaEff (1, -2),
so that k = v^T A^-1 u. Cross sections and L read from the runs.
"""

import math
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402

meshes = [int(n) for n in sys.argv[1:]] or [10, 20, 40, 80, 160]
first = f'run/n{meshes[0]}'
nuclearData = f'{first}/constant/neutroRegion/nuclearData'
nuSf = v.read_group_list(nuclearData, 'nuSigmaEff')[0]
Sr = v.read_group_list(nuclearData, 'sigmaRemoval')[0]
D = v.read_group_list(nuclearData, 'D')[0]
St = Sr + v.read_matrix(nuclearData, 'scatteringMatrixP0')[0][0]
L = v.read_scalar(f'{first}/system/neutroRegion/blockMeshDict', 'dz')
D2, SR2 = 3/(7*St), 5/3*St + 4/3*Sr


def keff_sp3(mu):
    a11, a12, a21, a22 = D*mu + Sr, -2*Sr, -2/3*Sr, D2*mu + SR2
    det = a11*a22 - a12*a21
    # A^-1 u with u = (1, -2/3), then v^T (.) with v = nuSf (1, -2)
    x1 = (a22*1 - a12*(-2/3))/det
    x2 = (-a21*1 + a11*(-2/3))/det
    return nuSf*(x1 - 2*x2)


kCont = keff_sp3((math.pi/L)**2)
print(f'continuous SP3 keff {kCont:.12f} (St {St}, D2 {D2:.6f}, SR2 {SR2:.6f})\n')
print(f'{"cells":>6} {"keff":>18} {"discrete SP3":>18} {"difference":>11} '
      f'{"error vs continuous":>20} {"order":>7}')

checks = v.Checks('Bare slab, one-group SP3 eigenvalue, zero flux on both '
                  'moments')
keffs, errors = [], []
for i, n in enumerate(meshes):
    h = L/n
    kDisc = keff_sp3(4/h**2*math.sin(math.pi*h/(2*L))**2)
    keff = v.read_keff(f'run/n{n}', '1')
    keffs.append(keff)
    errors.append((keff - kCont)/kCont)
    order = v.observed_order(errors[i-1], errors[i]) if i else float('nan')
    print(f'{n:>6} {keff:>18.15f} {kDisc:>18.15f} {(keff - kDisc)/kDisc:>11.2e} '
          f'{errors[-1]:>20.4e} {order:>7.4f}')
    checks.add(f'keff = discrete SP3 eigenvalue, {n} cells', keff, kDisc, 1e-10,
               relative=True)
checks.add('observed order against the continuous SP3 keff',
           v.observed_order(errors[-2], errors[-1]), 2.0, 0.2)
checks.add('keff extrapolated with order 2', v.richardson(keffs[-2], keffs[-1], 2),
           kCont, 1e-8, relative=True)
sys.exit(checks.report())
