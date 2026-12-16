"""
Checks of the SP3 albedo-slab case (run by Allrun).

Usage: python3 check.py <cells> ... (the meshes of run/n<cells>, coarse to
fine, each twice as fine as the one before)

SP3 in eigenvalue mode (one group), equations of ../bareSlab/check.py:
    -D lap(Phi0) + Sr (Phi0 - 2 Phi2) = F/k
    -D2 lap(Phi2) + SR2 Phi2 - (2/3) Sr Phi0 + (2/3) F/k = 0
with F = nuSigmaEff (Phi0 - 2 Phi2), D2 = 3/(7 St), SR2 = (5/3) St +
(4/3) Sr. albedoSP3 with gamma at both ends, outward normal n:
    D dPhi0/dn = -gamma (Phi0 - (3/4) Phi2)
    D2b dPhi2/dn = -gamma ((21/20) Phi2 - (3/20) Phi0),  D2b = 9/(35 St)
(with gamma 1/2 the P3 Marshak vacuum condition: phi1 = Phi0/2 - 3 Phi2/8,
phi3 = -Phi0/8 + 7 Phi2/8). For a trial k, the solution symmetric about
the middle is c1 v1 cos(B z) + c2 v2 cosh(K z), with B^2 and -K^2 the roots
s of det [[D s + A11, A12], [A21, D2 s + A22]] = 0 (A: the operator with
the fission term at that k) and v the null vectors; the two boundary
conditions at z = L/2 give a 2x2 system for (c1, c2), whose determinant
vanishes at the eigenvalue. keff is its largest root below k-infinity
(scan, then bisection).

Tolerances set before the runs from a finite-volume model of the scheme
(face-gradient form of the condition, moments coupled through their face
values): keff error 5.54e-4 at 10 cells, 2.36e-6 at 160, order 1.998;
extrapolated keff 4e-9 from the analytical value. The runs (2026-12-14)
gave the keff of that model to 1e-13 on every mesh.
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
gamma = v.read_scalar(f'{first}/0/neutroRegion/defaultFlux', 'gamma')
D2, SR2, D2b = 3/(7*St), 5/3*St + 4/3*Sr, 9/(35*St)


def boundary_determinant(k):
    f = nuSf/k
    A11, A12, A21, A22 = Sr - f, -2*Sr + 2*f, -2/3*Sr + 2/3*f, SR2 - 4/3*f
    a, b, c = D*D2, D*A22 + D2*A11, A11*A22 - A12*A21
    root = math.sqrt(b*b - 4*a*c)
    rows = []
    for s in ((-b + root)/(2*a), (-b - root)/(2*a)):
        v0, v2 = -A12, D*s + A11
        z = L/2
        if s > 0:
            B = math.sqrt(s)
            g, dg = math.cos(B*z), -B*math.sin(B*z)
        else:
            K = math.sqrt(-s)
            g, dg = math.cosh(K*z), K*math.sinh(K*z)
        rows.append((D*v0*dg + gamma*(v0 - 0.75*v2)*g,
                     D2b*v2*dg + gamma*(21/20*v2 - 3/20*v0)*g))
    return rows[0][0]*rows[1][1] - rows[0][1]*rows[1][0]


kInf = nuSf/Sr
n = 20000
ks = [kInf*(1 - 1e-9) - i*0.5*kInf/n for i in range(n + 1)]
kRef = None
for hi, lo in zip(ks, ks[1:]):
    if boundary_determinant(hi)*boundary_determinant(lo) < 0:
        kRef = v.bisect(boundary_determinant, lo, hi)
        break
print(f'analytical SP3 keff {kRef:.12f} (gamma {gamma}, L {L} m, '
      f'k-infinity {kInf:.6f})\n')
print(f'{"cells":>6} {"keff":>18} {"keff error":>12} {"order":>7} '
      f'{"last keff change":>17}')

keffs, errors = [], []
for i, n in enumerate(meshes):
    case = f'run/n{n}'
    keff = v.read_keff(case, '1')
    history = v.keff_history(f'{case}/log.GeN-Foam')
    keffs.append(keff)
    errors.append((keff - kRef)/kRef)
    order = v.observed_order(errors[i-1], errors[i]) if i else float('nan')
    print(f'{n:>6} {keff:>18.15f} {errors[-1]:>12.4e} {order:>7.4f} '
          f'{abs(history[-1] - history[-2]):>17.3e}')

checks = v.Checks('Slab with albedoSP3 on both moments, one-group SP3 '
                  'eigenvalue')
checks.add(f'keff on {meshes[-1]} cells', keffs[-1], kRef, 4e-6,
           relative=True)
checks.add('observed order of the keff error',
           v.observed_order(errors[-2], errors[-1]), 2.0, 0.2)
checks.add('keff extrapolated with order 2',
           v.richardson(keffs[-2], keffs[-1], 2), kRef, 2e-8, relative=True)
checks.add('keff change at the last iteration, finest mesh',
           abs(history[-1] - history[-2]), 0.0, 1e-12)
sys.exit(checks.report())
