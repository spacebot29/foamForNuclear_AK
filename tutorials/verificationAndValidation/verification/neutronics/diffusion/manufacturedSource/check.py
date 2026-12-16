"""
Checks of the manufactured-source case (run by Allrun).

Usage: python3 check.py <Phi0> <cells> ... (amplitude of the manufactured flux
and the meshes of run/<orthogonal|nonOrthogonal>/n<cells>, coarse to fine,
each twice as fine as the one before)

Error: volume-weighted RMS of flux0 - Phi0 sin(pi x/L) sin(pi y/L) at the
cell centres, divided by Phi0, after one steady time step.

Tolerances set before the runs. Orthogonal meshes: sin(pi x/L) sin(pi y/L)
at the cell centres is an eigenvector of the discrete operator (the half-cell
distance to the zero-flux faces acts as an antisymmetric ghost cell), so
that the discrete flux is the manufactured one times
(2 D B^2 + Sa)/(2 D mu_h + Sa), with B = pi/L, mu_h = (4/h^2) sin^2(pi h/2L)
and Sa = sigmaRemoval - nuSigmaEff/keff: RMS error 3.2e-5 at 128 cells,
order 2.00 (tolerance 5e-5, order 2 +- 0.2). Non-orthogonal meshes: no
prediction; tolerance ten times that of the orthogonal meshes (3e-4) and
order 2 +- 0.2.
"""

import math
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402

Phi0 = float(sys.argv[1]) if len(sys.argv) > 1 else 1e12
meshes = [int(n) for n in sys.argv[2:]] or [8, 16, 32, 64, 128]
tolerances = {'orthogonal': 5e-5, 'nonOrthogonal': 3e-4}

failed = 0
for mesh in ('orthogonal', 'nonOrthogonal'):
    L = v.read_scalar(f'run/{mesh}/n{meshes[0]}/system/neutroRegion/'
                      'blockMeshDict', 'L')
    print(f'\n{mesh} meshes\n')
    print(f'{"cells":>6} {"RMS error/Phi0":>15} {"order":>7} '
          f'{"max non-orthogonality":>22}')
    errors = []
    for i, n in enumerate(meshes):
        case = f'run/{mesh}/n{n}'
        flux = v.read_field(f'{case}/1/neutroRegion/flux0')
        C = v.read_field(f'{case}/1/neutroRegion/C')
        V = v.read_field(f'{case}/1/neutroRegion/V')
        ref = [Phi0*math.sin(math.pi*x/L)*math.sin(math.pi*y/L)
               for x, y, z in C]
        e = math.sqrt(sum(w*(f - r)**2 for f, r, w in zip(flux, ref, V))
                      / sum(V))/Phi0
        errors.append(e)
        with open(f'{case}/log.checkMesh') as f:
            nonOrth = [line.split()[-3] for line in f
                       if 'Mesh non-orthogonality Max' in line]
        order = v.observed_order(errors[i-1], e) if i else float('nan')
        print(f'{n:>6} {e:>15.4e} {order:>7.4f} '
              f'{(nonOrth[0] if nonOrth else "-"):>22}')
    checks = v.Checks(f'Manufactured source, one-group diffusion, {mesh} meshes')
    checks.add(f'RMS flux error on {meshes[-1]} cells per side', errors[-1],
               0.0, tolerances[mesh])
    checks.add('observed order of the flux error',
               v.observed_order(errors[-2], errors[-1]), 2.0, 0.2)
    failed += checks.report()

sys.exit(failed)
