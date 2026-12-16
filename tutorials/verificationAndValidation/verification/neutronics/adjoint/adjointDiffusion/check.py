"""
Checks of the adjoint diffusion case (run by Allrun).

- One group, bare slab: the operator is self-adjoint, so that the adjoint
  keff equals the forward keff and adjointFlux0 equals flux0 in shape (both
  divided by their mean).
- Two groups, infinite medium, chi = (1, 0), removal Sr, scattering S01 and
  S10: the adjoint equations
      Sr0 a0 - S01 a1 = nuSf0 a0/k,   Sr1 a1 - S10 a0 = nuSf1 a0/k
  give k = (nuSf0 Sr1 + nuSf1 S01)/(Sr0 Sr1 - S01 S10), as forward, and
  a1/a0 = (nuSf1/k + S10)/Sr1.
- Two groups, reflected slab (core and reflector of different materials):
  the finite-volume diffusion operator is symmetric in space, so that the
  discrete adjoint is the forward operator with the scattering matrix
  transposed and chi and nuSigmaEff exchanged. The adjoint keff equals the
  forward keff, and the adjoint fluxes equal the forward fluxes of the
  transposed data (groups reversed there, so that its down-scattering is
  solved in the forward order), both divided by their mean over the two
  groups.
Inputs read from the runs; the tolerances are round-off.
"""

import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402


def mean_normalised(f):
    m = sum(f)/len(f)
    return [x/m for x in f]


checks = v.Checks('Adjoint diffusion, eigenvalue')

fwd, adj = 'run/forwardSlab/n40', 'run/adjointSlab/n40'
kF, kA = v.read_keff(fwd, '1'), v.read_keff(adj, '1')
phi = mean_normalised(v.read_field(f'{fwd}/1/neutroRegion/flux0'))
psi = mean_normalised(v.read_field(f'{adj}/1/neutroRegion/adjointFlux0'))
shape = v.rms([a - b for a, b in zip(phi, psi)])
print(f'slab: forward keff {kF:.15f}, adjoint keff {kA:.15f}, RMS shape '
      f'difference {shape:.2e}')
checks.add('slab: adjoint keff against forward keff', kA, kF, 1e-10,
           relative=True)
checks.add('slab: adjoint flux shape against forward (RMS)', shape, 0.0, 1e-9)

case = 'run/adjointTwoGroup/n4'
nuclearData = f'{case}/constant/neutroRegion/nuclearData'
Sr = v.read_group_list(nuclearData, 'sigmaRemoval')
nuSf = v.read_group_list(nuclearData, 'nuSigmaEff')
S = v.read_matrix(nuclearData, 'scatteringMatrixP0')
kRef = (nuSf[0]*Sr[1] + nuSf[1]*S[0][1])/(Sr[0]*Sr[1] - S[0][1]*S[1][0])
ratioRef = (nuSf[1]/kRef + S[1][0])/Sr[1]
k2 = v.read_keff(case, '1')
a0 = v.read_field(f'{case}/1/neutroRegion/adjointFlux0')
a1 = v.read_field(f'{case}/1/neutroRegion/adjointFlux1')
a0, a1 = (f if isinstance(f, list) else [f] for f in (a0, a1))
ratios = [b/a for a, b in zip(a0, a1)]
worst = max(ratios, key=lambda r: abs(r - ratioRef))
print(f'two groups: adjoint keff {k2:.15f} (k-infinity {kRef:.15f}), '
      f'adjoint ratio {worst:.15f} ({ratioRef:.15f})')
checks.add('two groups: adjoint keff against k-infinity', k2, kRef, 1e-10,
           relative=True)
checks.add('two groups: adjointFlux1/adjointFlux0, worst cell', worst,
           ratioRef, 1e-10, relative=True)

slab, adjSlab, trSlab = ('run/twoGroupSlab/n48', 'run/adjointTwoGroupSlab/n48',
                         'run/transposedTwoGroupSlab/n48')
kF, kA = v.read_keff(slab, '1'), v.read_keff(adjSlab, '1')
adjoint = (v.read_field(f'{adjSlab}/1/neutroRegion/adjointFlux0')
           + v.read_field(f'{adjSlab}/1/neutroRegion/adjointFlux1'))
transposed = (v.read_field(f'{trSlab}/1/neutroRegion/flux1')
              + v.read_field(f'{trSlab}/1/neutroRegion/flux0'))
shape = v.rms([a - b for a, b in zip(mean_normalised(adjoint),
                                     mean_normalised(transposed))])
print(f'two-group slab: forward keff {kF:.15f}, adjoint keff {kA:.15f}, '
      f'transposed keff {v.read_keff(trSlab, "1"):.15f}, RMS difference of '
      f'the adjoint fluxes from the transposed forward fluxes {shape:.2e}')
checks.add('two-group slab: adjoint keff against forward keff', kA, kF,
           1e-10, relative=True)
checks.add('two-group slab: adjoint fluxes against transposed forward (RMS)',
           shape, 0.0, 1e-9)
sys.exit(checks.report())
