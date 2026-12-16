"""
Checks of the two-group infinite-medium case (run by Allrun).

Reference, with chi = (1, 0), removal Sr, scattering S01 (0 to 1) and S10
(1 to 0), all read from the nuclearData of the run:
    keff = (nuSf0 Sr1 + nuSf1 S01)/(Sr0 Sr1 - S01 S10)
    flux1/flux0 = S01/Sr1  (group 1 has no fission source)
The solution is uniform, so the scheme adds no error: the tolerances are
round-off with the flux solves converged to 1e-12.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '../../../../common'))
import verification as v  # noqa: E402

case, time = 'run/n4', '1'
nuclearData = f'{case}/constant/neutroRegion/nuclearData'
Sr = v.read_group_list(nuclearData, 'sigmaRemoval')
nuSf = v.read_group_list(nuclearData, 'nuSigmaEff')
S = v.read_matrix(nuclearData, 'scatteringMatrixP0')
S01, S10 = S[0][1], S[1][0]

kRef = (nuSf[0]*Sr[1] + nuSf[1]*S01)/(Sr[0]*Sr[1] - S01*S10)
ratioRef = S01/Sr[1]

keff = v.read_keff(case, time)
flux0 = v.read_field(f'{case}/{time}/neutroRegion/flux0')
flux1 = v.read_field(f'{case}/{time}/neutroRegion/flux1')
ratios = [f1/f0 for f0, f1 in zip(flux0, flux1)]
worst = max(ratios, key=lambda r: abs(r - ratioRef))
history = v.keff_history(f'{case}/log.GeN-Foam')

print(f'k-infinity = {kRef:.15f}, keff = {keff:.15f}')
print(f'flux1/flux0 = {ratioRef:.15f} analytical, cell values '
      f'{min(ratios):.15f} to {max(ratios):.15f}')

checks = v.Checks('Two-group infinite medium, diffusion eigenvalue')
checks.add('keff', keff, kRef, 1e-10, relative=True)
checks.add('flux1/flux0, cell farthest from the reference', worst, ratioRef,
           1e-10, relative=True)
checks.add('keff change at the last power iteration',
           abs(history[-1] - history[-2]), 0.0, 1e-12)

sys.exit(checks.report())
