"""
Checks of the SN infinite-medium case (run by Allrun).

Usage: python3 check.py <quadrature> ... (the runs run/<quadrature>)

Reference: with zero gradient on every boundary no direction leaks, the
solution is uniform and isotropic (the P1 and P2 sources vanish), and with
chi = (1, 0), removal Sr, scattering S01 and S10 (read from the runs)
    keff = (nuSf0 Sr1 + nuSf1 S01)/(Sr0 Sr1 - S01 S10),
    flux1/flux0 = S01/Sr1,
for any quadrature; with one group (run/oneGroup) keff = nuSf0/Sr0. The
tolerances are round-off.
"""

import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402

quadratures = sys.argv[1:]
checks = v.Checks('SN infinite medium, two groups, eigenvalue')
for q in quadratures:
    case = f'run/{q}'
    nuclearData = f'{case}/constant/neutroRegion/nuclearData'
    Sr = v.read_group_list(nuclearData, 'sigmaRemoval')
    nuSf = v.read_group_list(nuclearData, 'nuSigmaEff')
    S = v.read_matrix(nuclearData, 'scatteringMatrixP0')
    kRef = (nuSf[0]*Sr[1] + nuSf[1]*S[0][1])/(Sr[0]*Sr[1] - S[0][1]*S[1][0])
    ratioRef = S[0][1]/Sr[1]
    keff = v.read_keff(case, '1')
    f0 = v.read_field(f'{case}/1/neutroRegion/flux0')
    f1 = v.read_field(f'{case}/1/neutroRegion/flux1')
    f0, f1 = (f if isinstance(f, list) else [f] for f in (f0, f1))
    ratios = [b/a for a, b in zip(f0, f1)]
    worst = max(ratios, key=lambda r: abs(r - ratioRef))
    with open(f'{case}/log.GeN-Foam') as f:
        harmonics = 'spherical harmonics' in f.read()
    print(f'{q:<18} keff {keff:.15f} (k-infinity {kRef:.15f}), flux1/flux0 '
          f'{worst:.15f} ({ratioRef:.15f})')
    checks.add(f'keff, {q}', keff, kRef, 1e-10, relative=True)
    checks.add(f'flux1/flux0, worst cell, {q}', worst, ratioRef, 1e-10,
               relative=True)
    checks.add_minimum(f'anisotropic harmonic source built, {q}',
                       int(harmonics), 1)
case = 'run/oneGroup'
nuclearData = f'{case}/constant/neutroRegion/nuclearData'
kRef = (v.read_group_list(nuclearData, 'nuSigmaEff')[0]
        / v.read_group_list(nuclearData, 'sigmaRemoval')[0])
history = v.keff_history(f'{case}/log.GeN-Foam')
print(f'one group: keff {history[-1]:.15f} (k-infinity {kRef:.15f}), '
      f'{len(history)} iterations, last change '
      f'{abs(history[-1] - history[-2]):.1e}')
checks.add('one group: keff', history[-1], kRef, 1e-10, relative=True)
checks.add('one group: keff change at the last iteration',
           abs(history[-1] - history[-2]), 0.0, 1e-12)
sys.exit(checks.report())
