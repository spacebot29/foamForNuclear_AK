"""
Checks of the bare-slab verification case (run by Allrun).

Usage: python3 check.py <cells> ... (the meshes of run/n<cells>, coarse to
fine, each twice as fine as the one before)

Reference: one group, bare slab of length L with zero flux on both ends,
    keff = nuSigmaEff/(sigmaRemoval + D (pi/L)^2),  flux ~ sin(pi z/L),
with the cross sections read from the nuclearData of the runs and L from
their blockMeshDict (dz). The finite-volume scheme is second order: the
tolerances below are set from the errors of the discrete eigenvalue problem of
the scheme (keff +3.2e-6 and flux shape 1.8e-5 at 160 cells, order 2.00).
"""

import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '../../../../common'))
import verification as v  # noqa: E402

meshes = [int(n) for n in sys.argv[1:]] or [10, 20, 40, 80, 160]
time = '1'

# Analytical solution from the inputs of the runs
first = f'run/n{meshes[0]}'
nuclearData = f'{first}/constant/neutroRegion/nuclearData'
nuSigmaEff = v.read_group_list(nuclearData, 'nuSigmaEff')[0]
sigmaRemoval = v.read_group_list(nuclearData, 'sigmaRemoval')[0]
D = v.read_group_list(nuclearData, 'D')[0]
L = v.read_scalar(f'{first}/system/neutroRegion/blockMeshDict', 'dz')
kRef = nuSigmaEff/(sigmaRemoval + D*(math.pi/L)**2)

print(f'Analytical keff = {kRef:.12f} (L = {L} m)\n')
print(f'{"cells":>6} {"keff":>18} {"keff error":>12} {"order":>6} '
      f'{"flux error":>11} {"order":>6} {"last keff change":>17}')

kErr, fErr, keffs, iterChange = [], [], [], []
for i, n in enumerate(meshes):
    case = f'run/n{n}'
    keff = v.read_keff(case, time)
    history = v.keff_history(f'{case}/log.GeN-Foam')

    # Flux shape: both normalised to a mean of 1 (mean of sin is 2/pi)
    flux = v.read_field(f'{case}/{time}/neutroRegion/flux0')
    z = [c[2] for c in v.read_field(f'{case}/{time}/neutroRegion/C')]
    mean = sum(flux)/len(flux)
    shapeErr = v.rms([f/mean - math.sin(math.pi*zi/L)*math.pi/2
                      for f, zi in zip(flux, z)])

    keffs.append(keff)
    kErr.append((keff - kRef)/kRef)
    fErr.append(shapeErr)
    iterChange.append(abs(history[-1] - history[-2]))

    kOrder = v.observed_order(kErr[i-1], kErr[i]) if i else float('nan')
    fOrder = v.observed_order(fErr[i-1], fErr[i]) if i else float('nan')
    print(f'{n:>6} {keff:>18.15f} {kErr[i]:>12.4e} {kOrder:>6.3f} '
          f'{shapeErr:>11.4e} {fOrder:>6.3f} {iterChange[i]:>17.3e}')

checks = v.Checks('Bare slab, one-group diffusion eigenvalue')
nf = meshes[-1]
checks.add(f'keff on {nf} cells', keffs[-1], kRef, 5e-6, relative=True)
checks.add('observed order of the keff error', v.observed_order(kErr[-2],
           kErr[-1]), 2.0, 0.2)
checks.add('keff extrapolated with order 2', v.richardson(keffs[-2],
           keffs[-1], 2), kRef, 1e-8, relative=True)
checks.add(f'flux shape RMS error on {nf} cells', fErr[-1], 0.0, 3e-5)
checks.add('observed order of the flux shape error', v.observed_order(fErr[-2],
           fErr[-1]), 2.0, 0.2)
checks.add('largest keff change at the last power iteration',
           max(iterChange), 0.0, 1e-12)

sys.exit(checks.report())
