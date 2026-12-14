"""
Checks shared by the one-group, one-zone eigenvalue cases of this folder,
run by runCase on meshes each twice as fine as the one before.

Analytical solution, keff = nuSigmaEff/(sigmaRemoval + D B^2):
    slab        thickness L (dz), zero flux at both ends
                B = pi/L, flux ~ sin(pi z/L)
    albedoSlab  thickness L, -D dflux/dn = gamma flux at both ends
                tan(B L/2) = gamma/(D B), flux ~ cos(B (z - L/2))
    cylinder    radius R, zero flux at R
                B = j01/R, flux ~ J0(j01 r/R)
    sphere      radius R, zero flux at R
                B = pi/R, flux ~ sin(pi r/R)/(pi r/R)
with the cross sections read from the nuclearData of the runs, L or R from
their blockMeshDict and gamma from their 0/neutroRegion/defaultFlux (r is x
on the sector meshes of the cylinder and the sphere).

Flux shape error: volume-weighted RMS difference, at the cell centres, of the
computed and analytical fluxes, each divided by its volume-weighted mean.
"""

import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '../../../common'))
import verification as v  # noqa: E402

TIME = '1'


def check(geometry, meshes, keffTol, shapeTol, shapeOrder=True,
          extrapolatedTol=1e-8, iterationTol=1e-12, orderTol=0.2):
    """Prints the errors on each mesh and the checks; returns the number of
    failed checks. Tolerances on the finest mesh: keffTol (relative),
    shapeTol; extrapolatedTol (relative) on keff extrapolated with order 2
    from the two finest meshes; iterationTol on the keff change at the last
    power iteration. The observed orders of the keff error and, if shapeOrder,
    of the flux shape error must be within orderTol of 2."""

    first = f'run/n{meshes[0]}'
    nuclearData = f'{first}/constant/neutroRegion/nuclearData'
    nuSigmaEff = v.read_group_list(nuclearData, 'nuSigmaEff')[0]
    sigmaRemoval = v.read_group_list(nuclearData, 'sigmaRemoval')[0]
    D = v.read_group_list(nuclearData, 'D')[0]
    blockMeshDict = f'{first}/system/neutroRegion/blockMeshDict'

    if geometry == 'slab':
        size = v.read_scalar(blockMeshDict, 'dz')
        B = math.pi/size
        axis = 2
        shape = lambda r: math.sin(B*r)  # noqa: E731
    elif geometry == 'albedoSlab':
        size = v.read_scalar(blockMeshDict, 'dz')
        gamma = v.read_scalar(f'{first}/0/neutroRegion/defaultFlux', 'gamma')
        # Root of tan(B L/2) - gamma/(D B) in (0, pi/L), by bisection
        B = v.bisect(lambda b: math.tan(b*size/2) - gamma/(D*b),
                     1e-9/size, (1 - 1e-12)*math.pi/size)
        axis = 2
        shape = lambda r: math.cos(B*(r - size/2))  # noqa: E731
    elif geometry == 'cylinder':
        size = v.read_scalar(blockMeshDict, 'R')
        B = v.J0_FIRST_ZERO/size
        axis = 0
        shape = lambda r: v.bessel_j0(B*r)  # noqa: E731
    elif geometry == 'sphere':
        size = v.read_scalar(blockMeshDict, 'R')
        B = math.pi/size
        axis = 0
        shape = lambda r: math.sin(B*r)/(B*r)  # noqa: E731
    else:
        raise ValueError(f'unknown geometry {geometry}')

    kRef = nuSigmaEff/(sigmaRemoval + D*B**2)

    print(f'Analytical keff = {kRef:.12f} ({geometry}, size {size} m)\n')
    print(f'{"cells":>6} {"keff":>18} {"keff error":>12} {"order":>6} '
          f'{"flux error":>11} {"order":>6} {"last keff change":>17}')

    keffs, kErr, fErr, iterChange = [], [], [], []
    for i, n in enumerate(meshes):
        case = f'run/n{n}'
        keff = v.read_keff(case, TIME)
        history = v.keff_history(f'{case}/log.GeN-Foam')
        flux = v.read_field(f'{case}/{TIME}/neutroRegion/flux0')
        r = [c[axis] for c in v.read_field(f'{case}/{TIME}/neutroRegion/C')]
        vol = v.read_field(f'{case}/{TIME}/neutroRegion/V')

        keffs.append(keff)
        kErr.append((keff - kRef)/kRef)
        fErr.append(v.shape_error(flux, [shape(x) for x in r], vol))
        iterChange.append(abs(history[-1] - history[-2]))

        kOrder = v.observed_order(kErr[i-1], kErr[i]) if i else math.nan
        fOrder = v.observed_order(fErr[i-1], fErr[i]) if i else math.nan
        print(f'{n:>6} {keff:>18.15f} {kErr[i]:>12.4e} {kOrder:>6.3f} '
              f'{fErr[i]:>11.4e} {fOrder:>6.3f} {iterChange[i]:>17.3e}')

    title = {'slab': 'Bare slab', 'albedoSlab': 'Slab with albedoSP3',
             'cylinder': 'Bare cylinder', 'sphere': 'Bare sphere'}[geometry]
    checks = v.Checks(f'{title}, one-group diffusion eigenvalue')
    nf = meshes[-1]
    checks.add(f'keff on {nf} cells', keffs[-1], kRef, keffTol, relative=True)
    checks.add('observed order of the keff error',
               v.observed_order(kErr[-2], kErr[-1]), 2.0, orderTol)
    checks.add('keff extrapolated with order 2',
               v.richardson(keffs[-2], keffs[-1], 2), kRef, extrapolatedTol,
               relative=True)
    checks.add(f'flux shape error on {nf} cells', fErr[-1], 0.0, shapeTol)
    if shapeOrder:
        checks.add('observed order of the flux shape error',
                   v.observed_order(fErr[-2], fErr[-1]), 2.0, orderTol)
    checks.add('largest keff change at the last power iteration',
               max(iterChange), 0.0, iterationTol)

    return checks.report()
