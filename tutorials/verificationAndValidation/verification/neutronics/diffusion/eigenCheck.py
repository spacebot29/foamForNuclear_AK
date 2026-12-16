"""
Checks shared by the one-group eigenvalue cases of this folder, run by
runCase on meshes each twice as fine as the one before.

Analytical solution, keff = nuSigmaEff/(sigmaRemoval + D B^2):
    slab        thickness L (dz), zero flux at both ends
                B = pi/L, flux ~ sin(pi z/L)
    albedoSlab  thickness L, -D dflux/dn = gamma flux at both ends
                tan(B L/2) = gamma/(D B), flux ~ cos(B (z - L/2))
    cylinder    radius R, zero flux at R
                B = j01/R, flux ~ J0(j01 r/R)
    sphere      radius R, zero flux at R
                B = pi/R, flux ~ sin(pi r/R)/(pi r/R)
    reflectedSlab  core of thickness 2a (lCore) between reflectors of
                thickness b (lRefl), zero flux outside, z = 0 at the centre:
                Dc B tan(B a) = Dr kappa coth(kappa b), kappa^2 = Sr_r/Dr,
                keff = nuSigmaEff_c/(sigmaRemoval_c + Dc B^2),
                flux ~ cos(B z) in the core, cos(B a) sinh(kappa (a + b - |z|))
                /sinh(kappa b) in the reflectors
with the cross sections read from the nuclearData of the runs (zones core
and reflector for the reflected slab), L, R, lCore and lRefl from their
blockMeshDict and gamma from their 0/neutroRegion/defaultFlux (r is x on
the sector meshes of the cylinder and the sphere).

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
          extrapolatedTol=1e-8, iterationTol=1e-12, orderTol=0.2, order=2,
          runDir='run', title=None):
    """Prints the errors on each mesh and the checks; returns the number of
    failed checks. Tolerances on the finest mesh: keffTol (relative),
    shapeTol; extrapolatedTol (relative) on keff extrapolated with the
    expected order from the two finest meshes; iterationTol on the keff
    change at the last power iteration. The observed orders of the keff error
    and, if shapeOrder, of the flux shape error must be within orderTol of
    the expected order. Runs in <runDir>/n<cells>."""

    first = f'{runDir}/n{meshes[0]}'
    nuclearData = f'{first}/constant/neutroRegion/nuclearData'
    zone = 'core' if geometry == 'reflectedSlab' else None
    nuSigmaEff = v.read_group_list(nuclearData, 'nuSigmaEff', zone)[0]
    sigmaRemoval = v.read_group_list(nuclearData, 'sigmaRemoval', zone)[0]
    D = v.read_group_list(nuclearData, 'D', zone)[0]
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
    elif geometry == 'reflectedSlab':
        a = v.read_scalar(blockMeshDict, 'lCore')/2
        b = v.read_scalar(blockMeshDict, 'lRefl')
        size = 2*(a + b)
        Dr = v.read_group_list(nuclearData, 'D', 'reflector')[0]
        kappa = math.sqrt(
            v.read_group_list(nuclearData, 'sigmaRemoval', 'reflector')[0]/Dr)
        # Root of D B tan(B a) - Dr kappa coth(kappa b) in (0, pi/(2a))
        B = v.bisect(lambda x: D*x*math.tan(x*a)
                     - Dr*kappa/math.tanh(kappa*b),
                     1e-9/a, (1 - 1e-12)*math.pi/(2*a))
        axis = 2
        C = math.cos(B*a)/math.sinh(kappa*b)
        shape = lambda z: (math.cos(B*z) if abs(z) <= a  # noqa: E731
                           else C*math.sinh(kappa*(a + b - abs(z))))
    else:
        raise ValueError(f'unknown geometry {geometry}')

    kRef = nuSigmaEff/(sigmaRemoval + D*B**2)

    print(f'Analytical keff = {kRef:.12f} ({geometry}, size {size} m)\n')
    print(f'{"cells":>6} {"keff":>18} {"keff error":>12} {"order":>6} '
          f'{"flux error":>11} {"order":>6} {"last keff change":>17}')

    keffs, kErr, fErr, iterChange = [], [], [], []
    for i, n in enumerate(meshes):
        case = f'{runDir}/n{n}'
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

    title = title or {'slab': 'Bare slab',
                      'albedoSlab': 'Slab with albedoSP3',
                      'cylinder': 'Bare cylinder',
                      'sphere': 'Bare sphere'}[geometry]
    checks = v.Checks(f'{title}, one-group diffusion eigenvalue')
    nf = meshes[-1]
    checks.add(f'keff on {nf} cells', keffs[-1], kRef, keffTol, relative=True)
    checks.add('observed order of the keff error',
               v.observed_order(kErr[-2], kErr[-1]), order, orderTol)
    checks.add(f'keff extrapolated with order {order}',
               v.richardson(keffs[-2], keffs[-1], order), kRef,
               extrapolatedTol, relative=True)
    checks.add(f'flux shape error on {nf} cells', fErr[-1], 0.0, shapeTol)
    if shapeOrder:
        checks.add('observed order of the flux shape error',
                   v.observed_order(fErr[-2], fErr[-1]), order, orderTol)
    checks.add('largest keff change at the last power iteration',
               max(iterChange), 0.0, iterationTol)

    return checks.report()
