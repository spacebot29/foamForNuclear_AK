"""
Checks of the channelStartUp case (run by Allrun).

Usage: python3 check.py <mode> ... (the runs run/<mode>/steady_dt0.1,
steady_dt1 and startUp_dt0.1, _dt0.05, _dt0.025)

Analysis, from the equations of onePhase as coded (UEqn_1p.H, pEqn_1p.H,
pEqnf_1p.H), for a clear fluid (alpha = 1) at a steady state, where
U = U^o and phi = phi^o:
- faceCentered: the cell momentum matrix has no time term (the time
  derivative is in the face equation, where it vanishes at the steady
  state), so the steady state does not depend on the time step dt;
- cellCentered and cellCenteredFaceReconstruction: the diagonal of the
  momentum matrix is A = a + c, a from convection and viscosity and
  c = alpha rho/dt, and HbyA holds c U^o/A. The face flux is the flux of
  HbyA plus the correction (phi^o - flux(U^o)) interpolate(c/A) (ddtCorr):
  where 1/A is uniform the steady face-flux equation reduces to
  a phi = flux(H') - snGrad(p)|Sf|, independent of dt; where A varies
  between neighbouring cells (wall cells, boundary cells) a dependence
  remains, of the order of the variation of c/A times the variation of U.
  cellCenteredFaceReconstruction takes the cell velocity from the face
  fluxes. cellCentered takes U = HbyA - reconstruct((alpha/A)_f snGrad(p)
  |Sf|): at the steady state
      U = (H' - reconstruct(G))/a
          - ((a + c)/a) reconstruct(((1/A)_f - 1/A) G),   G = snGrad(p)|Sf|,
  and the last term depends on dt where A varies between neighbouring
  cells, whatever the face flux.
Checks, for each mode:
- the steady state is reached: the velocity changes by less than 1e-7 of
  the inlet velocity U0 between 200 and 300 s (fixed before the runs);
- the pressure drop (mean p on the inlet patch minus that on the outlet
  patch) and the cell velocities at 300 s with dt = 1 s against dt = 0.1 s.
  Tolerances: faceCentered 1e-6 (relative to the pressure drop and to U0:
  the steady state should not depend on dt, up to the convergence of the
  runs), fixed before the runs. Cell-centred modes: 1e-3 of the pressure
  drop and 2e-3 of U0, below the spatial discretization error of this mesh,
  estimated by the difference between the steady states of faceCentered and
  cellCenteredFaceReconstruction (1.6e-3 to 1.8e-3 of the pressure drop,
  3.2e-3 to 3.6e-3 of U0). These two tolerances were set after exploratory
  runs, which gave 1.7e-4 and 6.5e-4 in cellCenteredFaceReconstruction
  (1.1e-2 and 2.1e-2 before the correction ddtCorr, listed in the changes
  of the guide), and 3.1e-3 and 2.0e-2 in cellCentered (3.3e-3 and 1.9e-2
  before the correction): the
  steady state of cellCentered depends on dt (the pressure drop is 0.157228,
  0.157305, 0.157791 and 0.158556 Pa with dt = 10, 1, 0.1 and 0.01 s; the
  largest velocity differences are in the wall cells near the inlet; three
  outer iterations instead of one change nothing): for cellCentered the
  three quantities below are printed for information and not checked, and
  the dependence is stated in the limitations of the guide;
- the observed order in time of the pressure drop at 4 s, from dt = 0.1,
  0.05 and 0.025 s, p = log2((f_0.1 - f_0.05)/(f_0.05 - f_0.025)). Implicit
  Euler is first order, but at these time steps the order is not asymptotic
  (exploratory runs gave orders from 0.15 to 3 at 1, 2, 3 and 4 s, with
  the ramp ending at 2 s), so that the check asks only that the result
  converge: p > 0 (differences of opposite signs give p = -inf).
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

modes = sys.argv[1:] or ['faceCentered', 'cellCenteredFaceReconstruction',
                         'cellCentered']

TOL_REACHED = 1e-7
TOL = {'faceCentered': (1e-6, 1e-6),
       'cellCenteredFaceReconstruction': (1e-3, 2e-3),
       'cellCentered': (1e-3, 2e-3)}
#- Modes whose steady state depends on dt: values printed, not checked
INFO_ONLY = ('cellCentered',)


def U0(case):
    """Inlet velocity at the end of the ramp (last row of its table)."""
    with open(f'{case}/0/fluidRegion/U') as f:
        text = f.read()
    rows = re.findall(r'\(\s*([0-9.e+-]+)\s+\(([^()]*)\)\s*\)', text)
    return float(rows[-1][1].split()[0])


def state(case, t):
    region = f'{case}/{t}/fluidRegion'
    U = v.read_field(f'{region}/U')
    pin = v.read_patch(f'{region}/p', 'inlet')
    pout = v.read_patch(f'{region}/p', 'outlet')
    return U, sum(pin)/len(pin) - sum(pout)/len(pout)


def max_diff(Ua, Ub):
    return max(math.sqrt(sum((x - y)**2 for x, y in zip(a, b)))
               for a, b in zip(Ua, Ub))


checks = v.Checks('Start-up of a clear-fluid channel and the time step, '
                  'onePhase')

for mode in modes:
    tolDp, tolU = TOL[mode]
    info = mode in INFO_ONLY
    u0 = U0(f'run/{mode}/steady_dt1')
    steady = {}
    for dt in ('0.1', '1'):
        case = f'run/{mode}/steady_dt{dt}'
        U200, _ = state(case, 200)
        steady[dt] = state(case, 300)
        checks.add(f'{mode}: steady at 300 s, dt {dt} s: max |dU|/U0',
                   max_diff(steady[dt][0], U200)/u0, 0, TOL_REACHED)
    dp1, dp01 = steady['1'][1], steady['0.1'][1]
    dU = max_diff(steady['1'][0], steady['0.1'][0])/u0
    print(f'\n{mode}: steady pressure drop {dp01:.12g} Pa (dt 0.1 s), '
          f'{dp1:.12g} Pa (dt 1 s); largest velocity difference '
          f'{dU:.3e} U0')
    if info:
        print(f'{mode}: not checked (the steady state depends on dt, see '
              f'the header): pressure drop {abs(dp1 - dp01)/dp01:.3e} '
              f'relative, velocity {dU:.3e} U0')
    else:
        checks.add(f'{mode}: steady pressure drop, dt 1 vs 0.1 s', dp1,
                   dp01, tolDp, relative=True)
        checks.add(f'{mode}: steady velocity, dt 1 vs 0.1 s, max |dU|/U0',
                   dU, 0, tolU)

    f = [state(f'run/{mode}/startUp_dt{dt}', 4)[1]
         for dt in ('0.1', '0.05', '0.025')]
    d1, d2 = f[0] - f[1], f[1] - f[2]
    order = math.log2(d1/d2) if d1*d2 > 0 else float('-inf')
    print(f'{mode}: pressure drop at 4 s {f[0]:.10g}, {f[1]:.10g}, '
          f'{f[2]:.10g} Pa (dt 0.1, 0.05, 0.025 s), observed order '
          f'{order:.3f}')
    if not info:
        checks.add_minimum(f'{mode}: observed order, pressure drop at 4 s',
                           order, 0.0)

sys.exit(checks.report())
