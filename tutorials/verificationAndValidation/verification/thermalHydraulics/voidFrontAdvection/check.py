"""
Checks of the voidFrontAdvection case (run by Allrun).

Usage: python3 check.py (the runs run/porousMULES, run/clearMULES,
run/porousImplicitUpwind)

Both fluids enter at the superficial velocity U = 1 m/s and move without
slip (interfacial drag locked), with equal constant densities and no other
force, so that the mixture moves as a plug at the interstitial velocity
U/(1 - alpha_s): 1 m/s in the clear zone (x < 0.2 m), 2 m/s in the porous
zone (structure volume fraction alpha_s = 0.5). The vapour entering at
x = 0 fills the channel behind a front, which is exactly at
    x_f = t                      for t <= 0.2 s and in the clear control,
    x_f = 0.2 + 2 (t - 0.2) m    for t > 0.2 s in the porous runs
(0.8 m at 0.5 s). References:
  front   the position where the normalised vapour fraction
      alpha_v/(1 - alpha_s) crosses 0.5, by linear interpolation between
      the centres of the cells on either side, against x_f at every written
      time; tolerance one cell (5 mm). The tolerance was chosen after the
      runs made for the limitations page (porous MULES +0.49 cell, clear
      MULES +0.20, porous implicit upwind -0.12 at 0.5 s), not before them.
  vapour volume   the vapour volume in the channel, the sum of alpha_v V
      over the cells, against the volume that entered, U A t (A = 1e-4 m2),
      while no vapour has left: checked at the times when the vapour
      fraction of the last cell is below 1e-12, and printed otherwise. Both
      transport schemes are conservative and the inflow is fixed
      (alpha_v = 1 at the inlet). Tolerance 1e-6 relative. The condition on
      the last cell was added after the first run: the first-order implicit
      upwind transport spreads the front so that vapour reaches the outlet
      before 0.4 s (vapour fraction 0.0099 in the last cell at 0.5 s, and
      6.6e-4 of the volume missing, the outflow estimated from it), while
      with MULES the last cell stays below 1e-40.
"""

import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

N, DX, A, U = 200, 0.005, 1e-4, 1.0
x = [(i + 0.5)*DX for i in range(N)]


def field(case, t, name):
    f = v.read_field(f'{case}/{t}/fluidRegion/{name}')
    return f if isinstance(f, list) else [f]*N


def front(alpha):
    for i in range(N - 1):
        if alpha[i] >= 0.5 > alpha[i + 1]:
            return x[i] + (alpha[i] - 0.5)/(alpha[i] - alpha[i + 1])*DX
    return float('nan')


checks = v.Checks('Void front advected through a porous channel, twoPhase')
for case, porous in (('run/porousMULES', True), ('run/clearMULES', False),
                     ('run/porousImplicitUpwind', True)):
    name = case.split('/')[1]
    print(f'\n{case}\n')
    print(f'{"time [s]":>8} {"front [m]":>12} {"exact [m]":>10} '
          f'{"error [cells]":>14} {"V_v/(U A t) - 1":>16}')
    for t in ('0.1', '0.2', '0.3', '0.4', '0.5'):
        av = field(case, t, 'alpha.vapour')
        a_s = field(case, t, 'alpha.structure')
        xf = front([a/(1 - s) for a, s in zip(av, a_s)])
        tt = float(t)
        exact = tt if (not porous or tt <= 0.2) else 0.2 + 2*(tt - 0.2)
        volume = sum(av)*DX*A
        rel = volume/(U*A*tt) - 1
        left = av[-1] >= 1e-12
        print(f'{t:>8} {xf:>12.6f} {exact:>10.4f} {(xf - exact)/DX:>14.3f} '
              f'{rel:>16.3e}' + ('  (vapour at the outlet: not checked)'
                                 if left else ''))
        checks.add(f'{name} t={t}: front position [m]', xf, exact, DX)
        if not left:
            checks.add(f'{name} t={t}: vapour volume [m3]', volume, U*A*tt,
                       1e-6, relative=True)

sys.exit(checks.report())
