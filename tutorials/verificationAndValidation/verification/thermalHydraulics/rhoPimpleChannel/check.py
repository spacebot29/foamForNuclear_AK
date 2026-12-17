"""
Checks of the rhoPimpleChannel case (run by Allrun).

Usage: python3 check.py <ny> ... (the runs run/ny<ny>)

Reference, fixed before the runs. In the developed part of a plane channel
of height h, the velocity u(y) is the same in every column and the pressure
is uniform across and linear along x, with gradient -G; convection and the
term div(mu dev2(T(grad(U)))) vanish, and the cell momentum equations of
the finite-volume scheme (linear interpolation, faces at mu (u_N - u_P)/dy,
no-slip walls at dy/2 from the first cell centres) are solved exactly by
the parabola plus a uniform shift:
    u_j = (G/(2 mu)) y_j (h - y_j) + G dy^2/(8 mu),
so that the flow rate U h gives
    G_N = 12 mu U/(h^2 + 2 dy^2) = G_P/(1 + 2/N^2),
with G_P = 12 mu U/h^2 the Poiseuille gradient and N the number of cells
across. Summed over a column, the same equations give the momentum balance
of the section, G h = 2 tau_w, with tau_w = mu u_1/(dy/2) from the
velocity of the wall cells. Checks, for each mesh, over the columns with
centres between x = 0.05 and 0.09 m:
- the gradient of the written p (mean over each column, between the first
  and the last of these columns) against G_N;
- 2 tau_w/h, from the written U, against that gradient: the pressure the
  written velocity balances is the written pressure;
- the velocity of every cell against u_j (relative to U).
Relative tolerance 1e-8: from the inlet, where the velocity is uniform, the
disturbance of the developed flow falls as exp(-8.4 x/h) at low Re
(slowest creeping-flow eigenvalue, 4.21 on the half height); the slowest
viscous transient decays as exp(-pi^2 nu t/h^2); the round-off of p
(1e5 Pa, 17 digits) is 1e-11 Pa against a pressure difference of 447 Pa
or more between the columns. The first runs, to 0.5 s with the columns
from x = 0.04 m, passed with differences up to 1.05e-9 with 20 cells
across: 1e-9 left by the development in the column at x = 0.041 m (a
slower decay than the estimate, on cells of aspect ratio 4) and
oscillations of 1e-9 between the columns that were still decaying in time
(4e-8 at 0.4 s). The end time and the first column were then moved to 1 s
and 0.05 m; the tolerance was not changed.
Also: the observed order of G against G_P from the two meshes, equal to
log(e_10/e_20)/log 2 with e_N = 1/(1 + 2/N^2) - 1 (1.979 with N = 10 and
20), tolerance 1e-4.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

meshes = [int(n) for n in sys.argv[1:]] or [10, 20]
TOL = 1e-8


def times(case):
    return sorted((d for d in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
                  key=float)


def bounding_box(case):
    with open(f'{case}/constant/fluidRegion/polyMesh/points') as f:
        text = re.sub(r'//[^\n]*', ' ', f.read())
    pts = [tuple(float(x) for x in t.split())
           for t in re.findall(r'\(([^()]*)\)', text.split('(', 1)[1])]
    return [(min(p[k] for p in pts), max(p[k] for p in pts)) for k in range(3)]


checks = v.Checks('Laminar channel with rhoPimpleFoam')
errors = {}

for ny in meshes:
    case = f'run/ny{ny}'
    props = f'{case}/constant/fluidRegion/thermophysicalProperties'
    mu = v.read_scalar(props, 'mu')
    Ub = v.read_patch(f'{case}/0/fluidRegion/U', 'inlet')[0][0]
    box = bounding_box(case)
    L, h = box[0][1] - box[0][0], box[1][1] - box[1][0]
    t = times(case)[-1]
    U = v.read_field(f'{case}/{t}/fluidRegion/U')
    p = v.read_field(f'{case}/{t}/fluidRegion/p')
    if isinstance(p, float):
        p = [p]*len(U)      # a uniform written pressure
    nx = len(p)//ny
    assert nx*ny == len(p)
    dx, dy = L/nx, h/ny
    # Cells in rows of nx along x (blockMesh order), from y = 0
    cols = [i for i in range(nx) if 0.05 <= (i + 0.5)*dx <= 0.09]
    pcol = [sum(p[j*nx + i] for j in range(ny))/ny for i in cols]
    G = (pcol[0] - pcol[-1])/((cols[-1] - cols[0])*dx)
    GN = 12*mu*Ub/(h*h + 2*dy*dy)
    GP = 12*mu*Ub/(h*h)
    tau = sum(mu*(U[i][0] + U[(ny - 1)*nx + i][0])/2/(dy/2)
              for i in cols)/len(cols)
    errU = 0.0
    for i in cols:
        for j in range(ny):
            y = (j + 0.5)*dy
            u = GN/(2*mu)*y*(h - y) + GN*dy*dy/(8*mu)
            errU = max(errU, abs(U[j*nx + i][0] - u)/Ub)
    errors[ny] = G/GP - 1
    print(f'\nny = {ny} (time {t}): gradient of the written p {G:.12g} Pa/m, '
          f'discrete solution {GN:.12g}, Poiseuille {GP:.12g} '
          f'({G/GP - 1:+.6e}); 2 tau_w/h = {2*tau/h:.12g} Pa/m')
    checks.add(f'ny {ny}: gradient of the written p', G, GN, TOL,
               relative=True)
    checks.add(f'ny {ny}: 2 tau_w/h (written U) vs gradient of written p',
               2*tau/h, G if G else float('nan'), TOL, relative=True)
    checks.add(f'ny {ny}: velocity profile, max |u - u_j|/U', errU, 0, TOL)

if len(meshes) == 2:
    a, b = meshes
    expected = math.log((1/(1 + 2/a**2) - 1)/(1/(1 + 2/b**2) - 1))/math.log(
        b/a)
    observed = (math.log(errors[a]/errors[b])/math.log(b/a)
                if errors[a]*errors[b] > 0 else float('nan'))
    checks.add(f'observed order of G against Poiseuille, ny {a}/{b}',
               observed, expected, 1e-4)

sys.exit(checks.report())
