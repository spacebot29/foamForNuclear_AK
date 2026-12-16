"""
Checks of the liquid-fuel drift case (run by Allrun).

Usage: python3 check.py <cells> ... (core cells of run/n<cells>, coarse to
fine, each twice the one before; run/direct<finest> is the direct solve)

Reference: plug flow with transit times tau_c in the core and tau_l outside,
flux and precursor source uniform in the core. Of the precursors of group k
born in the core, the fraction that decays in the core is
    f_k = 1 - (1 - exp(-lambda_k tau_c)) (1 - exp(-lambda_k tau_l))
              / (lambda_k tau_c (1 - exp(-lambda_k (tau_c + tau_l)))),
and the reactivity lost is rho_eq = sum_k beta_k (1 - f_k), compared with
precEquilibriumReactivity of reactorState. Beta, lambda, the velocity and
the lengths are read from the runs.

The tolerances were set before the runs from the exact solution of the
first-order upwind scheme on the same meshes (a periodic recurrence over
the cells): relative error at 160 core cells -1.06e-3, order 0.9975,
rho_eq extrapolated with order 1 -3.7e-6 from the analytical value. The
pseudo-time march (400 steps of 10 s, damping at least
(1 + 10 lambda_min)^-400 = 3e-21) must give the direct steady solve.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402

meshes = [int(n) for n in sys.argv[1:]] or [10, 20, 40, 80, 160]
first = f'run/n{meshes[0]}'
nuclearData = f'{first}/constant/neutroRegion/nuclearData'
beta = v.read_list(nuclearData, 'Beta')
lam = v.read_list(nuclearData, 'lambda')
u = v.read_field(f'{first}/0/neutroRegion/U')[2]
with open(f'{first}/system/neutroRegion/blockMeshDict') as f:
    text = f.read()
z = [float(p[2]) for p in re.findall(
    r'\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)',
    text[text.index('vertices'):text.index('blocks')])]
tc, tl = z[4]/u, (z[8] - z[4])/u


def fraction(l):
    return 1 - ((1 - math.exp(-l*tc))*(1 - math.exp(-l*tl))
                / (l*tc*(1 - math.exp(-l*(tc + tl)))))


ref = sum(b*(1 - fraction(l)) for b, l in zip(beta, lam))
print(f'tau_c {tc} s, tau_l {tl} s, beta {sum(beta)*1e5:.6f} pcm: analytical '
      f'rho_eq {ref*1e5:.10f} pcm\n')
print(f'{"core cells":>10} {"rho_eq [pcm]":>16} {"error":>11} {"order":>7}')


def rho_eq(case):
    return v.read_scalar(f'{case}/0.01/uniform/reactorState',
                         'precEquilibriumReactivity')


values, errors = [], []
for i, n in enumerate(meshes):
    values.append(rho_eq(f'run/n{n}'))
    errors.append((values[-1] - ref)/ref)
    order = v.observed_order(errors[i-1], errors[i]) if i else float('nan')
    print(f'{n:>10} {values[-1]*1e5:>16.10f} {errors[-1]:>11.3e} {order:>7.4f}')
direct = rho_eq(f'run/direct{meshes[-1]}')
print(f'\ndirect steady solve on {meshes[-1]} core cells: {direct*1e5:.10f} pcm')

checks = v.Checks('Liquid-fuel drift, point kinetics, plug flow')
checks.add(f'rho_eq on {meshes[-1]} core cells', values[-1], ref, 2e-3,
           relative=True)
checks.add('observed order of the error',
           v.observed_order(errors[-2], errors[-1]), 1.0, 0.2)
checks.add('rho_eq extrapolated with order 1',
           v.richardson(values[-2], values[-1], 1), ref, 2e-5, relative=True)
checks.add('pseudo-time march against the direct solve', values[-1], direct,
           1e-8, relative=True)

sys.exit(checks.report())
