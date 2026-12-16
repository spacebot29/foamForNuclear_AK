"""
Checks of the slab-transient case (run by Allrun).

Usage: python3 check.py <deltaT> ... (the time steps of run/dt<deltaT>, coarse
to fine, each half the one before)

Reference: the flux of the eigenvalue stage is the fundamental mode of the
discrete slab and a uniform change of nuSigmaEff keeps it, so that the
amplitude obeys the point-kinetics equations with
    Lambda = keff IV/nuSigmaEff',   rho = 1 - nuSigmaEff/nuSigmaEff'
(keff of the eigenvalue stage, nuSigmaEff before and nuSigmaEff' after the
step) and the precursors at 1 - rho of the new equilibrium, since they were
produced by the fission rate before the step (../../pointKinetics/prke.py,
step_response with gamma = 1 - rho). Inputs read from the runs; P from
uniform/reactorState at 1 (start), 1.5 and 2. alpha: ln(P(2)/P(1.5))/0.5,
against the largest root of the inhour equation (the other root, about
-1.5e5 1/s, has decayed).

With aitkenAcceleration true (run/aitken) the inner iterations are
accelerated (Aitken extrapolation of the group integrals); a test run gave
the result without it to 8e-10, so the tolerance is 1e-8, and the
extrapolation must be applied at least once (checked from the log).

A test run (deltaT 0.01 s) matched implicit Euler on these equations to
2.6e-10 at every compared step. The tolerances were set before the runs from
that model: at deltaT 0.000625 s errors +3.1e-7 (0.5 s), +6.2e-7 (1 s) and
+1.4e-5 (alpha), observed order 1.000, values extrapolated with order 1
below 1e-9 from the analytical ones.
"""

import math
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../pointKinetics'))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import prke  # noqa: E402
import verification as v  # noqa: E402

steps = sys.argv[1:] or ['0.01', '0.005', '0.0025', '0.00125', '0.000625']

eigen = 'run/eigen'
keff = v.read_keff(eigen, '1')
before = v.read_group_list(f'{eigen}/constant/neutroRegion/nuclearData',
                           'nuSigmaEff')[0]
stepData = f'run/dt{steps[0]}/constant/neutroRegion/nuclearData'
after = v.read_group_list(stepData, 'nuSigmaEff')[0]
IV = v.read_group_list(stepData, 'IV')[0]
beta = v.read_group_list(stepData, 'Beta')
lam = v.read_group_list(stepData, 'lambda')

Lambda = keff*IV/after
rho = 1 - before/after
refs = [prke.step_response(rho, Lambda, beta, lam, t, 1 - rho)[0]
        for t in (0.5, 1.0)]
alphaRef = prke.inhour_roots(rho, Lambda, beta, lam)[0]

print(f'keff {keff:.15f}, rho {rho:.12g}, Lambda {Lambda:.6e} s')
print(f'analytical: P/P0 {refs[0]:.12f} (0.5 s), {refs[1]:.12f} (1 s), '
      f'alpha {alphaRef:.12f} 1/s\n')
print(f'{"deltaT":>10} {"P(0.5)/P0":>16} {"error":>11} {"P(1)/P0":>16} '
      f'{"error":>11} {"alpha":>14} {"error":>11}')

values = [[], [], []]
for dt in steps:
    case = f'run/dt{dt}'
    P0, P1, P2 = (v.read_scalar(f'{case}/{t}/uniform/reactorState', 'power')
                  for t in ('1', '1.5', '2'))
    for x, val in zip(values, (P1/P0, P2/P0, math.log(P2/P1)/0.5)):
        x.append(val)
    print(f'{dt:>10} ' + ' '.join(
        f'{x[-1]:>{w}.{d}f} {(x[-1] - r)/r:>11.3e}'
        for x, r, w, d in zip(values, refs + [alphaRef], (16, 16, 14),
                              (12, 12, 10))))

checks = v.Checks('Slab transient, one-group diffusion, step of 100 pcm')
for name, x, r, tol, tolR in [
        ('P(0.5 s)/P0', values[0], refs[0], 1e-6, 1e-8),
        ('P(1 s)/P0', values[1], refs[1], 2e-6, 1e-8),
        ('alpha', values[2], alphaRef, 5e-5, 1e-7)]:
    e = [(xi - r)/r for xi in x]
    checks.add(f'{name}, deltaT {steps[-1]}', x[-1], r, tol, relative=True)
    checks.add(f'observed order of the error of {name}',
               v.observed_order(e[-2], e[-1]), 1.0, 0.2)
    checks.add(f'{name} extrapolated with order 1',
               v.richardson(x[-2], x[-1], 1), r, tolR, relative=True)

# Aitken acceleration of the inner iterations: the finest time step again,
# with aitkenAcceleration true
P0, P1, P2 = (v.read_scalar(f'run/aitken/{t}/uniform/reactorState', 'power')
              for t in ('1', '1.5', '2'))
with open('run/aitken/log.GeN-Foam') as f:
    log = f.read()
applied = log.count('Intra-step Aitken acceleration no')
print(f'\nAitken: applied {applied} times, refused '
      f'{log.count("Aitken not performed")} times')
checks.add_minimum('Aitken acceleration applied (number of times)',
                   applied, 1)
checks.add('P(1 s)/P0 with Aitken, against the run without', P2/P0,
           values[1][-1], 1e-8, relative=True)
checks.add('alpha with Aitken, against the run without',
           math.log(P2/P1)/0.5, values[2][-1], 1e-8, relative=True)

sys.exit(checks.report())
