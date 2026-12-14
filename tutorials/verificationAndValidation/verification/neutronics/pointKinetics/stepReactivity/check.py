"""
Checks of the reactivity-step case (run by Allrun).

Usage: python3 check.py <deltaT> ... (the time steps of run/g<groups>/dt<deltaT>,
coarse to fine, each half the one before)

Reference: P(t)/P(0) = sum_j A_j exp(omega_j t) after a step rho at t = 0 from
equilibrium precursors (../prke.py), with Lambda, Beta, lambda and rho read
from the nuclearData of the runs; P from uniform/reactorState at 0 and 1 s.

The tolerances were set before the runs from the implicit Euler integration
of the same equations (+100 pcm, P(1 s)/P(0) 1.6006 with one group, 1.8496
with six): relative error at deltaT 0.000625 s 6.2e-7 (one group) and
-3.8e-6 (six), observed order 1.000 and 0.9995, P(1 s) extrapolated with
order 1 from the two finest steps 2e-11 and 3e-9 from the analytical value.
The run with six groups and deltaT 0.01 s gave the predicted P to 1e-12.
"""

import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..'))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import prke  # noqa: E402
import verification as v  # noqa: E402

steps = sys.argv[1:] or ['0.01', '0.005', '0.0025', '0.00125', '0.000625']
tEnd = '1'
tolerances = {1: (2e-6, 1e-8), 6: (1e-5, 1e-7)}  # final step, extrapolated

failed = 0
for groups in (1, 6):
    first = f'run/g{groups}/dt{steps[0]}'
    nuclearData = f'{first}/constant/neutroRegion/nuclearData'
    Lambda = v.read_scalar(nuclearData, 'promptGenerationTime')
    beta = v.read_list(nuclearData, 'Beta')
    lam = v.read_list(nuclearData, 'lambda')
    with open(nuclearData) as f:
        rho = float(re.search(r'table\s+table\s*\(\s*\(\s*0\s+([^\s)]+)\s*\)',
                              f.read()).group(1))
    ref, sumA = prke.step_response(rho, Lambda, beta, lam, float(tEnd))
    assert abs(sumA - 1) < 1e-10, f'residues sum to {sumA}'

    print(f'\n{groups} group(s), rho {rho}, Lambda {Lambda}: analytical '
          f'P({tEnd} s)/P(0) = {ref:.12f}\n')
    print(f'{"deltaT":>10} {"P/P(0)":>18} {"error":>12} {"order":>7}')
    ratios, errors = [], []
    for i, dt in enumerate(steps):
        case = f'run/g{groups}/dt{dt}'
        P0 = v.read_scalar(f'{case}/0/uniform/reactorState', 'power')
        P = v.read_scalar(f'{case}/{tEnd}/uniform/reactorState', 'power')
        ratios.append(P/P0)
        errors.append((P/P0 - ref)/ref)
        order = v.observed_order(errors[i-1], errors[i]) if i else float('nan')
        print(f'{dt:>10} {P/P0:>18.12f} {errors[i]:>12.4e} {order:>7.4f}')

    finalTol, extrapolatedTol = tolerances[groups]
    checks = v.Checks(f'Reactivity step, point kinetics, {groups} group(s)')
    checks.add(f'P({tEnd} s)/P(0) with deltaT {steps[-1]}', ratios[-1], ref,
               finalTol, relative=True)
    checks.add('observed order of the error',
               v.observed_order(errors[-2], errors[-1]), 1.0, 0.2)
    checks.add(f'P({tEnd} s)/P(0) extrapolated with order 1',
               v.richardson(ratios[-2], ratios[-1], 1), ref, extrapolatedTol,
               relative=True)
    failed += checks.report()

sys.exit(failed)
