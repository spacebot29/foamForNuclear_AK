"""
Checks of the subcritical-source case (run by Allrun).

Usage: python3 check.py <deltaT> ... (the time steps of run/dt<deltaT>, coarse
to fine, each half the one before)

Reference: P(t)/P(0) of a subcritical system at equilibrium with its source
after the source is multiplied by m at t = 0 (../prke.py,
source_step_response), with Lambda, Beta, lambda and rho (nuclearData), zeta
(subcriticalIndex, reactorState) and m (externalSource) read from the runs.
P at 0.05 s, after the prompt drop (time constant Lambda/(beta + zeta) =
30 microseconds), from the log; at 1 s from reactorState.

The tolerances were set before the runs from implicit Euler on the same
equations: errors at deltaT 0.000625 s +2.5e-6 (0.05 s) and +2.4e-6 (1 s),
observed orders 0.996 and 1.000, values extrapolated with order 1 1.4e-8 and
1e-9 from the analytical ones.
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
times = ['0.05', '1']


def table_value(path):
    with open(path) as f:
        return float(re.search(r'table\s+table\s*\(\s*\(\s*0\s+([^\s)]+)\s*\)',
                               f.read()).group(1))


first = f'run/dt{steps[0]}'
nuclearData = f'{first}/constant/neutroRegion/nuclearData'
Lambda = v.read_scalar(nuclearData, 'promptGenerationTime')
beta = v.read_list(nuclearData, 'Beta')
lam = v.read_list(nuclearData, 'lambda')
rho = table_value(nuclearData)
m = table_value(f'{first}/constant/neutroRegion/externalSource')
zeta = v.read_scalar(f'{first}/0/uniform/reactorState', 'subcriticalIndex')
refs = [prke.source_step_response(m, zeta, rho, Lambda, beta, lam, float(t))
        for t in times]

print(f'zeta {zeta}, m {m}, rho {rho}: analytical P/P(0) = {refs[0]:.12f} at '
      f'{times[0]} s, {refs[1]:.12f} at {times[1]} s\n')
print(f'{"deltaT":>10} {"P(0.05)/P(0)":>16} {"error":>11} '
      f'{"P(1)/P(0)":>16} {"error":>11}')

values = [[], []]
for dt in steps:
    case = f'run/dt{dt}'
    P0 = v.read_scalar(f'{case}/0/uniform/reactorState', 'power')
    with open(f'{case}/log.GeN-Foam') as f:
        log = f.read()
    m05 = re.search(r'^Time = ' + re.escape(times[0])
                    + r'\n(?:.*\n)*?\s*totalPower = (\S+) W', log, re.M)
    values[0].append(float(m05.group(1))/P0)
    values[1].append(
        v.read_scalar(f'{case}/{times[1]}/uniform/reactorState', 'power')/P0)
    print(f'{dt:>10} ' + ' '.join(
        f'{x[-1]:>16.12f} {(x[-1] - r)/r:>11.4e}'
        for x, r in zip(values, refs)))

checks = v.Checks('External source halved, subcritical point kinetics')
for t, x, r in zip(times, values, refs):
    e = [(xi - r)/r for xi in x]
    checks.add(f'P({t} s)/P(0), deltaT {steps[-1]}', x[-1], r, 1e-5,
               relative=True)
    checks.add(f'observed order of the error at {t} s',
               v.observed_order(e[-2], e[-1]), 1.0, 0.2)
    checks.add(f'P({t} s)/P(0) extrapolated with order 1',
               v.richardson(x[-2], x[-1], 1), r, 1e-7, relative=True)

sys.exit(checks.report())
