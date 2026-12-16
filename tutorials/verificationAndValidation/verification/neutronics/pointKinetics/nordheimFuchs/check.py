"""
Checks of the Nordheim-Fuchs case (run by Allrun).

Usage: python3 check.py <deltaT> ... (the time steps of run/dt<deltaT>, coarse
to fine, each half the one before)

Reference, prompt model with energy feedback (delayed neutrons neglected
during the burst): with a = rho0 - beta the reactivity above prompt critical,
b = -alpha/(rho c V) the feedback per unit energy and E the deposited energy,
dP/dt = (a - b E) P/Lambda gives P = P0 + (a E - b E^2/2)/Lambda, so that
    peak power        P0 + a^2/(2 b Lambda)
    deposited energy  (a + sqrt(a^2 + 2 b Lambda P0))/b,
the temperature rise being the energy divided by rho c V. Inputs read from
the runs: Lambda, Beta, rho0 and alpha (nuclearData), rho and c
(thermoMechanicalProperties), P0 (reactorState) and V = P0/(initial power
density).

The solver couples the regions at the start of each time step (feedback from
the temperature of the previous step, solid heated with the power density of
the previous step); point kinetics is implicit Euler. A model of this scheme
reproduced the peak power and temperature rise of a test run (deltaT 1e-4 s,
another reactivity) to all printed digits. The tolerances were set before
the runs from that model: at deltaT 5e-7 s peak power +5.0e-3 and
temperature rise +2.6e-3 from the reference; observed order from the three
finest runs 1.025 and 1.022; values extrapolated with order 1 from the two
finest runs -4e-5 and +4e-5 from the reference (the delayed neutrons, left out
of the reference, account for less than that).
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402

def material_value(props, name):
    """Value of 'name { type constant; value x; }' of
    thermoMechanicalProperties."""
    return float(re.search(r'value\s+([^\s;]+)',
                           v.zone_text(props, name)).group(1))


steps = sys.argv[1:] or ['8e-06', '4e-06', '2e-06', '1e-06', '5e-07']
tEnd = '0.004'

first = f'run/dt{steps[0]}'
nuclearData = f'{first}/constant/neutroRegion/nuclearData'
Lambda = v.read_scalar(nuclearData, 'promptGenerationTime')
beta = sum(v.read_list(nuclearData, 'Beta'))
with open(nuclearData) as f:
    rho0 = float(re.search(r'table\s+table\s*\(\s*\(\s*0\s+([^\s)]+)\s*\)',
                           f.read()).group(1))
alpha = float(re.search(r'coefficient\s+([^\s;]+)\s*;',
                        v.zone_text(nuclearData, 'TSolid')).group(1))
props = f'{first}/constant/solidRegion/thermoMechanicalProperties'
rho = material_value(props, 'density')
c = material_value(props, 'heatCapacity')
P0 = v.read_scalar(f'{first}/0/uniform/reactorState', 'power')
V = P0/v.read_field(f'{first}/0/neutroRegion/powerDensity')
T0 = v.read_field(f'{first}/0/solidRegion/T')

a = rho0 - beta
b = -alpha/(rho*c*V)
PmaxRef = P0 + a*a/(2*b*Lambda)
dTRef = (a + math.sqrt(a*a + 2*b*Lambda*P0))/b/(rho*c*V)

print(f'a = {a:.10g}, b = {b:.6g} 1/J, Lambda = {Lambda}, P0 = {P0} W, '
      f'V = {V} m3')
print(f'Nordheim-Fuchs: peak power {PmaxRef:.10e} W, temperature rise '
      f'{dTRef:.6f} K\n')
print(f'{"deltaT":>8} {"peak power [W]":>18} {"error":>11} '
      f'{"rise [K]":>14} {"error":>11}')

Pmax, dT = [], []
for dt in steps:
    case = f'run/dt{dt}'
    with open(f'{case}/log.GeN-Foam') as f:
        Pmax.append(max(float(x) for x in
                        re.findall(r'totalPower = (\S+) W', f.read())))
    T = v.read_field(f'{case}/{tEnd}/solidRegion/T')
    dT.append((sum(T)/len(T) if isinstance(T, list) else T) - T0)
    print(f'{dt:>8} {Pmax[-1]:>18.10e} {(Pmax[-1] - PmaxRef)/PmaxRef:>11.3e} '
          f'{dT[-1]:>14.6f} {(dT[-1] - dTRef)/dTRef:>11.3e}')


def order3(x):
    """Observed order from the three finest runs, without the reference."""
    return math.log((x[-3] - x[-2])/(x[-2] - x[-1]))/math.log(2)


checks = v.Checks('Nordheim-Fuchs burst, point kinetics and adiabatic solid')
checks.add(f'peak power, deltaT {steps[-1]}', Pmax[-1], PmaxRef, 1e-2,
           relative=True)
checks.add('observed order of the peak power', order3(Pmax), 1.0, 0.2)
checks.add('peak power extrapolated with order 1',
           v.richardson(Pmax[-2], Pmax[-1], 1), PmaxRef, 2e-4, relative=True)
checks.add(f'temperature rise, deltaT {steps[-1]}', dT[-1], dTRef, 5e-3,
           relative=True)
checks.add('observed order of the temperature rise', order3(dT), 1.0, 0.2)
checks.add('temperature rise extrapolated with order 1',
           v.richardson(dT[-2], dT[-1], 1), dTRef, 2e-4, relative=True)

sys.exit(checks.report())
