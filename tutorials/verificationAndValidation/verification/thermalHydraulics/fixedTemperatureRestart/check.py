"""
Checks of the fixedTemperatureRestart case (run by Allrun).

Usage: python3 check.py (the runs run/continuous and run/restart)

Model, from powerModels/fixedTemperature as coded: the surface temperature
of the structure in each cell is advanced at each time step by
    T(t) = T(t - dt) P(t)/P(t - dt),
with P the temperatureTimeProfile, here 600 K at 0 s and 700 K at 10 s
(linear), and T = 600 K at the start: so T(t) = 600 P(t)/P(0) = P(t).

References: T.fixedTemperature in the heater cells equals P(t) at every
written time from 1 to 10 s, in the run straight through and in the run
restarted from its time 5 s. Tolerance 1e-12 relative (products of ratios
of the table values; the restart reads the temperature written with 17
digits). Earlier versions scaled the temperature read at the restart by
P(5)/P(4) once more, so that the restarted run ended 10.9 K higher. The
third run (run/preStart) has the profile value 500 K at -1 s: earlier
versions scaled the temperature at construction by P(0)/P(-1 s) = 600/500,
also at a fresh start, so that T at 1 s was 732 K instead of 610 K.
"""

import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

TOL = 1e-12


def profile(t):
    return 600.0 + 10.0*t


def zone_cells(case, zone):
    with open(f'{case}/constant/fluidRegion/polyMesh/cellZones') as f:
        text = f.read()
    m = re.search(re.escape(zone) + r'\s*\{\s*type\s+cellZone\s*;\s*'
                  r'cellLabels\s+List<label>\s+(\d+)\s*\(([^)]*)\)', text)
    return [int(c) for c in m.group(2).split()]


checks = v.Checks('fixedTemperature: time profile across a restart')
for case in ('run/continuous', 'run/restart', 'run/preStart'):
    cells = zone_cells(case, 'heater')
    worst = 0.0
    for t in range(1, 11):
        T = v.read_field(f'{case}/{t}/fluidRegion/T.fixedTemperature')
        worst = max(worst, max(abs(T[i] - profile(t))/profile(t)
                               for i in cells))
    T10 = v.read_field(f'{case}/10/fluidRegion/T.fixedTemperature')
    print(f'{case}: T at 10 s = {T10[cells[0]]:.12g} K, profile {profile(10)} K')
    checks.add(f'{case}: T at 10 s', T10[cells[0]], profile(10), TOL,
               relative=True)
    checks.add(f'{case}: T - P(t), 1 to 10 s, max rel.diff', worst, 0, TOL)

sys.exit(1 if checks.report() else 0)
