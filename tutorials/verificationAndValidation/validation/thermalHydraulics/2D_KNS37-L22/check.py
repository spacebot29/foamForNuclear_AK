#!/usr/bin/env python3
"""KNS-37 test L22: computed against measured (Huber et al., Nucl. Eng. Des.
100 (1987); digitised series in experimentalResults/, times from the pump
trip, which is at 3 s in the simulation):
- the run ended normally;
- inlet flow, normalised by its value at the trip, 2, 4 and 6 s after the
  trip (pump coast-down and single-phase hydraulics), within 0.03;
- start of boiling: first time with vapour in the bundle (volume average of
  alpha.vapour above 1e-6), against the middle of the interval between the
  last measured zero and the first measured non-zero vapour volume
  (6.11 and 6.41 s), within 0.5 s;
- first reversal of the inlet flow after the start of boiling (flow
  excursion), against the first zero crossing of the measured inlet flow,
  within 0.5 s."""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..', '..', '..', 'common'))
from verification import Checks  # noqa: E402

TRIP = 3.0
PP = 'postProcessing/fluidRegion'


def series(path, column):
    """(time, value) of a postProcessing file; vectors in parentheses are
    split into their components."""
    rows = []
    for line in open(path):
        if line.startswith('#'):
            continue
        v = re.sub(r'[()]', ' ', line).split()
        rows.append((float(v[0]), float(v[column])))
    return rows


def measured(name):
    with open(os.path.join('experimentalResults', name)) as f:
        return [tuple(map(float, l.split(','))) for l in f if l.strip()]


def interpolate(rows, t):
    for (a, va), (b, vb) in zip(rows, rows[1:]):
        if a <= t <= b:
            return va + (vb - va)*(t - a)/(b - a)
    raise ValueError(f'{t} outside the series')


def first_crossing(rows, after):
    """First time after 'after' at which the value goes from positive to
    negative, linearly interpolated."""
    for (a, va), (b, vb) in zip(rows, rows[1:]):
        if a > after and va > 0 >= vb:
            return a + va*(b - a)/(va - vb)
    return float('inf')


checks = Checks('KNS-37 test L22: computed against measured')
try:
    status = int(open('log.exitGeN-Foam').read())
except (OSError, ValueError):
    status = 1
checks.add('run ended normally (exit status)', status, 0, 0)
if status != 0:
    sys.exit(checks.report())

# Inlet flow: z component of the average inlet velocity of the liquid
inlet = series(f'{PP}/inletValues/-2/surfaceFieldValue.dat', 4)
u0 = interpolate(inlet, TRIP)
flow = [(t - TRIP, u/u0) for t, u in inlet]
flowExp = measured('inletMassFlow.txt')
for t in (2.0, 4.0, 6.0):
    checks.add(f'normalised inlet flow {t:.0f} s after the trip',
               interpolate(flow, t), interpolate(flowExp, t), 0.03)

# Start of boiling
alpha = series(f'{PP}/averageValues/-2/volFieldValue.dat', 1)
tBoil = next(t for t, a in alpha if a > 1e-6) - TRIP
volume = measured('totalVapourVolume.txt')
k = next(i for i, (t, v) in enumerate(volume) if v > 0)
tBoilExp = 0.5*(volume[k - 1][0] + volume[k][0])
checks.add('start of boiling after the trip [s]', tBoil, tBoilExp, 0.5)

# First flow reversal after the start of boiling
checks.add('first inlet flow reversal after the trip [s]',
           first_crossing(flow, tBoil), first_crossing(flowExp, tBoilExp),
           0.5)
sys.exit(checks.report())
