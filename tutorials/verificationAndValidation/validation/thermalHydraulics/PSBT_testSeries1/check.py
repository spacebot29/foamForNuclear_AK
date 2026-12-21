#!/usr/bin/env python3
"""PSBT test series 1: void fraction at the measurement height, 1.4 m above
the start of the heated length, in each run at 3 s, against the measured
subchannel-averaged void; checks: each run ended normally, each error within
0.20, mean error within 0.05 and sample standard deviation of the errors
within 0.08. The tutorial mesh has 5 unheated cells over 0.1 m and 70
heated cells over 1.555 m: 1.4 m of heated length is x = 1.5 m, between the
centres of cells 67 and 68 (linear interpolation)."""
import os
import re
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..', '..', '..', 'common'))
from verification import Checks  # noqa: E402

DZ = 1.555/70
X0, X1 = 0.1 + 62.5*DZ, 0.1 + 63.5*DZ
W = (1.5 - X0)/(X1 - X0)


def field(path):
    s = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*'
                  r'\(([^)]*)\)', s)
    return [float(x) for x in m.group(2).split()]


checks = Checks('PSBT test series 1: void fraction at 1.4 m of heated '
                'length, computed against measured')
errors = []
for l in open('series1.dat'):
    if not l.strip() or l.startswith('#'):
        continue
    run, measured = l.split()[0], float(l.split()[5])
    d = os.path.join('run', run)
    try:
        status = int(open(os.path.join(d, 'log.exitGeN-Foam')).read())
        av = field(os.path.join(d, '3', 'fluidRegion', 'alpha.vapour'))
        al = field(os.path.join(d, '3', 'fluidRegion', 'alpha.liquid'))
    except (OSError, ValueError, AttributeError):
        checks.add(f'run {run}: ended normally (exit status)', 1, 0, 0)
        continue
    checks.add(f'run {run}: ended normally (exit status)', status, 0, 0)
    assert len(av) == 75, f'{d}: {len(av)} cells, expected 75'
    a = [v/(v + w) for v, w in zip(av, al)]
    computed = a[67] + W*(a[68] - a[67])
    errors.append(computed - measured)
    checks.add(f'run {run}: void fraction', computed, measured, 0.20)
if len(errors) > 1:
    checks.add('mean error of the void fraction', statistics.mean(errors),
               0, 0.05)
    checks.add('sample standard deviation of the errors',
               statistics.stdev(errors), 0, 0.08)
sys.exit(checks.report())
