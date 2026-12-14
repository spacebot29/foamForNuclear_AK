"""
Checks of the GEM case (run by Allrun).

At every time step of run/transient, from the log (writePrecision 16) and
the flow Q written by the function object gemFlow (sum of phi over coreCut):
    sodium level  h = (265 - 539504/(2440.13 + (100 f)^2))/100 - h_ref,
                  f = Q/Q_ref, Q_ref the flow at the start of the transient,
                  Q that at the end of the previous time step (the regions
                  are solved in turn: point kinetics sees the flux of the
                  previous fluid solve)
    reactivity    the map of the GEM term (nuclearData) interpolated
                  linearly at h, end values outside the map.
Both are algebra on the printed values: the tolerances are round-off.
"""

import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../../common'))
import verification as v  # noqa: E402

case = 'run/transient'
term = v.zone_text(f'{case}/constant/neutroRegion/nuclearData', 'GEM')
hRef = float(re.search(r'sodiumLevelRef\s+([^\s;]+)', term).group(1))
mapText = term[term.index('reactivityMap'):]
pairs = [(float(a), float(b)) for a, b in re.findall(
    r'\(\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s*\)',
    mapText[:mapText.index(';')])]


def interpolate(h):
    if h >= pairs[0][0]:
        return pairs[0][1]
    if h <= pairs[-1][0]:
        return pairs[-1][1]
    for (h1, r1), (h2, r2) in zip(pairs[:-1], pairs[1:]):
        if h2 <= h <= h1:
            return r1 + (r2 - r1)*(h - h1)/(h2 - h1)


def level(f):
    return (265 - 539504/(2440.13 + (100*f)**2))/100 - hRef


with open(f'{case}/log.GeN-Foam') as f:
    log = f.read()
rows = []
for t, body in re.findall(r'^Time = (\S+)\n(.*?)(?=^Time = |\Z)', log,
                          re.M | re.S):
    g = re.search(r'-> GEM\s+= (\S+) pcm', body)
    h = re.search(r'GEMSodiumLevel = (\S+) m', body)
    if g and h:
        rows.append((float(g.group(1))*1e-5, float(h.group(1))))
dat = [line.split() for line in
       open(f'{case}/postProcessing/fluidRegion/gemFlow/100/'
            'surfaceFieldValue.dat') if not line.startswith('#')]
Q = [float(q) for t, q in dat]

errH, errRho, intervals = 0.0, 0.0, set()
for i, (rho, h) in enumerate(rows):
    hExp = level(Q[i]/Q[0])
    errH = max(errH, abs(h - hExp))
    errRho = max(errRho, abs(rho - interpolate(h)))
    intervals.update(k for k, ((h1, _), (h2, _)) in
                     enumerate(zip(pairs[:-1], pairs[1:])) if h2 <= h <= h1)

print(f'{len(rows)} time steps, Q from {Q[0]:.10g} to {Q[-1]:.10g}, sodium '
      f'level from {rows[0][1]:.6g} to {rows[-1][1]:.6g} m, GEM reactivity at '
      f'the end {rows[-1][0]*1e5:.6f} pcm, {len(intervals)} map intervals')

checks = v.Checks('GEM reactivity term, point kinetics with a fluid region')
checks.add_minimum('time steps compared', len(rows), 100)
checks.add('largest |sodium level - correlation| [m]', errH, 0.0, 1e-12)
checks.add('largest |reactivity - map at the level|', errRho, 0.0, 1e-12)
checks.add_minimum('map intervals crossed', len(intervals), 5)
sys.exit(checks.report())
