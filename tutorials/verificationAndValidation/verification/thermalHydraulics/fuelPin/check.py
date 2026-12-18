"""
Checks of the fuelPin case (run by Allrun).

Usage: python3 check.py (the runs run/transient, run/steady and
run/steadyFine)

Model, from powerModels/nuclearFuelPin as coded: in each cell, after each
energy solve, the pin temperature at Nf fuel and Nc cladding nodes (nodes on
the inner and outer surface of the fuel and of the cladding, spacings
dr_f = (r_fo - r_fi)/(Nf - 1) and dr_c = (r_co - r_ci)/(Nc - 1)) is advanced
by one implicit-Euler step of the radial heat equation in finite volumes:
node i holds the ring between the midpoints to its neighbours (a half ring
at a surface), of area A_i, with heat capacity (rho c_p)_i A_i and, in the
fuel, the power q''' A_i per unit length (q''' per unit volume of fuel:
the input cellPowerDensity over alpha (r_fo^2 - r_fi^2)/r_co^2); faces between nodes carry 2 pi k (r + dr/2)/dr (T_i -
T_i+1), the gap 2 pi r_fo h_gap (T_fo - T_ci), the outer surface
2 pi r_co H (T_co - T*), with T* the fluid temperature. The fluid enthalpy is
held at the value of T_f = 500 K by the fvOptions constraint, so that
T* = T_f in every outer iteration.
References, fixed before the runs:
- energy balance of each time step of run/transient: the energy stored in
  the pin, sum_i (rho c_p)_i A_i (T_i^n - T_i^n-1) with the exact ring
  areas A_i = pi (r_out^2 - r_in^2) computed here from the radii, equals
  dt (q''' pi (r_fo^2 - r_fi^2) - 2 pi r_co H (T_co^n - T_f)), with T_i
  the written node temperatures (Trad.nuclearFuelPin) and T_co the written
  Tco.nuclearFuelPin: relative tolerance 1e-10 of the energy produced in a
  step. The ring areas sum to the cross-sections of the fuel and of the
  cladding; the code holds this balance only if it uses these areas;
- steady temperatures (run/steady, 600 s, about 55 time constants of the
  slowest radial mode, 11 s with the fuel conductivity of 2 W/(m K):
  change of Tfi below 1e-10 K between 450 and 600 s):
  T_co = T_f + q'/(2 pi r_co H), the gap drop q'/(2 pi r_fo h_gap) and, for
  solid fuel, the fuel drop q''' r_fo^2/(4 k_f), which the finite volumes
  above give exactly (tolerances 1e-9 K and 1e-10 relative); the cladding
  drop q' ln(r_co/r_ci)/(2 pi k_c), which they approximate to second order:
  the discrete drop q' sum_j dr_c/(2 pi k_c (r_j + dr_c/2)) to 1e-10
  relative, and the observed order from run/steady and run/steadyFine
  (half the spacings) 2, tolerance 0.05.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

T_STD = 298.15      # OpenFOAM's standard temperature, origin of hConst


def uncommented(path):
    with open(path) as f:
        text = re.sub(r'/\*.*?\*/', ' ', f.read(), flags=re.S)
    return re.sub(r'//[^\n]*', ' ', text)


def block(text, name):
    """Text of the dictionary 'name { ... }' that occurs once in text."""
    starts = [m.end() for m in re.finditer(
        r'(?:^|\s)"?' + re.escape(name) + r'"?\s*\{', text)]
    if len(starts) != 1:
        raise ValueError(f'{len(starts)} dictionaries {name}, expected one')
    depth, i = 1, starts[0]
    while depth:
        depth += {'{': 1, '}': -1}.get(text[i], 0)
        i += 1
    return text[starts[0]:i - 1]


def entry(text, key):
    """Scalar entry 'key value;' of the top level of a dictionary text."""
    top, depth = [], 0
    for c in text:
        depth += {'{': 1, '}': -1}.get(c, 0)
        top.append(c if depth == 0 or c == '}' else ' ')
    m = re.findall(r'(?:^|[\s;}])' + re.escape(key) + r'\s+([^\s;]+)\s*;',
                   ''.join(top))
    if len(m) != 1:
        raise ValueError(f'{len(m)} entries {key}, expected one')
    return float(m[0])


def times(case):
    return sorted((d for d in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
                  key=float)


def trad(path):
    """Node temperatures of every cell, from a scalarFieldField file."""
    with open(path) as f:
        text = f.read()
    tok = text[text.index('* //') + 4:].replace('(', ' ( ') \
        .replace(')', ' ) ').split()
    n, pos, cellsT = int(tok[0]), 2, []
    for _ in range(n):
        m = int(tok[pos])
        cellsT.append([float(x) for x in tok[pos + 2:pos + 2 + m]])
        pos += m + 3
    return cellsT


def cells(value, n):
    """A field read by read_field as a list of n values."""
    return [value]*n if isinstance(value, float) else list(value)


def inputs(case):
    phase = uncommented(f'{case}/constant/fluidRegion/phaseProperties')
    power = block(block(block(phase, 'structureProperties'), 'heater'),
                  'powerModel')
    htc = block(block(phase, 'heatTransferModels'), 'heater')
    assert re.search(r'type\s+constant\s*;', htc)
    p = {k: entry(power, k) for k in
         ('cellPowerDensity', 'fuelInnerRadius', 'fuelOuterRadius',
          'cladInnerRadius', 'cladOuterRadius', 'fuelMeshSize',
          'cladMeshSize', 'fuelK', 'cladK', 'gapH', 'fuelT', 'cladT')}
    # Power density in the fuel: the power per unit cell volume over the fuel
    # fraction of the pins, alpha (r_fo^2 - r_fi^2)/r_co^2
    alpha = entry(block(block(phase, 'structureProperties'), 'heater'),
                  'volumeFraction')
    p['powerDensity'] = p['cellPowerDensity']/(
        alpha*(p['fuelOuterRadius']**2 - p['fuelInnerRadius']**2)
        / p['cladOuterRadius']**2)
    p['rhoCpf'] = entry(power, 'fuelRho')*entry(power, 'fuelCp')
    p['rhoCpc'] = entry(power, 'cladRho')*entry(power, 'cladCp')
    p['H'] = entry(htc, 'value')
    cp = v.read_scalar(f'{case}/constant/fluidRegion/thermophysicalProperties',
                       'Cp')
    p['Tf'] = T_STD + v.read_scalar(f'{case}/system/fluidRegion/fvOptions',
                                    'h')/cp
    p['dt'] = v.read_scalar(f'{case}/system/controlDict', 'deltaT')
    nf, nc = round(p['fuelMeshSize']), round(p['cladMeshSize'])
    rfi, rfo = p['fuelInnerRadius'], p['fuelOuterRadius']
    rci, rco = p['cladInnerRadius'], p['cladOuterRadius']
    drf, drc = (rfo - rfi)/(nf - 1), (rco - rci)/(nc - 1)
    r = [rfi + i*drf for i in range(nf)] + [rci + j*drc for j in range(nc)]
    # Exact ring areas: between the midpoints to the neighbours, half rings
    # at the four surfaces
    edges = [rfi] + [rfi + (i + 0.5)*drf for i in range(nf - 1)] + [rfo] \
        + [rci] + [rci + (j + 0.5)*drc for j in range(nc - 1)] + [rco]
    areas = [math.pi*(edges[i + 1]**2 - edges[i]**2) for i in range(nf)] \
        + [math.pi*(edges[nf + 2 + j]**2 - edges[nf + 1 + j]**2)
           for j in range(nc)]
    p.update(nf=nf, nc=nc, drf=drf, drc=drc, r=r, areas=areas,
             C=[p['rhoCpf']*a for a in areas[:nf]]
             + [p['rhoCpc']*a for a in areas[nf:]],
             qLin=p['powerDensity']*math.pi*(rfo**2 - rfi**2))
    return p


checks = v.Checks('Radial conduction and heat capacity of nuclearFuelPin, '
                  'onePhase')

# * * * * * * * * * * * * * * * Energy balance * * * * * * * * * * * * * * * #

case = 'run/transient'
p = inputs(case)
print(f'ring areas / cross-sections: fuel '
      f'{sum(p["areas"][:p["nf"]])/(math.pi*(p["fuelOuterRadius"]**2 - p["fuelInnerRadius"]**2)):.15f}, '
      f'cladding '
      f'{sum(p["areas"][p["nf"]:])/(math.pi*(p["cladOuterRadius"]**2 - p["cladInnerRadius"]**2)):.15f}')
step = p['dt']*p['qLin']
nCells = None
Told = None
worst = 0.0
for t in times(case):
    T = trad(f'{case}/{t}/fluidRegion/Trad.nuclearFuelPin')
    Tco = cells(v.read_field(f'{case}/{t}/fluidRegion/Tco.nuclearFuelPin'),
                len(T))
    if Told is None:
        Told = [[p['fuelT']]*p['nf'] + [p['cladT']]*p['nc']]*len(T)
    for c in range(len(T)):
        stored = sum(Ci*(a - b) for Ci, a, b in zip(p['C'], T[c], Told[c]))
        source = p['dt']*(p['qLin'] - 2*math.pi*p['cladOuterRadius']*p['H']
                          * (Tco[c] - p['Tf']))
        worst = max(worst, abs(stored - source)/step)
    Told = T
checks.add('transient: energy balance of each step, max error / energy '
           'produced in a step', worst, 0, 1e-10)
T = trad(f'{case}/2/fluidRegion/Trad.nuclearFuelPin')
checks.add('transient: Tco.nuclearFuelPin at 2 s = outer node of '
           'Trad.nuclearFuelPin [K]',
           cells(v.read_field(f'{case}/2/fluidRegion/Tco.nuclearFuelPin'),
                 1)[0], T[0][-1], 1e-12)

# * * * * * * * * * * * * * * * Steady state * * * * * * * * * * * * * * * * #


def steady(case):
    p = inputs(case)
    t = times(case)
    out = {k: cells(v.read_field(f'{case}/{t[-1]}/fluidRegion/'
                                 f'{k}.nuclearFuelPin'), 1)[0]
           for k in ('Tco', 'Tci', 'Tfo', 'Tfi')}
    out['change'] = abs(out['Tfi'] - cells(v.read_field(
        f'{case}/{t[-2]}/fluidRegion/Tfi.nuclearFuelPin'), 1)[0])
    return p, out


p, s = steady('run/steady')
pF, sF = steady('run/steadyFine')
q1 = p['qLin']
rfo, rci, rco = p['fuelOuterRadius'], p['cladInnerRadius'], \
    p['cladOuterRadius']
assert p['fuelInnerRadius'] == 0
TcoRef = p['Tf'] + q1/(2*math.pi*rco*p['H'])
gapRef = q1/(2*math.pi*rfo*p['gapH'])
fuelRef = p['powerDensity']*rfo**2/(4*p['fuelK'])
cladRef = q1*math.log(rco/rci)/(2*math.pi*p['cladK'])


def cladDiscrete(p):
    return q1*sum(p['drc']/(2*math.pi*p['cladK']*(rci + (j + 0.5)*p['drc']))
                  for j in range(p['nc'] - 1))


print(f'\nsteady state, 16/4 nodes: Tco {s["Tco"]:.10f} K (analytic '
      f'{TcoRef:.10f}), cladding drop {s["Tci"] - s["Tco"]:.10f} K '
      f'(analytic {cladRef:.10f}), gap {s["Tfo"] - s["Tci"]:.10f} K, fuel '
      f'{s["Tfi"] - s["Tfo"]:.10f} K')
checks.add('steady: change of Tfi between 450 and 600 s [K]', s['change'], 0,
           1e-10)
checks.add('steady: Tco [K]', s['Tco'], TcoRef, 1e-9)
checks.add('steady: gap drop Tfo - Tci [K]', s['Tfo'] - s['Tci'], gapRef,
           1e-10, relative=True)
checks.add('steady: fuel drop Tfi - Tfo, solid fuel [K]',
           s['Tfi'] - s['Tfo'], fuelRef, 1e-10, relative=True)
checks.add('steady: cladding drop Tci - Tco, discrete [K]',
           s['Tci'] - s['Tco'], cladDiscrete(p), 1e-10, relative=True)
checks.add('steadyFine: cladding drop Tci - Tco, discrete [K]',
           sF['Tci'] - sF['Tco'], cladDiscrete(pF), 1e-10, relative=True)
e1, e2 = s['Tci'] - s['Tco'] - cladRef, sF['Tci'] - sF['Tco'] - cladRef
print(f'cladding drop error against the analytic drop: {e1/cladRef:.3e} '
      f'(16/4 nodes), {e2/cladRef:.3e} (31/7 nodes)')
checks.add('steady: observed order of the cladding drop', v.observed_order(
    abs(e1), abs(e2)), 2, 0.05)

sys.exit(checks.report())
