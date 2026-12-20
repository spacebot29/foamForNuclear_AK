"""
Checks of the heatedPinSteady case (run by Allrun).

Usage: python3 check.py (the runs run/steady and run/steadyFine)

Model, from powerModels/heatedPin as coded: in each cell, after each energy
solve, the pin temperature at N radial nodes r_i = r_in + i dr,
dr = (R - r_in)/(N - 1) (nodes on the inner and outer surfaces), is
advanced by one implicit-Euler step of the radial heat equation in finite
volumes: node i holds the ring between the midpoints to its neighbours (a
half ring at a surface), of area A_i, with heat capacity rho c_p A_i and
power q''' A_i per unit length (q''' the input powerDensity, per unit
volume of pin); the faces between nodes carry 2 pi k (r_i + dr/2)/dr
(T_i - T_i+1), the inner surface nothing, the outer surface
2 pi R H (T_N-1 - T*), with T* the fluid temperature. The fluid enthalpy is
held at the value of T_f = 500 K by the fvOptions constraint, so that
T* = T_f in every outer iteration. The heat given to the fluid per unit cell
volume is a H (T_N-1 - T_f), with a = 2 alpha/R (setInterfacialArea).
References, fixed before the runs (solid pin, r_in = 0, R = 4 mm, q''' =
2e8 W/m3, k = 10 W/(m K), H = 6000 W/(m2 K), alpha = 0.6):
- steady state: the slowest radial mode has a time constant of about 2 s
  (rho c_p R/(2 H) = 1.33 s times 1 + Bi/4, Bi = H R/k = 2.4), so that the
  100 steps of 2 s damp it by about (1 + 2/2)^-100; largest change of a
  node between 150 and 200 s, tolerance 1e-10 K;
- nodes: at the steady state the face at r_i+1/2 = (i + 1/2) dr carries
  the power of the rings inside it, q''' pi r_i+1/2^2, so that
  T_i - T_i+1 = q''' r_i+1/2 dr/(2 k), whose sum from node i to the surface
  is q''' (R^2 - r_i^2)/(4 k), and the outer node gives the power to the
  fluid, T_N-1 = T_f + q''' R/(2 H): the finite volumes give the analytic
  profile T(r) = T_f + q''' R/(2 H) + q''' (R^2 - r^2)/(4 k) exactly at
  every node, at any resolution. Tolerance 1e-10 of T(0) - T_f = 146.7 K
  (round-off of the solve about 1e-13 of it); the written surface
  temperature To.heatedPin equal to T(R) = 566.67 K within 1e-9 K;
- average temperature: the model writes Tav.heatedPin = sum_j w_j T_j /
  sum_j w_j with w_j = r_j dr, halved at the two ends (the trapezoidal rule
  in r of the integrals of T r and r, not the ring areas of the finite
  volumes). With the nodes on the analytic profile, the trapezoidal rule
  gives sum_j w_j = R^2/2 and sum_j w_j r_j^2 = R^4/4 + R^2 dr^2/4 exactly
  (Euler-Maclaurin; the third derivative of r^3 is constant), so that
      Tav = T(R) + q''' R^2/(8 k) - q''' dr^2/(8 k),
  relative tolerance 1e-10 on Tav - T_f; against the analytic area average
  T(R) + q''' R^2/(8 k) = 606.67 K the error is -1.6 K with 6 nodes and
  -0.4 K with 11, observed order 2 exactly by the formula, tolerance 0.05 as
  in the other cases;
- heat to the fluid: the fluid receives a H (T.activeStructure - T*) per
  unit cell volume, with the surface temperature T.activeStructure and the
  area a = volumetricArea.activeStructure that the power model gives it
  (both written by the function object writeObjects of the controlDict):
  T.activeStructure equal to T(R) within 1e-9 K, a equal to 2 alpha/R =
  300 m2/m3 (relative 1e-12), and the sum over the cells of
  a heatFlux.structure V_cell, with the written heatFlux.structure =
  H (T.activeStructure - T_f), equal to the power of the pins
  alpha q''' V = 1.2e6 W, relative tolerance 1e-10.
"""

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
    heater = block(block(phase, 'structureProperties'), 'heater')
    power = block(heater, 'powerModel')
    assert re.search(r'type\s+heatedPin\s*;', power)
    htc = block(block(phase, 'heatTransferModels'), 'heater')
    assert re.search(r'type\s+constant\s*;', htc)
    p = {k: entry(power, k) for k in
         ('innerRadius', 'outerRadius', 'meshSize', 'k', 'powerDensity')}
    assert p['innerRadius'] == 0
    p['alpha'] = entry(heater, 'volumeFraction')
    p['H'] = entry(htc, 'value')
    cp = v.read_scalar(f'{case}/constant/fluidRegion/thermophysicalProperties',
                       'Cp')
    p['Tf'] = T_STD + v.read_scalar(f'{case}/system/fluidRegion/fvOptions',
                                    'h')/cp
    n, R = round(p['meshSize']), p['outerRadius']
    p.update(n=n, R=R, dr=R/(n - 1), r=[i*R/(n - 1) for i in range(n)],
             a=2*p['alpha']/R,
             V=0.1*0.1*1.0)     # volume of the channel (blockMeshDict)
    return p


def analytic(p, r):
    q, R = p['powerDensity'], p['R']
    return p['Tf'] + q*R/(2*p['H']) + q*(R**2 - r**2)/(4*p['k'])


checks = v.Checks('Steady radial conduction in a heatedPin, onePhase')

avgErrors = {}
for name in ('steady', 'steadyFine'):
    case = f'run/{name}'
    p = inputs(case)
    t = times(case)
    region = f'{case}/{t[-1]}/fluidRegion'
    T = trad(f'{region}/Trad.heatedPin')
    before = trad(f'{case}/{t[-2]}/fluidRegion/Trad.heatedPin')
    nCells = len(T)
    assert nCells == 4 and all(len(c) == p['n'] for c in T)
    Ta = [analytic(p, r) for r in p['r']]
    drop = Ta[0] - p['Tf']
    q, R, k, dr = p['powerDensity'], p['R'], p['k'], p['dr']
    To = cells(v.read_field(f'{region}/To.heatedPin'), nCells)
    Tav = cells(v.read_field(f'{region}/Tav.heatedPin'), nCells)
    qw = cells(v.read_field(f'{region}/heatFlux.structure'), nCells)
    Tact = cells(v.read_field(f'{region}/T.activeStructure'), nCells)
    iA = cells(v.read_field(f'{region}/volumetricArea.activeStructure'),
               nCells)
    TavDiscrete = analytic(p, R) + q*R**2/(8*k) - q*dr**2/(8*k)
    TavExact = analytic(p, R) + q*R**2/(8*k)
    heat = sum(a*x*p['V']/nCells for a, x in zip(iA, qw))
    power = p['alpha']*q*p['V']
    print(f'\n{name}, {p["n"]} nodes: T(0) {T[0][0]:.10f} K (analytic '
          f'{Ta[0]:.10f}), To {To[0]:.10f} K (analytic {Ta[-1]:.10f}), Tav '
          f'{Tav[0]:.10f} K (closed form {TavDiscrete:.10f}, analytic area '
          f'average {TavExact:.10f}), heat to the fluid {heat:.10g} W '
          f'(power {power:.10g} W)')
    checks.add(f'{name}: largest change of a node, 150 to 200 s [K]',
               max(abs(a - b) for c, d in zip(T, before)
                   for a, b in zip(c, d)), 0, 1e-10)
    checks.add(f'{name}: nodes - analytic profile, max / (T(0) - T_f)',
               max(abs(a - b) for c in T for a, b in zip(c, Ta))/drop, 0,
               1e-10)
    checks.add(f'{name}: To.heatedPin - T(R), max over cells [K]',
               max(abs(x - Ta[-1]) for x in To), 0, 1e-9)
    checks.add(f'{name}: Tav.heatedPin - T_f, trapezoidal closed form [K]',
               max(Tav, key=lambda x: abs(x - TavDiscrete)) - p['Tf'],
               TavDiscrete - p['Tf'], 1e-10, relative=True)
    checks.add(f'{name}: T.activeStructure - T(R), max over cells [K]',
               max(abs(x - Ta[-1]) for x in Tact), 0, 1e-9)
    checks.add(f'{name}: volumetricArea.activeStructure - 2 alpha/R, max '
               f'rel.', max(abs(x - p['a']) for x in iA)/p['a'], 0, 1e-12)
    checks.add(f'{name}: heat to the fluid, sum of a q_w V [W]', heat, power,
               1e-10, relative=True)
    avgErrors[name] = Tav[0] - TavExact

print('\nTav.heatedPin - analytic area average: '
      + ', '.join(f'{n} {e:.6e} K' for n, e in avgErrors.items()))
checks.add('observed order of Tav.heatedPin against the area average',
           v.observed_order(avgErrors['steady'], avgErrors['steadyFine']), 2,
           0.05)

sys.exit(checks.report())
