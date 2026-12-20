"""
Checks of the pebbleSteady case (run by Allrun).

Usage: python3 check.py (the runs run/steady, run/guess, run/dilute,
run/kappaOne and run/heatUp)

Model, from powerModels/nuclearSteadyStatePebble as coded (no heat
capacity; nuclearSteadyStatePebble.C, constructor and correct): in each cell,
after each energy solve, with q the cellPowerDensity of the zone, f its
fractionOfPowerFromNeutronics and alpha the structure volume fraction of the
cell, a pebble of radius r_s produces Q = f q (4/3 pi r_s^3)/alpha and gives
the heat flux q'' = Q/(4 pi r_s^2) at its surface, of area iA = 3 alpha/r_s
per unit volume, so that iA q'' = f q. Then, from the fluid temperature T*
before the energy solve and the heat-transfer coefficient H:
- surface: T_pS = T* + q''/H (from H T* and H passed by the solver);
- graphite shell r_m < r < r_s, no source: T_mout = T_pS + Q/(4 pi k_g)
  (1/r_m - 1/r_s), the temperature at r_m;
- fuelled zone r_c < r < r_m (r_c = 0: no core), uniform source
  q_m = Q/(4/3 pi (r_m^3 - r_c^3)), no heat flux at r_c (the core has no
  source), conductivity k_eff: T(r) = T_mout + q_m (r_m^2 - r^2)/(6 k_eff)
  - q_m r_c^3 (1/r - 1/r_m)/(3 k_eff), which gives -4 pi r_m^2 k_eff T'(r_m)
  = Q; T_mav is its volume average over the zone;
- k_eff: Maxwell-Eucken with the matrix conductivity k_g and a particle
  conductivity k_p, k_eff = k_g (k_p + 2 k_g + 2 phi (k_p - k_g))/(k_p + 2 k_g
  - phi (k_p - k_g)), phi = nTRISO r_PyCout^3/(r_m^3 - r_c^3); k_p as coded is
  the conductivity of a uniform shell from r_fuel to r_PyCout with the radial
  resistance of the four coatings in series, (1/r_fuel - 1/r_PyCout)/
  sum_i (1/r_i,in - 1/r_i,out)/k_i (the kernel does not enter);
- particle: power Q/nTRISO; outer surface at T_mav (as coded); the four
  coatings in series give T_fS at the kernel surface; uniform source in the
  kernel: T_fmax = T_fS + q_f r_f^2/(6 k_f), T_fav its volume average;
- densities: fuel at T_fav, buffer, PyC and SiC at (T_fS + T_mav)/2,
  graphite at T_mav, coolant at T* (HT/H);
- at a fresh start (constructor) the same with T_pS =
  pebbleSurfaceTemperatureGuess and every property at that temperature.
The volume averages are computed here by 5-point Gauss-Legendre quadrature
of T(r) r^2, exact for these polynomial integrands (degree 4 at most), not
from the closed forms of the code. The fluid enthalpy is held by the
fvOptions constraint at h = c_p (T_f - T_std) (hConst, T_std = 298.15 K), so
that T* = T_f = 900 K in every outer iteration; the conductivities are
constant, so that one energy solve gives the steady temperatures.
References and tolerances, fixed before the runs:
- every written temperature (T_pS, T_mout, T_mav, T_fS, T_fav, T_fmax) of
  each cell against the above, in run/steady (2 s), run/guess (constructor),
  run/dilute and run/kappaOne: tolerance 1e-9 K. The values are at most
  1030 K, double precision gives 2.3e-13 K per operation and the closed forms
  take fewer than 50 operations, so that round-off stays below 1e-11 K; the
  smallest drop checked is 1.7 K (kernel average, pebbleB);
- change of every temperature between 1 and 2 s in run/steady: 1e-9 K (no
  heat capacity, constant conductivities);
- k_eff (keffmatrix): relative 1e-12 (the same expression written in two
  algebraic forms; the denominators are near 2 k_g, no cancellation);
- heat flux surfaceHeatFlux = q'' and q'' iA = f q with iA = 3 alpha/r_s:
  relative 1e-12; heatFlux.structure = H (T_pS - T_f), computed by the
  structure as H T_pS - H T_f: relative 1e-10 (cancellation of 900 K in
  T_pS = 924 to 960 K: round-off 4e-15 relative);
- densities: relative 1e-12 (linear polynomials of temperatures known to
  1e-11 K);
- Maxwell-Eucken, particle fraction small (run/dilute: one particle per
  pebble, phi = 2.4e-5 and 6.0e-6): k_eff/k_g - 1 = 3 beta phi (1 + beta phi +
  ...), beta = (k_p - k_g)/(k_p + 2 k_g); the first-order term 3 beta phi is
  the reference, relative tolerance 1e-4 (the next term is beta phi =
  -1.2e-5 and -2.9e-6 of it, and a wrong factor of the form changes the
  first-order term by tens of per cent);
- Maxwell-Eucken, particle conductivity equal to the matrix conductivity
  (run/kappaOne: coating conductivities equal to k_g, so that k_p = k_g):
  k_eff/k_g - 1 = 0, tolerance 1e-12 (beta from round-off, 1e-16);
- fluid heat-up (run/heatUp: no constraint, Pr = 1e15 so that the
  conduction between the cells, 1e-20 of the source, is negligible, time step
  0.1 s, written at every step): the fluid receives iA H (T_act - T) with
  T_act the pebble surface temperature of the previous update (the guess at
  the first step), implicit in T; the energy equation of the cell,
  (1 - alpha) rho c_p (T^k - T^(k-1))/dt = iA H (T_act^k - T^k), gives iA,
  compared with 3 alpha/r_s at every step of every cell: relative tolerance
  1e-10 (the temperature rise of a step, 0.16 to 1.2 K, is known to about
  2e-13 K); the written T_pS at step k equals T^(k-1) + q''/H (T* from before
  the energy solve): 1e-9 K. The heat given to the fluid over the run divided
  by the heat produced is printed, not checked: with one outer iteration the
  model gives f q - iA H (T^k - T^(k-2)) during the heat-up.
Also printed, not checked: T.fuelAvForNeutronics, which the model does not
set (0 K), and the maximum of the matrix temperature (at r_c, or at the
centre without core) minus T_mav, by which the hottest particle exceeds the
particle at T_mav whose kernel centre the model writes as Tfmax.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

T_STD = 298.15      # OpenFOAM's standard temperature, origin of hConst
M = 'nuclearSteadyStatePebble'
TEMPS = ('TpS', 'Tmout', 'Tmav', 'TfS', 'Tfav', 'Tfmax')
RHOS = {'rhofuel': 'trisoFuelDensityCoeffs',
        'rhobuffer': 'trisoBufferDensityCoeffs',
        'rhoPyC': 'trisoPyCDensityCoeffs',
        'rhoSiC': 'trisoSiCDensityCoeffs',
        'rhographite': 'pebbleGraphiteDensityCoeffs',
        'rhocoolant': 'coolantDensityCoeffs'}

# 5-point Gauss-Legendre on [-1, 1]: exact for polynomials of degree 9
GL_X = (-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831,
        0.9061798459386640)
GL_W = (0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
        0.4786286704993665, 0.2369268850561891)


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


def top_level(text):
    top, depth = [], 0
    for c in text:
        depth += {'{': 1, '}': -1}.get(c, 0)
        top.append(c if depth == 0 or c == '}' else ' ')
    return ''.join(top)


def entry(text, key, default=None):
    """Scalar entry 'key value;' of the top level of a dictionary text."""
    m = re.findall(r'(?:^|[\s;}])' + re.escape(key) + r'\s+([^\s;()]+)\s*;',
                   top_level(text))
    if not m and default is not None:
        return default
    if len(m) != 1:
        raise ValueError(f'{len(m)} entries {key}, expected one')
    return float(m[0])


def coeffs(text, key):
    """Coefficients of an entry 'key (c0 ... c7);' (Polynomial<8>)."""
    m = re.findall(r'(?:^|[\s;}])' + re.escape(key) + r'\s*\(([^()]*)\)\s*;',
                   top_level(text))
    if len(m) != 1:
        raise ValueError(f'{len(m)} entries {key}, expected one')
    c = [float(x) for x in m[0].split()]
    assert len(c) == 8, (key, c)
    return c


def polyval(c, T):
    """Polynomial<8>: c0 + c1 T + ... + c7 T^7."""
    s = 0.0
    for ci in reversed(c):
        s = s*T + ci
    return s


def times(case):
    return sorted((d for d in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
                  key=float)


def cells(value, n):
    """A field read by read_field as a list of n values."""
    return [value]*n if isinstance(value, float) else list(value)


def cell_zones(case):
    """Cell labels of each cell zone, from polyMesh/cellZones."""
    text = uncommented(f'{case}/constant/fluidRegion/polyMesh/cellZones')
    zones = {}
    for name, n, labels in re.findall(
            r'(\w+)\s*\{\s*type\s+cellZone\s*;\s*cellLabels\s+List<label>\s+'
            r'(\d+)\s*\(([^)]*)\)', text):
        zones[name] = [int(x) for x in labels.split()]
        assert len(zones[name]) == int(n)
    return zones


def inputs(case):
    phase = uncommented(f'{case}/constant/fluidRegion/phaseProperties')
    structure = block(phase, 'structureProperties')
    htcs = block(phase, 'heatTransferModels')
    zones = cell_zones(case)
    p = {'zones': {}}
    for zone, labels in zones.items():
        pm = block(block(structure, zone), 'powerModel')
        assert re.search(r'type\s+' + M + r'\s*;', pm)
        htc = block(htcs, zone)
        assert re.search(r'type\s+constant\s*;', htc)
        z = {k: entry(pm, key) for k, key in (
            ('q', 'cellPowerDensity'), ('rc', 'pebbleCoreRadius'),
            ('rm', 'pebbleMatrixRadius'), ('rs', 'pebbleShellRadius'),
            ('rf', 'trisoFuelRadius'), ('rb', 'trisoBufferRadius'),
            ('ri', 'trisoInnerPyCRadius'), ('rsic', 'trisoSiCRadius'),
            ('ro', 'trisoOuterPyCRadius'), ('N', 'nTRISO'))}
        z['f'] = entry(pm, 'fractionOfPowerFromNeutronics', 1.0)
        z['guess'] = entry(pm, 'pebbleSurfaceTemperatureGuess', 900.0)
        # Constant conductivities: only c0 may be non-zero
        for k, key in (('kf', 'trisoFuelKCoeffs'), ('kb', 'trisoBufferKCoeffs'),
                       ('kp', 'trisoPyCKCoeffs'), ('ks', 'trisoSiCKCoeffs'),
                       ('kg', 'pebbleGraphiteKCoeffs')):
            c = coeffs(pm, key)
            assert all(x == 0 for x in c[1:]), (key, c)
            z[k] = c[0]
        z['rho'] = {name: coeffs(pm, key) for name, key in RHOS.items()}
        z['H'] = entry(htc, 'value')
        z['cells'] = labels
        p['zones'][zone] = z
    n = sum(len(z['cells']) for z in p['zones'].values())
    p['n'] = n
    p['alpha'] = cells(v.read_field(f'{case}/0/fluidRegion/alpha.structure'),
                       n)
    p['zoneOf'] = [None]*n
    for zone, z in p['zones'].items():
        for c in z['cells']:
            p['zoneOf'][c] = zone
    props = f'{case}/constant/fluidRegion/thermophysicalProperties'
    p['cp'] = v.read_scalar(props, 'Cp')
    p['rhoF'] = v.read_scalar(props, 'rho')
    fvo = f'{case}/system/fluidRegion/fvOptions'
    p['Tf'] = (T_STD + v.read_scalar(fvo, 'h')/p['cp']
               if os.path.exists(fvo) else None)
    p['dt'] = v.read_scalar(f'{case}/system/controlDict', 'deltaT')
    return p


def shell_average(T, a, b):
    """Volume average of T(r) over the spherical shell a < r < b."""
    num = den = 0.0
    for x, w in zip(GL_X, GL_W):
        r = 0.5*(a + b) + 0.5*(b - a)*x
        num += w*T(r)*r*r
        den += w*r*r
    return num/den


def particle_conductivity(z):
    """k_p as coded: uniform shell r_fuel..r_PyCout with the resistance of
    the four coatings."""
    R = coating_resistance(z)
    return (1/z['rf'] - 1/z['ro'])/(4*math.pi*R)


def coating_resistance(z):
    """Thermal resistance [K/W] of the four coatings of a particle in
    series, (1/r_in - 1/r_out)/(4 pi k) each."""
    layers = ((z['rf'], z['rb'], z['kb']), (z['rb'], z['ri'], z['kp']),
              (z['ri'], z['rsic'], z['ks']), (z['rsic'], z['ro'], z['kp']))
    return sum((1/a - 1/b)/(4*math.pi*k) for a, b, k in layers)


def packing(z):
    return z['N']*z['ro']**3/(z['rm']**3 - z['rc']**3)


def maxwell_eucken(km, kp, phi):
    return km*(kp + 2*km + 2*phi*(kp - km))/(kp + 2*km - phi*(kp - km))


def reference(z, alpha, Tstar, TpS=None):
    """Fields of one cell; TpS given: constructor (guess)."""
    pi = math.pi
    Q = z['f']*z['q']*(4/3*pi*z['rs']**3)/alpha
    flux = Q/(4*pi*z['rs']**2)
    guess = TpS is not None
    if not guess:
        TpS = Tstar + flux/z['H']
    rc, rm, rs, kg = z['rc'], z['rm'], z['rs'], z['kg']
    Tmout = TpS + Q/(4*pi*kg)*(1/rm - 1/rs)
    kp = particle_conductivity(z)
    keff = maxwell_eucken(kg, kp, packing(z))
    qm = Q/(4/3*pi*(rm**3 - rc**3))

    def Tm(r):
        return (Tmout + qm*(rm*rm - r*r)/(6*keff)
                - qm*rc**3*(1/r - 1/rm)/(3*keff))
    Tmav = shell_average(Tm, rc, rm)
    Qt = Q/z['N']
    TfS = Tmav + Qt*coating_resistance(z)
    qf = Qt/(4/3*pi*z['rf']**3)

    def Tk(r):
        return TfS + qf*(z['rf']**2 - r*r)/(6*z['kf'])
    out = dict(TpS=TpS, Tmout=Tmout, Tmav=Tmav, TfS=TfS,
               Tfav=shell_average(Tk, 0.0, z['rf']), Tfmax=Tk(0.0),
               keffmatrix=keff, surfaceHeatFlux=flux,
               iA=3*alpha/rs, power=z['f']*z['q'])
    at = ({k: TpS for k in RHOS} if guess else
          dict(rhofuel=out['Tfav'], rhobuffer=0.5*(TfS + Tmav),
               rhoPyC=0.5*(TfS + Tmav), rhoSiC=0.5*(TfS + Tmav),
               rhographite=Tmav, rhocoolant=Tstar))
    for k in RHOS:
        out[k] = polyval(z['rho'][k], at[k])
    out['heatFlux.structure'] = z['H']*(TpS - Tstar)
    return out


def written(case, t, name, n):
    f = name if '.' in name else f'{name}.{M}'
    return cells(v.read_field(f'{case}/{t}/fluidRegion/{f}'), n)


def refs(p, guess=False):
    return [reference(p['zones'][p['zoneOf'][c]], p['alpha'][c], p['Tf'],
                      p['zones'][p['zoneOf'][c]]['guess'] if guess else None)
            for c in range(p['n'])]


def max_abs(case, t, name, R, relative=False):
    w = written(case, t, name, len(R))
    return max(abs(a - r[name])/(abs(r[name]) if relative else 1.0)
               for a, r in zip(w, R))


checks = v.Checks('Temperatures of a nuclearSteadyStatePebble structure, '
                  'onePhase')

# * * * * * * * * * * * * * * Steady temperatures * * * * * * * * * * * * * #

case = 'run/steady'
p = inputs(case)
R = refs(p)
t = times(case)
print(f'\n{case}: T_f = {p["Tf"]:.12g} K\n')
print(f'{"cell":>4} {"zone":>7} {"alpha":>5} ' + ' '.join(
    f'{k:>10}' for k in TEMPS) + f' {"k_eff":>9} {"q_s [W/m2]":>11}')
for c, r in enumerate(R):
    print(f'{c:>4} {p["zoneOf"][c]:>7} {p["alpha"][c]:>5} '
          + ' '.join(f'{r[k]:>10.4f}' for k in TEMPS)
          + f' {r["keffmatrix"]:>9.5f} {r["surfaceHeatFlux"]:>11.2f}')
for k in TEMPS:
    checks.add(f'steady: {k} at {t[-1]} s, max over cells [K]',
               max_abs(case, t[-1], k, R), 0, 1e-9)
checks.add(f'steady: keffmatrix, max rel.diff', max_abs(
    case, t[-1], 'keffmatrix', R, True), 0, 1e-12)
checks.add(f'steady: surfaceHeatFlux, max rel.diff', max_abs(
    case, t[-1], 'surfaceHeatFlux', R, True), 0, 1e-12)
qs = written(case, t[-1], 'surfaceHeatFlux', p['n'])
checks.add('steady: surfaceHeatFlux x 3 alpha/r_s - f q, max rel.diff',
           max(abs(a*r['iA'] - r['power'])/r['power']
               for a, r in zip(qs, R)), 0, 1e-12)
checks.add('steady: heatFlux.structure - H (T_pS - T_f), max rel.diff',
           max_abs(case, t[-1], 'heatFlux.structure', R, True), 0, 1e-10)
checks.add('steady: six densities, max rel.diff', max(
    max_abs(case, t[-1], k, R, True) for k in RHOS), 0, 1e-12)
checks.add(f'steady: change of the six temperatures {t[0]} -> {t[-1]} s '
           '[K]', max(max(abs(a - b) for a, b in zip(
               written(case, t[0], k, p['n']), written(case, t[-1], k,
                                                       p['n'])))
               for k in TEMPS), 0, 1e-9)
fuelAv = cells(v.read_field(f'{case}/{t[-1]}/fluidRegion/'
                            'T.fuelAvForNeutronics'), p['n'])
print(f'\nT.fuelAvForNeutronics written by the structure at {t[-1]} s: '
      + ', '.join(f'{x:g}' for x in fuelAv) + ' K (not set by the model; '
      'Tfav is ' + ', '.join(f'{r["Tfav"]:.3f}' for r in R) + ' K)')
# Hottest particle: at the maximum of the matrix temperature (r_c, or the
# centre without core); the model gives the particle at T_mav
for c, r in enumerate(R):
    z = p['zones'][p['zoneOf'][c]]
    qm = r['surfaceHeatFlux']*4*math.pi*z['rs']**2/(
        4/3*math.pi*(z['rm']**3 - z['rc']**3))
    rc, rm, k = z['rc'], z['rm'], r['keffmatrix']
    TmMax = r['Tmout'] + qm*(rm*rm - rc*rc)/(6*k) - (
        qm*rc**3*(1/rc - 1/rm)/(3*k) if rc > 0 else 0.0)
    print(f'cell {c}: matrix maximum - T_mav = {TmMax - r["Tmav"]:.3f} K')

# * * * * * * * * * * * * Fresh start (constructor)  * * * * * * * * * * * * #

case = 'run/guess'
p = inputs(case)
R = refs(p, guess=True)
t = times(case)
assert re.search(r'solveEnergy\s+false\s*;', uncommented(
    f'{case}/system/fluidRegion/fvSolution'))
for k in TEMPS:
    checks.add(f'guess: {k} at {t[-1]} s, max over cells [K]',
               max_abs(case, t[-1], k, R), 0, 1e-9)
checks.add('guess: keffmatrix, max rel.diff', max_abs(
    case, t[-1], 'keffmatrix', R, True), 0, 1e-12)
checks.add('guess: surfaceHeatFlux, max rel.diff', max_abs(
    case, t[-1], 'surfaceHeatFlux', R, True), 0, 1e-12)
checks.add('guess: six densities at the guess, max rel.diff', max(
    max_abs(case, t[-1], k, R, True) for k in RHOS), 0, 1e-12)

# * * * * * * * * * * * * * * * Maxwell-Eucken  * * * * * * * * * * * * * * * #

for name in ('dilute', 'kappaOne'):
    case = f'run/{name}'
    p = inputs(case)
    R = refs(p)
    t = times(case)
    checks.add(f'{name}: six temperatures, max over cells [K]', max(
        max_abs(case, t[-1], k, R) for k in TEMPS), 0, 1e-9)
    checks.add(f'{name}: keffmatrix, max rel.diff', max_abs(
        case, t[-1], 'keffmatrix', R, True), 0, 1e-12)
    keff = written(case, t[-1], 'keffmatrix', p['n'])
    for zone, z in sorted(p['zones'].items()):
        c = z['cells'][0]
        kp, km, phi = particle_conductivity(z), z['kg'], packing(z)
        beta = (kp - km)/(kp + 2*km)
        print(f'{name}, {zone}: phi = {phi:.6g}, k_p = {kp:.12g}, '
              f'k_g = {km:g}, beta = {beta:.6g}, k_eff/k_g - 1 = '
              f'{keff[c]/km - 1:.6g}')
        if name == 'dilute':
            checks.add(f'dilute, {zone}: (k_eff/k_g - 1)/(3 beta phi)',
                       (keff[c]/km - 1)/(3*beta*phi), 1, 1e-4)
        else:
            checks.add(f'kappaOne, {zone}: k_eff/k_g - 1', keff[c]/km - 1,
                       0, 1e-12)

# * * * * * * * * * * * * * * * * Fluid heat-up * * * * * * * * * * * * * * * #

case = 'run/heatUp'
p = inputs(case)
assert p['Tf'] is None
t = times(case)
n, dt = p['n'], p['dt']
T = {'0': cells(v.read_field(f'{case}/0/fluidRegion/T'), n)}
TpS = {}
for ti in t:
    T[ti] = cells(v.read_field(f'{case}/{ti}/fluidRegion/T'), n)
    TpS[ti] = written(case, ti, 'TpS', n)
errA = errLag = 0.0
given = [0.0]*n
prev = '0'
for k, ti in enumerate(t):
    for c in range(n):
        z = p['zones'][p['zoneOf'][c]]
        alpha = p['alpha'][c]
        Tact = z['guess'] if k == 0 else TpS[prev][c]
        C = (1 - alpha)*p['rhoF']*p['cp']
        iA = C*(T[ti][c] - T[prev][c])/(dt*z['H']*(Tact - T[ti][c]))
        errA = max(errA, abs(iA/(3*alpha/z['rs']) - 1))
        flux = z['f']*z['q']*z['rs']/(3*alpha)
        errLag = max(errLag, abs(TpS[ti][c] - T[prev][c] - flux/z['H']))
        given[c] += 3*alpha/z['rs']*z['H']*(Tact - T[ti][c])*dt
    prev = ti
checks.add('heatUp: iA from the fluid energy / (3 alpha/r_s) - 1, max over '
           'cells and steps', errA, 0, 1e-10)
checks.add('heatUp: T_pS - T* - q\'\'/H, max over cells and steps [K]',
           errLag, 0, 1e-9)
tEnd = float(t[-1])
print('\nheatUp: heat given to the fluid / heat produced over '
      f'{tEnd:g} s: ' + ', '.join(
          f'{given[c]/(p["zones"][p["zoneOf"][c]]["f"]*p["zones"][p["zoneOf"][c]]["q"]*tEnd):.6f}'
          for c in range(n)) + '; fluid temperature rise '
      + ', '.join(f'{T[t[-1]][c] - T["0"][c]:.4f}' for c in range(n)) + ' K')

sys.exit(checks.report())
