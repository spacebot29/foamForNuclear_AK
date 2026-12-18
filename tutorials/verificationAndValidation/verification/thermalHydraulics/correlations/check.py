"""
Checks of the correlations case (run by Allrun).

Usage: python3 check.py <correlation> ... (the runs run/<correlation>, and
run/directional, run/directionalReverse)

Definitions of the code (guide, thermalHydraulics/formulation.rst), with
alpha_s the structure volume fraction, U the fluid (interstitial) velocity,
Dh the hydraulic diameter of the zone, nu = mu/rho, kappa = Cp mu/Pr:
    Re  = max(alpha_n |U| Dh/nu, Re_min), alpha_n = 1 in onePhase,
          Re_min = residualFluidStructureRe = 10 (default)
    Kd  = (1 - alpha_s) rho |U| f(Re)/(2 Dh), f the Darcy friction factor
    htc = Nu kappa/Dh;  NusseltAndWall: htc = h h_add/(h + h_add)
Directional drag, with R the matrix of the local axes (columns localX,
localY = localZ ^ localX, localZ) and a = localDhAnisotropy:
    U_l = R^T U,  Re_k = max(|U_l,k| a_k Dh/nu, Re_min),
    Kd_k = (1 - alpha_s) rho |U| f_k(Re_k)/(2 Dh),  Kd = R diag(Kd_k) R^T.

The friction factors and Nusselt numbers are the published formulas, with
their published constants written here (Re and Pe = Re Pr):
  Churchill   Churchill, Chem. Eng. 84(24) (1977) 91:
              f = 8 [(8/Re)^12 + (A + B)^-1.5]^(1/12),
              A = [-2.457 ln((7/Re)^0.9 + 0.27 eps/D)]^16, B = (37530/Re)^16
  Colebrook   class of the form (c log10 Re + d)^e, run with Filonenko's
              smooth-tube factor f = (1.82 log10 Re - 1.64)^-2
  ReynoldsPower  class of the form c Re^e + d, run with Drew, Koo and
              McAdams, Trans. AIChE 28 (1932) 56, Fanning 0.0014 +
              0.125 Re^-0.32, i.e. Darcy f = 0.0056 + 0.5 Re^-0.32
  Engel       Engel, Markley and Bishop, Nucl. Sci. Eng. 69 (1979) 290,
              corrected in Nucl. Sci. Eng. 74 (1980) 226 (turbulent 0.48)
              and 82 (1982) 367 (laminar 99): f = 99/Re for Re <= 400,
              0.48/Re^0.25 for Re >= 5000, in between
              99/Re (1 - psi)^0.5 + 0.48/Re^0.25 psi^0.5, psi = (Re-400)/4600
  modifiedEngel  Bubelis and Schikorr, FZKA 7446 (2008) eq. 19-20: as
              Engel with 110 and 0.37
  Rehme       Rehme, Nucl. Technol. 17 (1973) 15, as given by Bubelis and
              Schikorr (2008, 2016) eq. 7-8: f = (64/Re F^0.5 +
              0.0816/Re^0.133 F^0.9335) Nr pi (D + Dw)/St,
              F = (P/D)^0.5 + [7.6 (D + Dw)/H (P/D)^2]^2.16,
              St = Nr pi (D + Dw) + wrapper perimeter, P = D + 1.0444 Dw
  NoKazimi    Wilson and Kazimi, MIT-EL 80-010 (1980) eq. 6-11, 6-15 to
              6-17; No and Kazimi, MIT-EL 83-003 (1983) eq. 5.1.1-3 to -6:
              f_L = 32/H^0.5 (P/D)^1.5/Re (H in m) for Re <= 400,
              f_T = 0.316 M/Re^0.25 for Re >= 2600,
              M = [1.034/(P/D)^0.124
                   + 29.7 (P/D)^6.94 Re^0.086/(H/D)^2.239]^0.885,
              in between f_L (1 - psi)^0.5 + f_T psi^0.5, psi = (Re-400)/2200
  BaxiDalleDonne  Bubelis and Schikorr, KIT Sci. Work. Pap. 46 (2016)
              eq. 15-17 (Twall/Tbulk factor omitted): f_l = 320/H^0.5
              (P/D)^1.5/Re (H in cm), f_t as NoKazimi with 29.6, limits
              400 and 5000, psi = (Re-400)/4600; P = D + 1.0444 Dw by default
  Nusselt     Dittus-Boelter (McAdams form) Nu = 0.023 Re^0.8 Pr^0.4;
              Skupinski, Tortel and Vautrey, Int. J. Heat Mass Transfer 8
              (1965) 937, Nu = 4.82 + 0.0185 Pe^0.827; Lyon, Chem. Eng.
              Prog. 47 (1951) 75, Nu = 7 + 0.025 Pe^0.8; Seban and
              Shimazaki, Trans. ASME 73 (1951) 803, Nu = 5 + 0.025 Pe^0.8;
              laminar fully developed tube flow (Shah and London 1978),
              Nu = 48/11 (uniform heat flux) and 3.657 (uniform wall
              temperature); temperature-ratio factor (Tw/T)^-0.5 (heating
              of gases, Kays and Crawford), applied by the code only where
              the zone has a power model (Tw > 0)
The geometry (pin and wire diameters, wire lead, pitch, number of pins,
wrapper perimeter), the relative roughness and the conductance h_add are
read from the models file of each run.

Checks. Isotropic runs, at the last time: Re, Kd and htc cell by cell; the
velocity steady (change over the last 5 time steps); at least one cell in
each range (laminar, transition, turbulent) of the correlations that have
ranges. Directional runs: Kd (all nine components) and Re cell by cell
after 10 and 20 time steps (30 and 60 outer iterations, each relaxing Kd
in the local frame), Kd of the first step different from its definition by
more than 1e-3 (the relaxation acts), and three alternative definitions
(signed U_l,k; a_k Dh also in the factor (1 - alpha_s) rho |U|/(2 Dh); no
localDhAnisotropy) different from the written Kd by more than 1e-3 in at
least one cell, so that the checks tell them apart.

Tolerances, fixed before the runs: relative difference 1e-10, cell by cell,
for Re, Kd (each tensor component, relative to the largest component) and
htc; 1e-12 for the change of the velocity. The drag and the htc are
computed from the velocity at the start of the last outer iteration, which
at steady state (time steps of 1e4 s, linear solvers to round-off) differs
from the written velocity by the round-off of the pressure solution: 1e-13
relative in the isotropic runs, 1e-11 in the reverse directional run (low
drag at the high-pressure end of the channel). The formulas add round-off
of order 1e-15.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

TOL = 1e-10
RE_MIN = 10.0

correlations = sys.argv[1:] or ['Churchill', 'Colebrook', 'ReynoldsPower',
                                'Engel', 'modifiedEngel', 'Rehme',
                                'NoKazimi', 'BaxiDalleDonne']
directional = ['directional', 'directionalReverse']


# * * * * * * * * * * * * * * * Reading the runs * * * * * * * * * * * * * * #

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


def entry(text, key, default=None):
    """Scalar entry 'key value;' of the top level of a dictionary text."""
    top, depth = [], 0
    for c in text:
        depth += {'{': 1, '}': -1}.get(c, 0)
        top.append(c if depth == 0 or c == '}' else ' ')
    m = re.findall(r'(?:^|[\s;}])' + re.escape(key) + r'\s+([^\s;]+)\s*;',
                   ''.join(top))
    if not m:
        if default is None:
            raise ValueError(f'no entry {key}')
        return default
    return float(m[0])


def vector_entry(text, key):
    m = re.findall(r'(?:^|\s)' + re.escape(key) + r'\s*\(([^)]*)\)\s*;', text)
    if len(m) != 1:
        raise ValueError(f'{len(m)} entries {key}, expected one')
    return [float(x) for x in m[0].split()]


def cell_zones(case):
    """Zone of each cell from constant/fluidRegion/polyMesh/cellZones."""
    text = uncommented(f'{case}/constant/fluidRegion/polyMesh/cellZones')
    zone = {}
    for name, n, body in re.findall(
            r'(\w+)\s*\{\s*type\s+cellZone\s*;\s*cellLabels\s+'
            r'List<label>\s+(\d+)\s*[({]([^)}]*)[)}]', text):
        labels = [int(x) for x in body.split()]
        if len(labels) == 1 and int(n) > 1:     # uniform list n{label}
            labels *= int(n)
        for c in labels:
            zone[c] = name
    return [zone[c] for c in range(len(zone))]


def last_times(case, n=2):
    times = sorted((float(t), t) for t in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', t) and float(t) > 0)
    return [t for _, t in times[-n:]]


class Run:
    def __init__(self, case, time):
        self.case = case
        region = f'{case}/{time}/fluidRegion'
        props = f'{case}/constant/fluidRegion/thermophysicalProperties'
        self.rho = v.read_scalar(props, 'rho')
        self.mu = v.read_scalar(props, 'mu')
        self.Pr = v.read_scalar(props, 'Pr')
        self.Cp = v.read_scalar(props, 'Cp')
        self.nu = self.mu/self.rho
        self.kappa = self.Cp*self.mu/self.Pr
        self.U = v.read_field(f'{region}/U')
        self.Re = v.read_field(f'{region}/Re')
        self.Kd = v.read_field(f'{region}/Kd')
        self.htc = v.read_field(f'{region}/htc')
        self.T = v.read_field(f'{region}/T')
        self.alphas = v.read_field(f'{region}/alpha.structure')
        phase = uncommented(f'{case}/constant/fluidRegion/phaseProperties')
        structure = block(phase, 'structureProperties')
        self.zones = cell_zones(case)
        self.Dh, self.Tw = [], []
        for z in self.zones:
            zt = block(structure, z)
            self.Dh.append(entry(zt, 'Dh'))
            self.Tw.append(entry(block(zt, 'powerModel'), 'T')
                           if re.search(r'powerModel\s*\{', zt) else 0.0)
        models = uncommented(f'{case}/constant/fluidRegion/models')
        key = ':'.join(self.zones)
        self.drag = block(block(models, 'dragModels'), key)
        heat = block(models, 'heatTransferModels')
        self.heat = block(heat, key) if heat.strip() else None
        self.n = len(self.zones)
        for name in ('U', 'Re', 'Kd', 'htc', 'T', 'alphas'):
            if isinstance(getattr(self, name), float):
                setattr(self, name, [getattr(self, name)]*self.n)

    def magU(self, i):
        return math.sqrt(sum(c*c for c in self.U[i]))

    def ReDef(self, i):
        """Reynolds number of the definition, without the floor."""
        return self.magU(i)*self.Dh[i]/self.nu

    def KdFactor(self, i):
        """Kd/f = (1 - alpha_s) rho |U|/(2 Dh)."""
        return (1 - self.alphas[i])*self.rho*self.magU(i)/(2*self.Dh[i])


# * * * * * * * * * * * * Published friction factors  * * * * * * * * * * * #

def blend(Re, fl, ft, ReL, ReT):
    """Laminar, intermittency-weighted transition, turbulent."""
    if Re <= ReL:
        return fl
    if Re >= ReT:
        return ft
    psi = (Re - ReL)/(ReT - ReL)
    return fl*math.sqrt(1 - psi) + ft*math.sqrt(psi)


def regime(Re, ReL, ReT):
    return 'lam' if Re <= ReL else ('turb' if Re >= ReT else 'trans')


def wire_wrap(d):
    D, Dw, H = d['pinDiameter'], d['wireDiameter'], d['wireLeadLen']
    return D, Dw, H, d.get('pinPitch', D + 1.0444*Dw)


def friction(model, d, Re):
    """Darcy friction factor of the published correlation 'model', with
    the inputs d (geometry, roughness) read from the case."""
    if model == 'Churchill':
        A = (-2.457*math.log((7/Re)**0.9 + 0.27*d['surfaceRoughness']))**16
        B = (37530/Re)**16
        return 8*((8/Re)**12 + (A + B)**-1.5)**(1/12)
    if model == 'Colebrook':           # Filonenko
        return (1.82*math.log10(Re) - 1.64)**-2
    if model == 'ReynoldsPower':       # Drew, Koo and McAdams (Darcy)
        return 4*(0.0014 + 0.125*Re**-0.32)
    if model == 'GunterShaw':          # ReynoldsPower of the directional run
        return 0.96*Re**-0.145
    if model == 'Engel':
        return blend(Re, 99/Re, 0.48/Re**0.25, 400, 5000)
    if model == 'modifiedEngel':
        return blend(Re, 110/Re, 0.37/Re**0.25, 400, 5000)
    if model == 'Rehme':
        D, Dw, H = d['pinDiameter'], d['wireDiameter'], d['wireLeadLen']
        Nr, Pw = d['numberOfPins'], d['wetWrapPerimeter']
        P = D + 1.0444*Dw
        F = (P/D)**0.5 + (7.6*(D + Dw)/H*(P/D)**2)**2.16
        pins = Nr*math.pi*(D + Dw)
        return (64/Re*F**0.5 + 0.0816/Re**0.133*F**0.9335)*pins/(pins + Pw)
    if model == 'NoKazimi':
        D, Dw, H, P = wire_wrap(d)
        fL = 32/math.sqrt(H)*(P/D)**1.5/Re
        M = (1.034/(P/D)**0.124
             + 29.7*(P/D)**6.94*Re**0.086/(H/D)**2.239)**0.885
        return blend(Re, fL, 0.316*M/Re**0.25, 400, 2600)
    if model == 'BaxiDalleDonne':
        D, Dw, H, P = wire_wrap(d)
        fl = 320/math.sqrt(100*H)*(P/D)**1.5/Re
        M = (1.034/(P/D)**0.124
             + 29.6*(P/D)**6.94*Re**0.086/(H/D)**2.239)**0.885
        return blend(Re, fl, 0.316*M/Re**0.25, 400, 5000)
    raise ValueError(model)


# Regime limits of the published correlations that have regimes
LIMITS = {'Engel': (400, 5000), 'modifiedEngel': (400, 5000),
          'NoKazimi': (400, 2600), 'BaxiDalleDonne': (400, 5000)}

# Published Nusselt correlation of each run: (name, Nu(Re, Pr), exponent of
# Tw/T, series conductance)
NUSSELT = {
    'Churchill': ('Dittus-Boelter',
                  lambda Re, Pr: 0.023*Re**0.8*Pr**0.4, 0, False),
    'Colebrook': ('Skupinski 4.82 + 0.0185 Pe^0.827',
                  lambda Re, Pr: 4.82 + 0.0185*(Re*Pr)**0.827, 0, False),
    'ReynoldsPower': ('laminar 48/11', lambda Re, Pr: 48/11, 0, False),
    'Engel': ('Dittus-Boelter (Tw/T)^-0.5',
              lambda Re, Pr: 0.023*Re**0.8*Pr**0.4, -0.5, False),
    'modifiedEngel': ('Dittus-Boelter + wall',
                      lambda Re, Pr: 0.023*Re**0.8*Pr**0.4, 0, True),
    'Rehme': ('Lyon 7 + 0.025 Pe^0.8 + wall',
              lambda Re, Pr: 7 + 0.025*(Re*Pr)**0.8, 0, True),
    'NoKazimi': ('laminar 3.657 + wall', lambda Re, Pr: 3.657, 0, True),
    'BaxiDalleDonne': ('Seban-Shimazaki 5 + 0.025 Pe^0.8',
                       lambda Re, Pr: 5 + 0.025*(Re*Pr)**0.8, 0, False),
}

DRAG_INPUTS = ['surfaceRoughness', 'pinDiameter', 'wireDiameter',
               'wireLeadLen', 'pinPitch', 'numberOfPins', 'wetWrapPerimeter']


def inputs(text):
    d = {}
    for k in DRAG_INPUTS:
        x = entry(text, k, default=float('nan'))
        if not math.isnan(x):
            d[k] = x
    return d


def rel(a, b):
    return abs(a - b)/abs(b)


checks = v.Checks('Fluid-structure correlations, onePhase, 1-D channel')


# * * * * * * * * * * * * * One correlation per run * * * * * * * * * * * * #

for c in correlations:
    case = f'run/{c}'
    tPrev, t = last_times(case)
    run, prev = Run(case, t), Run(case, tPrev)
    d = inputs(run.drag)
    name, Nu, expTc, wall = NUSSELT[c]
    hAdd = entry(run.heat, 'addH') if wall else None
    print(f'\n{c} (time {t}), heat transfer: {name}\n')
    print(f'{"zone":>4} {"|U| [m/s]":>10} {"Re":>10} {"regime":>6} '
          f'{"f":>12} {"Kd rel.diff":>11} {"htc [W/m2/K]":>13} '
          f'{"htc rel.diff":>12}')
    errRe = errKd = errHtc = dU = 0.0
    count = {'lam': 0, 'trans': 0, 'turb': 0}
    for i in range(run.n):
        Re = max(run.ReDef(i), RE_MIN)
        f = friction(c, d, Re)
        Kd = run.KdFactor(i)*f
        Kdi = run.Kd[i]
        # Isotropic drag: Kd I
        errKd = max(errKd, max(abs(Kdi[k] - (Kd if k in (0, 4, 8) else 0))
                               for k in range(9))/Kd)
        errRe = max(errRe, rel(run.Re[i], Re))
        h = run.kappa/run.Dh[i]*Nu(Re, run.Pr)
        if expTc and run.Tw[i] > 0:
            h *= (run.Tw[i]/run.T[i])**expTc
        if wall:
            h = h*hAdd/(h + hAdd)
        errHtc = max(errHtc, rel(run.htc[i], h))
        dU = max(dU, max(abs(a - b) for a, b in zip(run.U[i], prev.U[i]))
                 / run.magU(i))
        reg = regime(Re, *LIMITS[c]) if c in LIMITS else '-'
        if c in LIMITS:
            count[reg] += 1
        print(f'{run.zones[i]:>4} {run.magU(i):>10.6f} {Re:>10.5g} {reg:>6} '
              f'{f:>12.6g} {rel(Kdi[0], Kd):>11.2e} {run.htc[i]:>13.6g} '
              f'{rel(run.htc[i], h):>12.2e}')
    checks.add(f'{c}: Re, max rel. diff. over cells', errRe, 0, TOL)
    checks.add(f'{c}: Kd, max rel. diff. over cells', errKd, 0, TOL)
    checks.add(f'{c}: htc ({name.split()[0]}), max rel. diff.', errHtc, 0,
               TOL)
    checks.add(f'{c}: U change over the last {float(t) - float(tPrev):g} s',
               dU, 0, 1e-12)
    if c in LIMITS:
        for reg in ('lam', 'trans', 'turb'):
            checks.add_minimum(f'{c}: cells in the {reg} range', count[reg],
                               1)


# * * * * * * * * * * * * * * * Directional drag * * * * * * * * * * * * * * #

def unit(x):
    n = math.sqrt(sum(a*a for a in x))
    return [a/n for a in x]


def cross(a, b):
    return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2],
            a[0]*b[1] - a[1]*b[0]]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def directional_Kd(run, axes, models, aniso, i, signed=False,
                   anisoPrefactor=False):
    """Global drag tensor (9 components) of cell i; signed and
    anisoPrefactor give the alternative definitions used to show that the
    checks can tell them apart."""
    U = run.U[i]
    K = [0.0]*9
    for k, (e, (model, d)) in enumerate(zip(axes, models)):
        Uk = dot(e, U)
        Re = max((Uk if signed else abs(Uk))*aniso[k]*run.Dh[i]/run.nu,
                 RE_MIN)
        Kk = run.KdFactor(i)*friction(model, d, Re)
        if anisoPrefactor:
            Kk /= aniso[k]
        for a in range(3):
            for b in range(3):
                K[3*a + b] += Kk*e[a]*e[b]
    return K


def tensor_diff(K, ref):
    return max(abs(a - b) for a, b in zip(K, ref))/max(abs(x) for x in ref)


def directional_errors(run, axes, models, aniso, table=False):
    """Largest relative differences over the cells of the written Kd and Re
    from their definitions."""
    errKd = errRe = 0.0
    if table:
        print(f'  {"zone":>4} {"U_x [m/s]":>10} {"Re_lx":>10} {"Re_ly":>10} '
              f'{"Re_lz":>8} {"Kd_xx":>12} {"Kd_xy":>12} {"Kd_zz":>12} '
              f'{"rel.diff":>9}')
    for i in range(run.n):
        ref = directional_Kd(run, axes, models, aniso, i)
        errKd = max(errKd, tensor_diff(run.Kd[i], ref))
        errRe = max(errRe, rel(run.Re[i], max(run.ReDef(i), RE_MIN)))
        if table:
            Re_l = [max(abs(dot(e, run.U[i]))*a*run.Dh[i]/run.nu, RE_MIN)
                    for e, a in zip(axes, aniso)]
            print(f'  {run.zones[i]:>4} {run.U[i][0]:>10.6f} '
                  f'{Re_l[0]:>10.5g} {Re_l[1]:>10.5g} {Re_l[2]:>8.3g} '
                  f'{run.Kd[i][0]:>12.6g} {run.Kd[i][1]:>12.6g} '
                  f'{run.Kd[i][8]:>12.6g} {tensor_diff(run.Kd[i], ref):>9.2e}')
    return errKd, errRe


print('\nDirectional drag: localX Engel, localY ReynoldsPower 0.96 Re^-0.145,'
      ' localZ Churchill')
for case in (f'run/{r}' for r in directional):
    # Every time step written: the first (3 relaxed outer iterations from
    # Kd = 0), the 10th and the 20th (30 and 60 outer iterations)
    times = last_times(case, n=1000)
    frame = uncommented(f'{case}/constant/fluidRegion/frame')
    ex = unit(vector_entry(frame, 'localX'))
    ez = unit(vector_entry(frame, 'localZ'))
    ey = cross(ez, ex)
    axes = (ex, ey, ez)
    aniso = vector_entry(frame, 'localDhAnisotropy')
    label = case.split('/')[-1]
    print(f'\n{case}: localX {ex}, localY {ey}, localZ {ez}, '
          f'localDhAnisotropy {aniso}')
    run = Run(case, times[0])
    models = []
    for axis in ('localX', 'localY', 'localZ'):
        text = block(run.drag, axis)
        mtype = re.search(r'type\s+(\w+)\s*;', text).group(1)
        models.append(('GunterShaw' if mtype == 'ReynoldsPower' else mtype,
                       inputs(text)))
    errKd, errRe = directional_errors(run, axes, models, aniso)
    print(f'\n  time {times[0]} (first step): Kd rel. diff. {errKd:.3e}')
    checks.add_minimum(f'{label} t={times[0]}: Kd relaxed, differs by',
                       errKd, 1e-3)
    for t in (times[9], times[19]):
        run = Run(case, t)
        print(f'\n  time {t}')
        errKd, errRe = directional_errors(run, axes, models, aniso,
                                          table=(t == times[19]))
        print(f'  Kd rel. diff. {errKd:.3e}, Re rel. diff. {errRe:.3e}')
        checks.add(f'{label} t={t}: Kd = R diag(Kd_k) R^T', errKd, 0, TOL)
        checks.add(f'{label} t={t}: Re (isotropic)', errRe, 0, TOL)
    # The alternative definitions must differ from the written Kd of the
    # last time by more than 1e-3 in at least one cell, so that the check
    # above tells them apart
    for k, a, kw in (('signed U_k', aniso, {'signed': True}),
                     ('Dh a_k in the prefactor', aniso,
                      {'anisoPrefactor': True}),
                     ('no localDhAnisotropy', [1, 1, 1], {})):
        worst = max(tensor_diff(run.Kd[i], directional_Kd(
            run, axes, models, a, i, **kw)) for i in range(run.n))
        checks.add_minimum(f'{label}: Kd with {k} differs by', worst, 1e-3)

sys.exit(checks.report())
