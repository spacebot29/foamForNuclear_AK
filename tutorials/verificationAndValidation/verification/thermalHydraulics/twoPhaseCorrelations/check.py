"""
Checks of the twoPhaseCorrelations case (run by Allrun).

Usage: python3 check.py [run ...]   (default: the runs of Allrun, run/<run>)

Each run evaluates its models once on prescribed fields (fluid mechanics and
energy off, one outer iteration). check.py reads the fields written at time
1 (alpha, U, T and p of both fluids, which must equal the inputs of time 0),
the properties (thermo/), the zones (constant/fluidRegion/structure) and the
models file of the run, evaluates the published forms below, or the forms
documented in the class descriptors where the code departs from them on
purpose, and compares them with the written results cell by cell.

Symbols: alpha_s structure fraction, a_k = alpha_k/(1 - alpha_s) normalised
fraction of fluid k (a = a_v), U_r = U_v - U_l, Dh hydraulic diameter of the
zone, d dispersed diameter (1 mm for the vapour, 10 mm for the liquid),
subscript c the continuous fluid, nu = mu/rho, Pr = c_p mu/kappa.
Conventions of the code (FFDragFactor, FSDragFactor): the drag coefficients
are per unit cell volume; the interfacial one is
    Kd = (1 - alpha_s) rho_c |U_r| f_d/(2 d),
so that each model below is written as the coefficient K it gives.
Pair Reynolds number: Re = max(|U_r| d/nu_c, 10).

Interfacial drag
  SchillerNaumann  Schiller and Naumann (1933) in the form of OpenFOAM
      (dragModel.C, SchillerNaumann.C): K = (1 - alpha_s) 0.75 Cd
      max(a_d, alpha_r) rho_c |U_r|/d, Cd = 24 (1 + 0.15 Re^0.687)/Re below
      Re = 1000 and 0.44 above, alpha_r = 1e-3 the larger residualAlpha
  Bestion  TRACE V5.0 theory manual eq. 4-15, 4-17, 4-31, 4-32 (liquid
      continuous): K = (1 - alpha_s) a (1-a)^3 rho_v P_s |U_r|/(0.188^2 Dh),
      P_s = [((1 - C0 a)/(1-a)) |U_v| - C0 |U_l|]^2/U_r^2 not less than 0.05
      (TRACE p. 127 and 147), C0 = 1.2 - 0.2 (rho_v/rho_l)^0.5; the upper
      limit maxProfileSlip (20) is the code's
  BestionTRACE  the same with P_s = 1 (C0 = 1, TRACE rod bundles)
  Wallis  No and Kazimi, MIT-EL 83-003, eq. 5.2.5-16, 5.2.5-17 with the
      Wallis factor 0.005 (1 + 300 delta/D) of Fig. 5.12 and a uniform film,
      delta/D = (1 - a^0.5)/2: K = (1 - alpha_s) 0.01 a^0.5
      (1 + 150 (1 - a^0.5)) rho_v |U_r|/D. The code uses d for D and rho_c
      for rho_v (descriptor): published form where the vapour is continuous
      (this run) and d = Dh (zones with Dh = 10 mm); in the other zones
      checked against the form with d
  Autruffe  Wilson and Kazimi, MIT-EL 80-010, eq. 5-33: K = (1 - alpha_s)
      (4.31/(2 Dh)) rho_v |U_r| max([(1-a)(1 + 75 (1-a))]^0.95, 0.005), the
      lower limit 0.005 being the code's
  NoKazimi  Chenu, EPFL thesis 5172 (2011), eq. 3.16 with the area of eq.
      3.12, as the descriptor documents (No and Kazimi keep the drag after
      dryout equal to that before): K = (1 - alpha_s) A min(a, 0.99)
      min((1-a)/0.043, 1) 0.005 (1 + 234.3 (1 - a^0.5)^1.15) rho_v |U_r|/2,
      A = 4 pi/(D (2 sqrt(3) (P/D)^2 - pi)); min(a, 0.99) is the code's
Interfacial area
  spherical  6 a_d/d per unit fluid volume, times (1 - a_d)/(1 - 0.9) above
      a_d = 0.9 (cutoffAlpha, the code's)
  NoKazimi  No and Kazimi, Table 5.4: A alpha_v min((1-a)/0.043, 1)
Interfacial heat transfer
  Ranz-Marshall  H_l = (kappa_l/d) (2 + 0.6 Re^(1/2) Pr_l^(1/3)) (TRACE,
      as quoted by Chenu eq. 3.20); Nu constant: H = Nu kappa_k/d
  NoKazimi  Chenu eq. 3.22 as documented by the descriptor: H_l =
      min(a_i kappa_l/max(a_l (1-a_l), 1e-2) + 27.73 alpha_l rho_l |U_l| c_p,l
      Pr_l, (R/(2 pi M))^(1/2) (rho_v L)^2/(p T_i^(1/2))), with the
      Hertz-Knudsen coefficient (R/(2 pi M))^(1/2) in place of the printed
      (M/(2 pi R))^(1/2), the limit 1e-2 the code's, R = N_A k with the
      constants of OpenFOAM (8.31447 J/(mol K)), M = 22.989769 g/mol
  T.interface without phase change: the temperature at which the two heat
      fluxes to the interface cancel, (H_l T_l + H_v T_v)/(H_l + H_v), the
      temperature of the only fluid present elsewhere
Phase change (heatDriven, conductionLimited, adjust false): T_i the
  saturation temperature, dmdt = a_i (H_l (T_l - T_i) + H_v (T_v - T_i))/L,
  set to 0 where it would remove a fluid that is absent (this does not act
  here: the interfacial areas of the runs vanish with either fluid).
  waterTRACE  TRACE V5.0 eq. 11-4 to 11-8 (two iterations, p not below
      610.8 Pa), 11-11, 11-17, 11-21
  BrowningPotter  the fit documented by the descriptor, ln(p/1 MPa) =
      7.827 - 11275/T - 461920/T^2 solved for T; also compared with the
      vapour-pressure equation of Fink and Leibowitz (ANL/RE-95/2, eq. 1),
      ln(p/1 MPa) = 11.9463 - 12633.7/T - 0.4672 ln T, solved by bisection
  FinkLeibowitz  ANL/RE-95/2 eq. 3: L = 393370 (1 - T/T_c) + 4398600
      (1 - T/T_c)^0.29302 J/kg, T_c = 2503.7 K, T limited to [371, 2500] K
Wall heat transfer (contact partition 1)
  Gorenflo  TRACE eq. 6-68, 6-69, 6-74: h = [h0 F A ((T_w - T_sat)/q0)^n]
      ^(1/(1-n)), F = 1.73 p_r^0.27 + (6.1 + 0.68/(1 - p_r)) p_r^2, n = 0.9 -
      0.3 p_r^0.15, A = (R_p/0.4 um)^0.133, h0 = 5600 W/(m2 K), q0 = 2e4
      W/m2, p_r = p/22.09 MPa, T_sat from waterTRACE, 0 for T_w <= T_sat
  Shah  form documented by the descriptor (Shah 1992 not read): h =
      (C p_r^m (T_w - T_l)^0.7)^(1/0.3), p_r = p/35 MPa, (C, m) from (13.7,
      0.22) at p_r <= 5e-4 linearly to (6.9, 0.12) at p_r >= 1.5e-3; the
      fluid temperature, not T_sat, and p_c = 35 MPa are deliberate and
      documented
Wall friction multipliers (twoPhaseDragMultiplierModel descriptor), with
  K*_k = (1 - alpha_s) rho_k |U_k| f_k/(2 Dh_k) the drag of fluid k alone
  (Blasius, f_k = 0.316 Re_k^-0.25, Re_k = max(a_k |U_k| Dh/nu_k, 10); Dh_k
  is d for the dispersed vapour, rescaled to Dh in the friction of the
  vapour alone; the liquid, the multiplier fluid, is continuous in these
  runs, so that Dh_l = Dh), x_k = alpha_k rho_k |U_k|/sum, X = X_tt =
  (mu_l/mu_v)^0.1 (x_l/x_v)^0.9 (rho_v/rho_l)^0.5 limited to [minXLM,
  maxXLM] of each fluid, switches below x = 1e-6, then both rescaled to
  X_l X_v = 1:
      K_tot U = min(phi^2, 1000) K*_l max(a_l, 1e-9)^2 |U_l|  (phi^2 = 1 above
          a_l = 0.9999, 0.999 for LottesFlinnNguyen)
      vapourFloor: F_o = K*_v (d/Dh) a_v^2 |U_v|, K_o U = max(1 -
          K_tot U/F_o, 0) F_o
      filmBreakdown (TRACE eq. 4-181 to 4-183): f_w = min(a_l Dh/(4 delta_c),
          1), K_tot U -> f_w K_tot U, K_o U = (1 - f_w) K*_v (d/Dh) |U_v|
      Kd_l = f_l K_tot U/max(|U_l|, 1e-9), Kd_v = (f_v K_tot U +
          K_o U)/max(|U_v|, 1e-9), f_l the contact partition, f_v = 1 - f_l
  LockhartMartinelli  phi^2 = 1 + 20/X + 1/X^2 (Chisholm's form; Chenu eq.
      3.55, 3.56)
  LottesFlinn  phi^2 = max(a_l, 1e-9)^-2 (TRACE eq. 4-174)
  KottowskiSavatteri  log10 phi = 0.1046 l^2 - 0.5098 l + 0.6252, l =
      log10 X, X in [0.07, 30] (Kottowski and Savatteri 1984, eq. 20, 22;
      Chenu eq. 3.59)
  Kaiser88  ln phi = 1.48 - 1.05 ln X^0.5 + 0.09 (ln X^0.5)^2 (Chenu eq.
      3.60), Kaiser74 phi = 8.2 X^-0.55 (eq. 3.61), ChenKalish ln(1/phi) =
      -1.59 + 0.518 ln X - 0.0867 (ln X)^2 (eq. 3.62): as quoted by Chenu,
      the original papers not read; X held in [0.07, 30] by the code
  LottesFlinnNguyen  phi^2 = (1 - (1 + X^0.8)^-0.378)^-2, the Lottes-Flinn
      form with the void fraction of Nguyen (Chenu eq. 3.57, 3.58)

Checks, for each run: the input fields unchanged at time 1; every written
result of its models above, cell by cell; at least one cell on each side of
every limit and switch of the models; and, where the code once used or the
literature gives another convention (alpha_d left out, P_s limited from
above at 0.05, rho_c for rho_v, no dryout factor, the printed kinetic
coefficient, Pr = c_p, T_w - T_l for T_w - T_sat and the converse, p_c 25.64
MPa, no rescaling of X), that this convention differs from the written
value by more than 1e-3 in at least one cell, so that the check can tell
them apart. Not covered: the sub-models of multiRegimeBoiling (Chen F and
S, Basu, Saha-Zuber, the CHF table, Groeneveld-Stewart), which write no
field of their own.

Tolerances. 1e-10 relative difference, cell by cell (relative to 1e-12
times the largest reference of the field where the reference is 0), the
value of the single-phase correlations case, fixed before the first run.
The models are evaluated once on fields written with 17 digits and read
back exactly, and check.py computes the normalised fractions as the code
does, so the differences are the round-off of the formulas: the first run
gave at most 1.6e-15 (Kd.vapour.structure of LottesFlinn), with 0 in 71 of
the 118 comparisons. 1e-10 leaves room for another compiler or libm (pow,
exp and log differ by an ulp; the largest amplification is the exponent
1/(1-n) of the wall coefficients, 3.3 to 6.3), while a change of a
constant in its fourth significant digit changes the results by 1e-6 or
more where the term matters (0.188 to 0.1881 in Bestion: 1.1e-3). The
inputs at time 1 must equal those at time 0 to 1e-14 (alpha is
scaled by 1 - alpha_s at start-up; the first run gave 0). The
Browning-Potter fit, which the descriptor says differs from the
Fink-Leibowitz equation by up to about 0.6 K between 900 and 1400 K,
differs by 0.605 K at most in the 12 cells in that range: bound 0.7 K, so
that a change of the fit by more than 0.1 K fails.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

TOL = 1e-10
TOL_INPUT = 1e-14
SMALL = 1e-15                       # OpenFOAM's SMALL (double)
R_GAS = 6.0221417930e23*1.38065e-23  # N_A k of OpenFOAM, J/(mol K)
RE_MIN = 10.0                       # residualFluidFluidRe and
                                    # residualFluidStructureRe (defaults)
N = 30
RUNS = ['SchillerNaumann', 'Bestion', 'BestionTRACE', 'Wallis', 'Autruffe',
        'NoKazimi', 'LockhartMartinelli', 'LockhartMartinelliFilm',
        'LottesFlinn', 'LottesFlinnFilm', 'KottowskiSavatteri', 'Kaiser74',
        'Kaiser88', 'ChenKalish', 'LottesFlinnNguyen', 'Gorenflo']
MULTIPLIERS = ['LockhartMartinelli', 'LockhartMartinelliFilm', 'LottesFlinn',
               'LottesFlinnFilm', 'KottowskiSavatteri', 'Kaiser74',
               'Kaiser88', 'ChenKalish', 'LottesFlinnNguyen']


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
    """Entry 'key value;' of the top level of a dictionary text."""
    top, depth = [], 0
    for c in text:
        depth += {'{': 1, '}': -1}.get(c, 0)
        top.append(c if depth == 0 or c == '}' else ' ')
    m = re.findall(r'(?:^|[\s;{}])' + re.escape(key) + r'\s+([^\s;]+)\s*;',
                   ''.join(top))
    if not m:
        if default is None:
            raise ValueError(f'no entry {key}')
        return default
    try:
        return float(m[0])
    except ValueError:
        return m[0].strip('"')


def coefficient(path, key):
    """First coefficient of an entry 'key<8> (c0 ...);' (constant
    property)."""
    m = re.findall(re.escape(key) + r'<8>\s*\(([^)]*)\)', uncommented(path))
    if len(m) != 1:
        raise ValueError(f'{path}: {len(m)} entries {key}')
    return float(m[0].split()[0])


class Fluid:
    def __init__(self, case, name, props):
        th = f'{case}/constant/fluidRegion/thermophysicalProperties.{name}'
        self.rho = coefficient(th, 'rhoCoeffs')
        self.mu = coefficient(th, 'muCoeffs')
        self.kappa = coefficient(th, 'kappaCoeffs')
        self.Cp = coefficient(th, 'CpCoeffs')
        self.W = v.read_scalar(th, 'molWeight')
        self.nu = self.mu/self.rho
        self.Pr = self.Cp*self.mu/self.kappa
        self.residualAlpha = entry(props, 'residualAlpha')
        self.minXLM = entry(props, 'minXLM', 1e-4)
        self.maxXLM = entry(props, 'maxXLM', 1/self.minXLM)
        self.d = entry(block(props, 'dispersedDiameterModel'), 'value')


class Run:
    def __init__(self, name):
        self.name = name
        case = self.case = f'run/{name}'
        const = f'{case}/constant/fluidRegion'
        phase = uncommented(f'{const}/phaseProperties')
        self.l = Fluid(case, 'liquid', block(phase, 'liquidProperties'))
        self.vap = Fluid(case, 'vapour', block(phase, 'vapourProperties'))
        # Zones: cell i is zone z<i>
        zones = re.findall(r'(\w+)\s*\{\s*type\s+cellZone\s*;\s*cellLabels'
                           r'\s+List<label>\s+1\s*\(\s*(\d+)\s*\)',
                           uncommented(f'{const}/polyMesh/cellZones'))
        if sorted((int(c), z) for z, c in zones) != \
                [(i, f'z{i:02d}') for i in range(N)]:
            raise ValueError(f'{case}: cell i is not zone z<i>')
        structure = uncommented(f'{const}/structure')
        self.Dh, self.Tw = [], []
        for i in range(N):
            zt = block(structure, f'z{i:02d}')
            self.Dh.append(entry(zt, 'Dh'))
            self.Tw.append(entry(block(zt, 'powerModel'), 'T'))
        self.models = uncommented(f'{const}/models')
        # Fields at time 1 (the models' inputs and results) and time 0
        self.t1 = f'{case}/1/fluidRegion'
        self.t0 = f'{case}/0/fluidRegion'
        self.alphas = self.field('alpha.structure')
        self.al = self.field('alpha.liquid')
        self.av = self.field('alpha.vapour')
        self.Ul = [u[0] for u in self.field('U.liquid')]
        self.Uv = [u[0] for u in self.field('U.vapour')]
        self.Tl = self.field('T.liquid')
        self.Tv = self.field('T.vapour')
        self.p = self.field('p')
        # Normalised fractions, as the code: alpha/(1 - alpha_s)
        self.anl = [a/(1 - s) for a, s in zip(self.al, self.alphas)]
        self.anv = [a/(1 - s) for a, s in zip(self.av, self.alphas)]
        self.magUl = [abs(u) for u in self.Ul]
        self.magUv = [abs(u) for u in self.Uv]
        self.magUr = [abs(b - a) for a, b in zip(self.Ul, self.Uv)]
        # Dispersion
        geom = block(block(self.models, 'pairGeometryModels'),
                     'liquid.vapour')
        disp = entry(block(geom, 'dispersionModel'), 'dispersedPhase')
        self.dispersed = disp
        self.cont = self.l if disp == 'vapour' else self.vap
        self.disp = self.vap if disp == 'vapour' else self.l
        self.d = self.disp.d
        self.alphaD = self.av if disp == 'vapour' else self.al
        self.alphaC = self.al if disp == 'vapour' else self.av
        cp = re.search(r'"liquid.structure"\s*\{\s*contactPartitionModel\s*'
                       r'\{\s*type\s+constant\s*;\s*value\s+([^\s;]+)\s*;',
                       self.models)
        self.fl = float(cp.group(1))

    def field(self, name, time=1):
        x = v.read_field(f'{self.t1 if time == 1 else self.t0}/{name}')
        return x if isinstance(x, list) else [x]*N

    def ReFF(self, i):
        return max(self.magUr[i]*self.d/self.cont.nu, RE_MIN)


# * * * * * * * * * * * * * * * Comparisons  * * * * * * * * * * * * * * * * #

def rel_errors(values, refs):
    """|value - ref| relative to |ref|, or to 1e-12 times the largest |ref|
    of the field where ref is 0."""
    scale = 1e-12*max([abs(r) for r in refs] + [1e-300])
    return [abs(a - b)/max(abs(b), scale) for a, b in zip(values, refs)]


def compare(label, values, refs, cells=None):
    cells = range(N) if cells is None else cells
    e = rel_errors([values[i] for i in cells], [refs[i] for i in cells])
    checks.add(label, max(e), 0, TOL)
    return e


def compare_tensor(label, tensors, refs):
    """Isotropic tensors: the three diagonal components against ref, the
    off-diagonal ones against 0 (relative to |ref|)."""
    scale = 1e-12*max([abs(r) for r in refs] + [1e-300])
    worst = 0.0
    for t, r in zip(tensors, refs):
        den = max(abs(r), scale)
        for k in range(9):
            worst = max(worst, abs(t[k] - (r if k in (0, 4, 8) else 0))/den)
    checks.add(label, worst, 0, TOL)
    return worst


def differs(label, values, alt, cells=None):
    """Largest relative difference from an alternative convention, over the
    cells where it is not 0: must exceed 1e-3."""
    cells = range(N) if cells is None else cells
    worst = max((abs(values[i] - alt[i])/abs(alt[i]) for i in cells
                 if alt[i] != 0), default=0.0)
    checks.add_minimum(label, worst, 1e-3)


def count(label, n):
    checks.add_minimum(label, n, 1)


def table(r, columns, rows):
    """Print one line per cell: zone, a_v and the given columns."""
    print(f'  {"zone":>4} {"a_v":>7} ' + ' '.join(f'{c:>12}' for c in columns))
    for i in range(N):
        print(f'  z{i:02d} {r.anv[i]:>7.5g} '
              + ' '.join(f'{x:>12.5g}' for x in rows[i]))


def check_inputs(r):
    """The prescribed fields at time 1 equal the inputs of time 0."""
    worst = 0.0
    for name, scaled in (('alpha.liquid', True), ('alpha.vapour', True),
                         ('T.liquid', False), ('T.vapour', False),
                         ('p', False)):
        a1, a0 = r.field(name), r.field(name, 0)
        ref = [x*(1 - s) if scaled else x for x, s in zip(a0, r.alphas)]
        worst = max(worst, max(rel_errors(a1, ref)))
    for name in ('U.liquid', 'U.vapour'):
        a1 = [u[0] for u in r.field(name)]
        a0 = [u[0] for u in r.field(name, 0)]
        worst = max(worst, max(rel_errors(a1, a0)))
    checks.add(f'{r.name}: inputs unchanged at time 1', worst, 0, TOL_INPUT)


# * * * * * * * * * * * * * * Published forms  * * * * * * * * * * * * * * * #

def tsat_water(p):
    """TRACE V5.0 eq. 11-4 to 11-8 (p < 90.56466 kPa, p not below 610.8 Pa,
    two iterations), 11-11, 11-17, 11-21."""
    if p < 90.56466e3:
        ps = max(p, 610.8)
        Ts = -2263.0/(0.434*math.log(ps/100000.0) - 6.064)       # 11-7
        for _ in range(2):
            psa = (24821.0*(Ts/338.0)**-5.3512
                   * math.exp(20.387*(Ts - 338.0)/Ts))           # 11-6
            hs = 3180619.59 - 2470.2120*Ts                       # 11-4
            Ts = Ts/(1 - 461.4975*Ts/hs*math.log(ps/psa))        # 11-8
        return Ts
    if p < 13.969971285053e6:
        return 117.8*(1e-5*p)**0.223 + 255.2                     # 11-11
    if p < 22.12e6:
        lp = math.log(p)
        return ((4264.8240952941
                 + math.sqrt(-13666986.708428 + 1166669.3278328*lp))
                / (27.304833093884 - lp))                         # 11-17
    return 4924.9229/(24.520401 - math.log(p))                   # 11-21


def tsat_sodium_fit(p):
    """Fit documented by the BrowningPotter descriptor."""
    return 923840.0/(-11275 + math.sqrt(
        127125625 + 1847680*(7.827 - math.log(p/1e6))))


def tsat_sodium_FL(p):
    """Fink and Leibowitz, ANL/RE-95/2, eq. 1, solved by bisection."""
    lp = math.log(p/1e6)
    return v.bisect(lambda T: 11.9463 - 12633.7/T - 0.4672*math.log(T) - lp,
                    300.0, 3000.0)


def latent_heat_FL(T):
    """Fink and Leibowitz, ANL/RE-95/2, eq. 3 (J/kg)."""
    x = 1 - min(max(T, 371.0), 2500.0)/2503.7
    return 393370*x + 4398600*x**0.29302


def schiller_naumann_Cd(Re):
    return 24*(1 + 0.15*Re**0.687)/Re if Re < 1000 else 0.44


def pin_lattice_A(text):
    D, P = entry(text, 'pinDiameter'), entry(text, 'pinPitch')
    return 4*math.pi/(D*(2*math.sqrt(3)*(P/D)**2 - math.pi))


def nusselt_htc(r, side, text):
    """FF NusseltReynoldsPrandtlPower: kappa_k/max(d, 1e-4) (A + B Re^C
    Pr_c^D) with the constants of the models file."""
    A, B = entry(text, 'const'), entry(text, 'coeff')
    C, D = entry(text, 'expRe'), entry(text, 'expPr')
    k = (r.l if side == 'liquid' else r.vap).kappa
    return [k/max(r.d, 1e-4)*(A + B*r.ReFF(i)**C*r.cont.Pr**D)
            if B != 0 else k/max(r.d, 1e-4)*A for i in range(N)]


def phase_change_dmdt(r, hl, hv, iA, Ti, L):
    """heatDriven, conductionLimited, then the limiter that keeps an absent
    fluid from losing mass (it does not act here: the interfacial areas of
    the runs vanish with either fluid); the limit by the mass of the fluid
    that loses it is switched off in fvSolution (massTransferSafetyFactor
    1e30)."""
    out = []
    for i in range(N):
        m = iA[i]*(hl[i]*(r.Tl[i] - Ti[i]) + hv[i]*(r.Tv[i] - Ti[i]))/L[i]
        if (m > 0 and r.al[i] <= 0) or (m < 0 and r.av[i] <= 0):
            m = 0.0
        out.append(m)
    return out


checks = v.Checks('Two-phase correlations, twoPhase, 30 cells, one '
                  'evaluation of the models')


# * * * * * * * * * * * * * * * Interfacial drag * * * * * * * * * * * * * * #

def check_Re(r):
    compare(f'{r.name}: Re.liquid.vapour', r.field('Re.liquid.vapour'),
            [r.ReFF(i) for i in range(N)])


def run_SchillerNaumann(r):
    check_Re(r)
    aR = max(r.l.residualAlpha, r.vap.residualAlpha)
    Kd = r.field('Kd.liquid.vapour')
    ref, noAlpha, nFloor, nLow, nHigh, nRe = [], [], 0, 0, 0, 0
    for i in range(N):
        Re = r.ReFF(i)
        fluid = r.al[i] + r.av[i]
        ad = r.alphaD[i]/fluid
        base = fluid*0.75*schiller_naumann_Cd(Re)*r.cont.rho*r.magUr[i]/r.d
        ref.append(base*max(ad, aR))
        noAlpha.append(base)
        nFloor += ad < aR and r.magUr[i] > 0
        nRe += r.magUr[i]*r.d/r.cont.nu < RE_MIN and r.magUr[i] > 0
        nLow += RE_MIN < Re < 1000
        nHigh += Re >= 1000
    compare('SchillerNaumann: Kd (OpenFOAM form, residualAlpha)', Kd, ref)
    count('SchillerNaumann: cells with a_d < residualAlpha', nFloor)
    count('SchillerNaumann: cells with Re below its floor 10', nRe)
    count('SchillerNaumann: cells with 10 < Re < 1000', nLow)
    count('SchillerNaumann: cells with Re >= 1000', nHigh)
    differs('SchillerNaumann: Kd without a_d differs by', Kd, noAlpha)
    # Spherical area
    cut = entry(block(block(block(r.models, 'pairGeometryModels'),
                            'liquid.vapour'), 'interfacialAreaDensityModel'),
                'cutoffAlpha')
    iA = r.field('areaDensity.interface')
    refA = []
    for i in range(N):
        s = r.alphaD[i] + r.alphaC[i]
        a = r.alphaD[i]/s
        refA.append(s*6*a/r.d*(1 if a < cut else (1 - a)/(1 - cut)))
    compare('SchillerNaumann: areaDensity (spherical)', iA, refA)
    count('SchillerNaumann: cells above cutoffAlpha 0.9',
          sum(0.9 <= a < 1 for a in r.anv))
    # Heat-transfer coefficients and interfacial temperature
    pair = block(block(r.models, 'heatTransferModels'), 'liquid.vapour')
    hl = nusselt_htc(r, 'liquid', block(pair, 'liquid'))
    hv = nusselt_htc(r, 'vapour', block(pair, 'vapour'))
    rm = [r.l.kappa/r.d*(2 + 0.6*math.sqrt(r.ReFF(i))*r.l.Pr**(1/3))
          for i in range(N)]
    compare('SchillerNaumann: htc liquid (Ranz-Marshall)',
            r.field('htc.liquid.interface'), rm)
    compare('SchillerNaumann: htc vapour (Nu = 10)',
            r.field('htc.vapour.interface'), hv)
    Ti = []
    for i in range(N):
        on_l, on_v = r.anl[i] > 0, r.anv[i] > 0
        Ti.append((hl[i]*r.Tl[i] + hv[i]*r.Tv[i])/max(hl[i] + hv[i], 1e-6)
                  if on_l and on_v else (r.Tl[i] if on_l else r.Tv[i]))
    compare('SchillerNaumann: T.interface (zero net flux)',
            r.field('T.interface'), Ti)
    print('\nSchillerNaumann (vapour bubbles of 1 mm in water)\n')
    table(r, ['|U_r|', 'Re', 'Kd', 'rel.diff', 'a_i', 'H_l', 'T_i'],
          [(r.magUr[i], r.ReFF(i), Kd[i], rel_errors([Kd[i]], [ref[i]])[0],
            iA[i], hl[i], Ti[i]) for i in range(N)])


def profile_slip(r, i, maxPs):
    """P_s of the code and its value before the limits."""
    C0 = 1.2 - 0.2*math.sqrt(r.vap.rho/r.l.rho)
    a = r.anv[i]
    slip2 = ((1 - C0*a)*r.magUv[i]/max(1 - a, SMALL) - C0*r.magUl[i])**2
    Ur2 = r.magUr[i]**2
    raw = slip2/Ur2 if Ur2 > 0 else math.inf
    Ps = maxPs if slip2 >= maxPs*Ur2 else max(slip2/Ur2, 0.05)
    return Ps, raw


def run_Bestion(r):
    check_Re(r)
    maxPs = entry(block(block(r.models, 'dragModels'), 'liquid.vapour'),
                  'maxProfileSlip', 20.0)
    Kd = r.field('Kd.liquid.vapour')
    ref, cap, rhoC, low, mid, high, rows = [], [], [], 0, 0, 0, []
    for i in range(N):
        a = r.anv[i]
        Ps, raw = profile_slip(r, i, maxPs)
        base = ((1 - r.alphas[i])*a*(1 - a)**3*r.vap.rho*r.magUr[i]
                / (0.188**2*r.Dh[i]))
        ref.append(base*Ps)
        cap.append(base*min(raw, 0.05))
        rhoC.append(base*Ps*r.l.rho/r.vap.rho)
        if 0 < a < 1 and r.magUr[i] > 0:
            low += raw < 0.05
            mid += 0.05 <= raw <= maxPs
            high += raw > maxPs
        rows.append((r.magUl[i], r.magUv[i], raw, Ps, Kd[i],
                     rel_errors([Kd[i]], [ref[i]])[0]))
    compare('Bestion: Kd (TRACE 4-15, 4-17, 4-31, 4-32)', Kd, ref)
    count('Bestion: cells with P_s below 0.05', low)
    count('Bestion: cells with 0.05 <= P_s <= maxProfileSlip', mid)
    count('Bestion: cells with P_s above maxProfileSlip', high)
    differs('Bestion: Kd with P_s limited above at 0.05 differs by', Kd, cap)
    differs('Bestion: Kd with rho_l for rho_v differs by', Kd, rhoC)
    print(f'\nBestion (maxProfileSlip {maxPs:g})\n')
    table(r, ['|U_l|', '|U_v|', 'P_s formula', 'P_s', 'Kd', 'rel.diff'], rows)


def run_BestionTRACE(r):
    check_Re(r)
    ref = [(1 - r.alphas[i])*r.anv[i]*(1 - r.anv[i])**3*r.vap.rho
           * r.magUr[i]/(0.188**2*r.Dh[i]) for i in range(N)]
    compare('BestionTRACE: Kd (TRACE 4-15, P_s = 1)',
            r.field('Kd.liquid.vapour'), ref)


def run_Wallis(r):
    check_Re(r)
    Kd = r.field('Kd.liquid.vapour')

    def K(i, D, rho):
        s = math.sqrt(r.anv[i])
        return (1 - r.alphas[i])*0.01*s*(1 + 150*(1 - s))*rho*r.magUr[i]/D
    same = [i for i in range(N) if r.Dh[i] == r.d]
    other = [i for i in range(N) if r.Dh[i] != r.d]
    compare(f'Wallis: Kd, published form (zones with Dh = d, {len(same)})',
            Kd, [K(i, r.Dh[i], r.vap.rho) for i in range(N)], same)
    compare(f'Wallis: Kd, with d for Dh (other zones, {len(other)})',
            Kd, [K(i, r.d, r.cont.rho) for i in range(N)], other)
    differs('Wallis: Kd with rho_l for rho_v differs by', Kd,
            [K(i, r.d, r.l.rho) for i in range(N)])
    differs('Wallis: Kd with Dh for d differs by', Kd,
            [K(i, r.Dh[i], r.vap.rho) for i in range(N)], other)


def run_Autruffe(r):
    check_Re(r)
    Kd = r.field('Kd.liquid.vapour')
    ref, rhoC, nFloor = [], [], 0
    for i in range(N):
        b = (1 - r.anv[i])*(1 + 75*(1 - r.anv[i]))
        base = (1 - r.alphas[i])*4.31/(2*r.Dh[i])*r.magUr[i]
        ref.append(base*r.vap.rho*max(b**0.95, 0.005))
        rhoC.append(base*r.l.rho*max(b**0.95, 0.005))
        nFloor += b**0.95 < 0.005 and r.magUr[i] > 0
    compare('Autruffe: Kd (Wilson-Kazimi 5-33)', Kd, ref)
    count('Autruffe: cells at the lower limit 0.005', nFloor)
    differs('Autruffe: Kd with rho_c for rho_v differs by', Kd, rhoC)


# * * * * * * * * * * * * * * * * * NoKazimi  * * * * * * * * * * * * * * * * #

def run_NoKazimi(r):
    check_Re(r)
    A = pin_lattice_A(block(block(r.models, 'dragModels'), 'liquid.vapour'))
    # Drag (Chenu 3.16 with 3.12)
    Kd = r.field('Kd.liquid.vapour')
    ref, noDryout, rhoC = [], [], []
    for i in range(N):
        a = r.anv[i]
        base = ((1 - r.alphas[i])*A*min(a, 0.99)*0.005
                * (1 + 234.3*(1 - math.sqrt(a))**1.15)*r.magUr[i]/2)
        ref.append(base*min((1 - a)/0.043, 1)*r.vap.rho)
        noDryout.append(base*r.vap.rho)
        rhoC.append(base*min((1 - a)/0.043, 1)*r.l.rho)
    compare('NoKazimi: Kd (Chenu 3.16, 3.12)', Kd, ref)
    count('NoKazimi: cells with 0.957 < a < 0.99',
          sum(0.957 < a < 0.99 for a in r.anv))
    count('NoKazimi: cells with a > 0.99 (a held at 0.99)',
          sum(0.99 < a < 1 for a in r.anv))
    differs('NoKazimi: Kd without the dryout factor (No-Kazimi) differs by',
            Kd, noDryout)
    differs('NoKazimi: Kd with rho_c for rho_v differs by', Kd, rhoC)
    # Interfacial area (No-Kazimi Table 5.4)
    iA = [A*r.av[i]*min((1 - r.anv[i])/0.043, 1) for i in range(N)]
    compare('NoKazimi: areaDensity (No-Kazimi Table 5.4)',
            r.field('areaDensity.interface'), iA)
    # Saturation temperature and latent heat
    Ti = [tsat_sodium_fit(p) for p in r.p]
    compare('NoKazimi: T.interface (Browning-Potter fit)',
            r.field('T.interface'), Ti)
    dFL = [abs(Ti[i] - tsat_sodium_FL(r.p[i])) for i in range(N)]
    inRange = [i for i in range(N) if 900 <= Ti[i] <= 1400]
    count('NoKazimi: cells with T_sat in [900, 1400] K', len(inRange))
    checks.add('NoKazimi: |T_sat - Fink-Leibowitz eq. 1| [K], 900-1400 K',
               max(dFL[i] for i in inRange), 0, 0.7)
    L = [latent_heat_FL(T) for T in Ti]
    # Heat-transfer coefficients
    M = r.l.W/1000
    kin = math.sqrt(R_GAS/(2*math.pi*M))
    printed = math.sqrt(M/(2*math.pi*R_GAS))
    hl, hPrinted, hPrCp, hRhoL, nKin, nCond, nFloor = [], [], [], [], 0, 0, 0
    for i in range(N):
        a = max(r.anl[i], 1e-9)
        G = r.al[i]*r.l.rho*r.magUl[i]
        cond = iA[i]*r.l.kappa/max(a*(1 - a), 1e-2) + 27.73*G*r.l.Cp*r.l.Pr
        kinetic = (r.vap.rho*L[i])**2/(r.p[i]*math.sqrt(Ti[i]))
        hl.append(min(cond, kin*kinetic))
        hPrinted.append(min(cond, printed*kinetic))
        hPrCp.append(min(iA[i]*r.l.kappa/max(a*(1 - a), 1e-2)
                         + 27.73*G*r.l.Cp*r.l.Cp, kin*kinetic))
        hRhoL.append(min(cond, kin*(r.l.rho*L[i])**2
                         / (r.p[i]*math.sqrt(Ti[i]))))
        nKin += kin*kinetic < cond
        nCond += cond < kin*kinetic
        nFloor += a*(1 - a) < 1e-2
    h = r.field('htc.liquid.interface')
    compare('NoKazimi: htc liquid (Chenu 3.22, Hertz-Knudsen)', h, hl)
    count('NoKazimi: cells limited by the kinetic term', nKin)
    count('NoKazimi: cells limited by the conduction term', nCond)
    count('NoKazimi: cells with a_l (1 - a_l) below 1e-2', nFloor)
    differs('NoKazimi: htc with the printed (M/(2 pi R))^0.5 differs by', h,
            hPrinted)
    differs('NoKazimi: htc with Pr = c_p differs by', h, hPrCp)
    differs('NoKazimi: htc with rho_l in the kinetic term differs by', h,
            hRhoL)
    pair = block(block(r.models, 'heatTransferModels'), 'liquid.vapour')
    hv = nusselt_htc(r, 'vapour', block(pair, 'vapour'))
    compare('NoKazimi: htc vapour (Nu = 10)', r.field('htc.vapour.interface'),
            hv)
    # Phase change
    dmdt = phase_change_dmdt(r, hl, hv, iA, Ti, L)
    compare('NoKazimi: dmdt (heat balance, Fink-Leibowitz L)',
            r.field('dmdt.liquid.vapour'), dmdt)
    # Wall: Shah
    hw = r.field('htc.liquid.structure')
    ref, sat, pc, ranges, nZero = [], [], [], [0, 0, 0], 0
    for i in range(N):
        ref.append(r.fl*shah(r.p[i], r.Tw[i] - r.Tl[i], 35e6))
        sat.append(r.fl*shah(r.p[i], r.Tw[i] - Ti[i], 35e6))
        pc.append(r.fl*shah(r.p[i], r.Tw[i] - r.Tl[i], 25.64e6))
        pR = r.p[i]/35e6
        ranges[0 if pR < 5e-4 else (2 if pR > 1.5e-3 else 1)] += 1
        nZero += r.Tw[i] <= r.Tl[i]
    compare('NoKazimi: htc wall, Shah (descriptor form)', hw, ref)
    count('Shah: cells with p_r below 5e-4', ranges[0])
    count('Shah: cells with p_r in [5e-4, 1.5e-3]', ranges[1])
    count('Shah: cells with p_r above 1.5e-3', ranges[2])
    count('Shah: cells with T_w <= T_l (h = 0)', nZero)
    differs('Shah: htc with T_w - T_sat differs by', hw, sat)
    differs('Shah: htc with p_c = 25.64 MPa differs by', hw, pc)
    print(f'\nNoKazimi (sodium; A = {A:.6g} 1/m, kinetic coefficient '
          f'{kin:.6g})\n')
    table(r, ['p', 'T_i', 'T_i - FL', 'L', 'a_i', 'H_l', 'dmdt', 'h Shah'],
          [(r.p[i], Ti[i], Ti[i] - tsat_sodium_FL(r.p[i]), L[i], iA[i],
            h[i], dmdt[i], hw[i]) for i in range(N)])


def shah(p, dT, pc):
    if dT <= 0:
        return 0.0
    pR = p/pc
    f = min(max((pR - 5e-4)/1e-3, 0), 1.0)
    C = f*6.9 + (1 - f)*13.7
    m = f*0.12 + (1 - f)*0.22
    return (C*pR**m*dT**0.7)**(1.0/(1.0 - 0.7))


# * * * * * * * * * * * * * * Friction multipliers * * * * * * * * * * * * * #

def xlm(r, i):
    """Flow qualities and Martinelli parameters as computed by FFPair."""
    l, vp = r.l, r.vap
    ml = r.al[i]*l.rho*r.magUl[i]
    mv = r.av[i]*vp.rho*r.magUv[i]
    s = max(ml + mv, 1e-69)
    xl, xv = ml/s, mv/s
    raw = None
    if xl < 1e-6:
        X1 = l.minXLM
    elif xv < 1e-6:
        X1 = l.maxXLM
    else:
        raw = (l.mu/vp.mu)**0.1*(xl/xv)**0.9*math.sqrt(vp.rho/l.rho)
        X1 = min(max(raw, l.minXLM), l.maxXLM)
    if xv < 1e-6:
        X2 = vp.minXLM
    elif xl < 1e-6:
        X2 = vp.maxXLM
    else:
        X2 = min(max((vp.mu/l.mu)**0.1*(xv/xl)**0.9*math.sqrt(l.rho/vp.rho),
                     vp.minXLM), vp.maxXLM)
    c = math.sqrt(1.0/(X1*X2))
    return xl, xv, X1*c, X2*c, X1, X2, raw


def phi2_published(model, X, al):
    """phi^2 of each model (multiplier fluid the liquid)."""
    if model.startswith('LockhartMartinelli'):
        return 1 + 20/X + 1/X**2
    if model.startswith('LottesFlinn') and model != 'LottesFlinnNguyen':
        return max(al, 1e-9)**-2
    if model == 'LottesFlinnNguyen':
        return (1 - (1 + X**0.8)**-0.378)**-2
    Xc = min(max(X, 0.07), 30)
    if model == 'KottowskiSavatteri':
        lg = math.log10(Xc)
        return (10**(0.1046*lg**2 - 0.5098*lg + 0.6252))**2
    if model == 'Kaiser88':
        lg = math.log(math.sqrt(Xc))
        return math.exp(1.48 - 1.05*lg + 0.09*lg**2)**2
    if model == 'Kaiser74':
        return (8.2*Xc**-0.55)**2
    if model == 'ChenKalish':
        lg = math.log(Xc)
        return (1/math.exp(-1.59 + 0.518*lg - 0.0867*lg**2))**2
    raise ValueError(model)


def run_multiplier(r):
    model = r.name
    mdict = block(r.models, 'twoPhaseDragMultiplierModel')
    maxPhi2 = entry(mdict, 'maxPhi2', 1000.0)
    film = entry(mdict, 'dryoutModel', 'vapourFloor') == 'filmBreakdown'
    deltaC = entry(mdict, 'criticalFilmThickness', 25e-6)
    switch = 0.999 if model == 'LottesFlinnNguyen' else 0.9999
    fs = block(block(r.models, 'dragModels'), 'liquid.structure')
    coeff = entry(block(fs, ':'.join(f'z{i:02d}' for i in range(N))),
                  'coeff')
    expo = entry(block(fs, ':'.join(f'z{i:02d}' for i in range(N))), 'exp')
    Rel, Rev, Xq, XL, XV, XLnoRescale = [], [], [], [], [], []
    tot, oth, Kl, Kv = [], [], [], []
    n1, nCap, nClip, nFloorOn, nFloorOff, nWet, nDry = 0, 0, 0, 0, 0, 0, 0
    for i in range(N):
        Dh, s = r.Dh[i], r.alphas[i]
        Re_l = max(r.anl[i]*r.magUl[i]*Dh/r.l.nu, RE_MIN)
        Re_v = max(r.anv[i]*r.magUv[i]*Dh/r.vap.nu, RE_MIN)
        Rel.append(Re_l)
        Rev.append(Re_v)
        # Drag of each fluid alone, with the diameter of the fluid (d where
        # it is the dispersed one)
        Dhl = r.l.d if r.dispersed == 'liquid' else Dh
        Dhv = r.vap.d if r.dispersed == 'vapour' else Dh
        Ks_l = 0.5/Dhl*(1 - s)*r.l.rho*r.magUl[i]*coeff*Re_l**expo
        Ks_v = 0.5/Dhv*(1 - s)*r.vap.rho*r.magUv[i]*coeff*Re_v**expo
        xl, xv, X1, X2, X1c, X2c, raw = xlm(r, i)
        Xq.append((xl, xv))
        XL.append(X1)
        XV.append(X2)
        XLnoRescale.append(X1c)
        nClip += raw is not None and (raw < r.l.minXLM or raw > r.l.maxXLM)
        if r.anl[i] > switch:
            phi2 = 1.0
            n1 += 1
        else:
            phi2 = phi2_published(model, X1, r.anl[i])
            nCap += phi2 > maxPhi2
        twoPhase = min(maxPhi2, phi2)*Ks_l*max(r.anl[i], 1e-9)**2*r.magUl[i]
        oKdWall = Ks_v*Dhv/Dh
        if film:
            w = min(r.anl[i]*Dh/(4*deltaC), 1.0)
            KT, KO = w*twoPhase, (1 - w)*oKdWall*r.magUv[i]
            nWet += w == 1
            nDry += w < 1
        else:
            alone = oKdWall*r.anv[i]**2*r.magUv[i]
            KT = twoPhase
            KO = (1 - twoPhase/alone)*alone if alone > twoPhase else 0.0
            nFloorOn += alone > twoPhase
            nFloorOff += alone <= twoPhase and twoPhase > 0
        tot.append(KT)
        oth.append(KO)
        Kl.append(r.fl*KT/max(r.magUl[i], 1e-9))
        Kv.append(((1 - r.fl)*KT + KO)/max(r.magUv[i], 1e-9))
    compare(f'{model}: Re.liquid.structure', r.field('Re.liquid.structure'),
            Rel)
    compare(f'{model}: Re.vapour.structure', r.field('Re.vapour.structure'),
            Rev)
    compare(f'{model}: flowQuality.liquid', r.field('flowQuality.liquid'),
            [x[0] for x in Xq])
    compare(f'{model}: flowQuality.vapour', r.field('flowQuality.vapour'),
            [x[1] for x in Xq])
    xlw = r.field('XLM.liquid')
    compare(f'{model}: XLM.liquid (X_tt, limits, rescaling)', xlw, XL)
    compare(f'{model}: XLM.vapour', r.field('XLM.vapour'), XV)
    compare_tensor(f'{model}: KdTotU', r.field('KdTotU'), tot)
    compare_tensor(f'{model}: KdOtherU', r.field('KdOtherU'), oth)
    compare_tensor(f'{model}: Kd.liquid.structure',
                   r.field('Kd.liquid.structure'), Kl)
    compare_tensor(f'{model}: Kd.vapour.structure',
                   r.field('Kd.vapour.structure'), Kv)
    count(f'{model}: cells above the one-phase switch {switch:g}', n1)
    if film:
        count(f'{model}: cells with wetted fraction 1', nWet)
        count(f'{model}: cells with wetted fraction below 1', nDry)
    else:
        count(f'{model}: cells where the vapour floor acts', nFloorOn)
        count(f'{model}: cells where it does not', nFloorOff)
    if model.startswith(('LockhartMartinelli', 'LottesFlinn')) \
            and model != 'LottesFlinnNguyen':
        count(f'{model}: cells with phi^2 above maxPhi2', nCap)
    if model in ('LockhartMartinelli',):
        count('XLM: cells with X_tt outside [minXLM, maxXLM] of the liquid',
              nClip)
        differs('XLM.liquid without the rescaling differs by', xlw,
                XLnoRescale)
    if model in ('KottowskiSavatteri', 'Kaiser74', 'Kaiser88', 'ChenKalish'):
        two = [i for i in range(N) if r.anl[i] <= switch]
        count(f'{model}: cells with X below 0.07',
              sum(XL[i] < 0.07 for i in two))
        count(f'{model}: cells with X in [0.07, 30]',
              sum(0.07 <= XL[i] <= 30 for i in two))
        count(f'{model}: cells with X above 30',
              sum(XL[i] > 30 for i in two))
    print(f'\n{model} ({"filmBreakdown" if film else "vapourFloor"}, '
          f'contact partition of the liquid {r.fl:g})\n')
    table(r, ['X_l', 'phi^2', 'K_tot U', 'K_o U', 'Kd_l', 'Kd_v'],
          [(XL[i], 1.0 if r.anl[i] > switch
            else min(maxPhi2, phi2_published(model, XL[i], r.anl[i])),
            tot[i], oth[i], Kl[i], Kv[i]) for i in range(N)])


# * * * * * * * * * * * * * * * * * Gorenflo  * * * * * * * * * * * * * * * * #

def gorenflo(p, dT, Rp):
    if dT <= 0:
        return 0.0
    pR = p/2.209e7
    F = 1.73*pR**0.27 + (6.1 + 0.68/(1 - pR))*pR**2
    n = 0.9 - 0.3*pR**0.15
    return (5600*(Rp/4e-7)**0.133*F*(dT/20000)**n)**(1/(1 - n))


def run_Gorenflo(r):
    Ti = [tsat_water(p) for p in r.p]
    compare('Gorenflo: T.interface (TRACE 11-4 to 11-21)',
            r.field('T.interface'), Ti)
    for lo, hi, name in ((0, 610.8, 'p below 610.8 Pa'),
                         (610.8, 90.56466e3, 'p in [610.8 Pa, 90.56 kPa]'),
                         (90.56466e3, 13.969971285053e6,
                          'p in [90.56 kPa, 13.97 MPa]'),
                         (13.969971285053e6, 22.12e6,
                          'p in [13.97, 22.12 MPa]'),
                         (22.12e6, math.inf, 'p above 22.12 MPa')):
        count(f'waterTRACE: cells with {name}',
              sum(lo <= p < hi for p in r.p))
    text = block(block(r.models, 'heatTransferModels'), 'liquid.structure')
    key = re.search(r'"([z0-9:]+)"', text).group(1)
    zones = [int(z[1:]) for z in key.split(':')]
    Rp = entry(block(text, key), 'absoluteSurfaceRoughness')
    hw = r.field('htc.liquid.structure')
    ref = [r.fl*gorenflo(r.p[i], r.Tw[i] - Ti[i], Rp) if i in zones else 0.0
           for i in range(N)]
    alt = [r.fl*gorenflo(r.p[i], r.Tw[i] - r.Tl[i], Rp) if i in zones
           else 0.0 for i in range(N)]
    compare('Gorenflo: htc wall (TRACE 6-68, 6-69, 6-74)', hw, ref)
    count('Gorenflo: cells with T_w > T_sat',
          sum(r.Tw[i] > Ti[i] for i in zones))
    count('Gorenflo: cells with T_w <= T_sat (h = 0)',
          sum(r.Tw[i] <= Ti[i] for i in zones))
    differs('Gorenflo: htc with T_w - T_l differs by', hw, alt)
    # Phase change with the constant latent heat
    pair = block(block(r.models, 'heatTransferModels'), 'liquid.vapour')
    hl = nusselt_htc(r, 'liquid', block(pair, 'liquid'))
    hv = nusselt_htc(r, 'vapour', block(pair, 'vapour'))
    compare('Gorenflo: htc liquid (Nu = 10)', r.field('htc.liquid.interface'),
            hl)
    compare('Gorenflo: htc vapour (Nu = 2)', r.field('htc.vapour.interface'),
            hv)
    iA = r.field('areaDensity.interface')
    Lc = entry(block(block(r.models, 'phaseChangeModel'), 'latentHeatModel'),
               'value')
    dmdt = phase_change_dmdt(r, hl, hv, iA, Ti, [Lc]*N)
    compare('Gorenflo: dmdt (heat balance, L constant)',
            r.field('dmdt.liquid.vapour'), dmdt)
    print('\nGorenflo (water, TRACE saturation temperature)\n')
    table(r, ['p', 'T_sat', 'T_w - T_sat', 'h wall', 'dmdt'],
          [(r.p[i], Ti[i], r.Tw[i] - Ti[i], hw[i], dmdt[i])
           for i in range(N)])


# * * * * * * * * * * * * * * * * * * Main * * * * * * * * * * * * * * * * * #

for name in sys.argv[1:] or RUNS:
    run = Run(name)
    check_inputs(run)
    if name in MULTIPLIERS:
        run_multiplier(run)
    else:
        globals()[f'run_{name}'](run)

sys.exit(checks.report())
