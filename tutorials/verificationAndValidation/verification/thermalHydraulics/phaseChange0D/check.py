"""
Checks of the phaseChange0D case (run by Allrun).

Usage: python3 check.py (the runs run/dt0.05, run/dt0.025, run/dt0.0125,
run/adjustFalse, run/swapped, run/shiftedReference and run/smallArea)

Model, from twoPhase as coded (guide, thermalHydraulics/formulationTwoPhase,
energy and phase change; phaseChangeModel.C, heatDrivenPhaseChange.C,
latentHeatModel.C). heatDriven, conductionLimited, gives the evaporation
rate (liquid to vapour)
    m = (q_l + q_v)/L_eff,  q_k = a_i H_k (T_k - T_s),
with L_eff = L + h_l(T_s) - h_l = L - c_l theta, theta = T_l - T_s, with the
adjustment (adjust true, the default), and L_eff = L without it. Where
|m| > 1e-2 kg/(m3 s) the energy equations receive the terms c_k of the
guide, applied as SuSp(c_k/h_k, h_k), and the interfacial heat transfer is
removed; elsewhere they receive the interfacial heat transfer
a_i H_k (T_s - T_k) and the mass terms only. In both cases, with the vapour
at T_s (q_v = 0) and converged outer iterations, each cell is the 0-D model,
M = alpha_l rho:
    M c_l dtheta/dt = -a_i H_l theta,   dM/dt = -m,
the vapour stays at T_s and, with the same density for both fluids,
alpha_l + alpha_v = 1. Summed over the fluids the phase-change energy is
m [h_v(T_s) - h_l - L_eff]: zero with the adjustment and references such
that h_v(T_s) - h_l(T_s) = L (as in the case), -m c_l theta per unit volume
without the adjustment (guide, formulationTwoPhase, phase change).

References, computed from the inputs of each run:
- discrete map of a converged time step (implicit Euler, the lagged terms
  equal to the new values): theta_new = M c theta/(M c + dt a_i H_l), with M
  at the start of the step, then M_new = M - dt m_new, m_new = a_i H_l
  theta_new/L_eff(theta_new). With the adjustment the two energy equations
  give M_new (L - c theta_new) = M (L - c theta) exactly, the discrete form
  of the conservation of energy;
- closed form with the adjustment: K = M (L - c theta) is constant and
  ln[theta/(L - c theta)]/L falls linearly with slope a_i H_l/(K c).
Checks, for every run: theta and alpha_l against the discrete map
(relative to theta_0 = 50 K and to the liquid fraction evaporated to
equilibrium, alpha_l,0 c theta_0/L = 0.09); |T_v - T_s| (relative to
theta_0); alpha_l + alpha_v - 1; the increment of alpha_v in each step
against dt times the written dgdt.vapour (the source of the vapour fraction
equation, -pEqnComp of the pressure equation, here m/rho); the written dmdt
against a_i H_l theta/L_eff with the written T_l. With the adjustment (runs
dt*, swapped, smallArea): the energy, the sum of alpha rho h with the
enthalpies of the inputs, constant relative to the initial superheat of the
liquid, alpha_l,0 rho c theta_0 = 1.8e8 J/m3, and alpha_l (L - c theta)
constant. Without it (adjustFalse): the change of the energy equals minus
the sum of m c theta dt over the steps (written m and T_l), 4.65 % of the
superheat after 2 s, relative to that sum. Order of convergence: theta at
2 s of dt0.05, dt0.025 and dt0.0125 against the closed form, errors 0.360,
0.181 and 0.0906 K, observed orders 0.995 and 0.997: tolerance 0.05 on the
order 1, as in the structureHeatUp case. Runs against run/dt0.05 at every
written time: swapped (vapour as fluid1, latent heat negative in the
code), shiftedReference (h_l reference raised by 1e5 J/kg: the solution
does not depend on the references), smallArea at the times divided by
4000 (the same 0-D problem with a rate 4000 times lower: the written m
falls from 0.0237 to 0.0029 kg/(m3 s), 16 steps above 1e-2 and 24 below,
so that both treatments of the phase-change energy are run). The start-up
check of the references (phaseChangeModel::checkEnergy) warns only in
shiftedReference, with |h_v(T_s) - h_l(T_s) - L|/L = 5 %.

Tolerances. The 30 outer iterations converge the lagged terms (interfacial
temperature, latent heat, coefficients c_k/h_k, and the phase change in the
phase-fraction equations, which comes from the pressure solution of the
previous outer iteration) to round-off: in the first step of run/dt0.05,
T_l reaches its last written digit after 14 iterations. The tolerances are
therefore set by round-off, from the first runs (largest value over the
runs in brackets):
- 1e-12 for theta (1.8e-14) and alpha_l (2.3e-14) against the map, dgdt
  (1.8e-15), dmdt (5.9e-14), the energy (3.2e-14), alpha_l (L - c theta)
  (3.1e-15) and the runs against dt0.05 (1.4e-13);
- 1e-11 for |T_v - T_s| (1.6e-13): h_v is 3e6 J/kg, so that a round-off of
  1e-16 in alpha_v changes h_v by 3e-9 J/kg (1.5e-12 K, 3e-14 of theta_0)
  in a step, and the change is carried to the next steps;
- 1e-14 for alpha_l + alpha_v - 1 (2.2e-16, one unit in the last place of
  1);
- 1e-11 for the energy without the adjustment, relative to the loss
  (1.3e-13): the loss, 8.4e6 J/m3, is the difference of energies of
  1.4e9 J/m3, whose round-off is 4e-14 of the loss per operation.
The first runs, without minKdFS, failed in run/smallArea only: round-off
velocities of 1e-11 m/s with steps of 200 s moved the phase fractions by
6e-8 between the cells, whose temperatures differed by up to 1e-4 K while
their averages equalled those of run/dt0.05 to 1e-13 K; minKdFS 1e8
kg/(m3 s) holds the fluids at rest.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

N = 4

# Tolerances (see the header for their reasons)
TOL = dict(
    map_theta=1e-12, map_alpha=1e-12, Tv=1e-11, alphaSum=1e-14,
    dgdt=1e-12, energy=1e-12, invariant=1e-12, dmdt=1e-12,
    drift=1e-11, same=1e-12, order=0.05,
    warning=1e-6,       # percentage printed by the code with 17 digits
)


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
    m = re.findall(r'(?:^|[\s;}])' + re.escape(key) + r'\s+([^\s;]+)\s*;',
                   ''.join(top))
    if not m and default is not None:
        return default
    if len(m) != 1:
        raise ValueError(f'{len(m)} entries {key}, expected one')
    return m[0]


def times(case):
    return sorted((t for t in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', t) and float(t) > 0),
                  key=float)


def field(path):
    f = v.read_field(path)
    return f if isinstance(f, list) else [f]*N


class Run:
    """Inputs of a run, read from its own files, and its written fields."""

    def __init__(self, name):
        self.name = name
        case = f'run/{name}'
        const = f'{case}/constant/fluidRegion'
        phase = uncommented(f'{const}/phaseProperties')
        self.fluid1 = entry(phase, 'fluid1').strip('"')
        self.pair = (self.fluid1 + '.'
                     + entry(phase, 'fluid2').strip('"'))
        props = {}
        for k in ('liquid', 'vapour'):
            p = f'{const}/thermophysicalProperties.{k}'
            props[k] = {x: v.read_scalar(p, x)
                        for x in ('rho', 'Cp', 'Tref', 'Href', 'Hf')}
        self.props = props
        models = block(phase, 'physicsModels')
        ht = block(block(models, 'heatTransferModels'), 'liquid.vapour')
        self.H = {k: float(entry(block(ht, k), 'value'))
                  for k in ('liquid', 'vapour')}
        area = block(block(block(models, 'pairGeometryModels'),
                           'liquid.vapour'), 'interfacialAreaDensityModel')
        assert entry(area, 'type') == 'constant'
        self.ai = float(entry(area, 'value'))
        pc = block(models, 'phaseChangeModel')
        assert entry(pc, 'type') == 'heatDriven'
        assert entry(pc, 'mode') == 'conductionLimited'
        lh = block(pc, 'latentHeatModel')
        assert entry(lh, 'type') == 'constant'
        self.L = float(entry(lh, 'value'))
        self.adjust = entry(lh, 'adjust', 'true') in ('true', 'yes', 'on')
        sat = block(pc, 'saturationModel')
        assert entry(sat, 'type') == 'constantTemperature'
        self.Ts = float(entry(sat, 'value'))
        self.dt = v.read_scalar(f'{case}/system/controlDict', 'deltaT')
        z = f'{case}/0.orig/fluidRegion'
        self.al0 = v.read_field(f'{z}/alpha.liquid')
        self.av0 = v.read_field(f'{z}/alpha.vapour')
        self.Tl0 = v.read_field(f'{z}/T.liquid')
        self.Tv0 = v.read_field(f'{z}/T.vapour')
        # Written fields, every time step
        self.t, self.al, self.av, self.Tl, self.Tv, self.m, self.dgdt = \
            [], [], [], [], [], [], []
        sign = 1 if self.fluid1 == 'liquid' else -1
        for t in times(case):
            d = f'{case}/{t}/fluidRegion'
            self.t.append(float(t))
            self.al.append(field(f'{d}/alpha.liquid'))
            self.av.append(field(f'{d}/alpha.vapour'))
            self.Tl.append(field(f'{d}/T.liquid'))
            self.Tv.append(field(f'{d}/T.vapour'))
            # Evaporation rate, positive from liquid to vapour
            self.m.append([sign*x for x in field(f'{d}/dmdt.{self.pair}')])
            self.dgdt.append(field(f'{d}/dgdt.vapour'))
        with open(f'{case}/log.GeN-Foam') as f:
            self.log = f.read()

    def h(self, k, T):
        p = self.props[k]
        return p['Cp']*(T - p['Tref']) + p['Href']

    def energy(self, n, i):
        """Energy per unit volume, sum of alpha rho (h + Hf), after step n
        (n = 0: initial state), cell i (Hf, the formation enthalpy, is 0
        here)."""
        if n == 0:
            al, av, Tl, Tv = self.al0, self.av0, self.Tl0, self.Tv0
        else:
            al, av = self.al[n - 1][i], self.av[n - 1][i]
            Tl, Tv = self.Tl[n - 1][i], self.Tv[n - 1][i]
        pl, pv = self.props['liquid'], self.props['vapour']
        return (al*pl['rho']*(self.h('liquid', Tl) + pl['Hf'])
                + av*pv['rho']*(self.h('vapour', Tv) + pv['Hf']))

    def discrete_map(self):
        """theta = T_l - T_s and alpha_l after each converged time step:
        implicit Euler of alpha_l rho c dtheta/dt = -a_i H theta with
        alpha_l at the start of the step, then
        alpha_l,new = alpha_l - dt m_new/rho, m_new = a_i H theta_new/L_eff,
        L_eff = L - c theta_new (adjust true) or L (adjust false)."""
        rho = self.props['liquid']['rho']
        c = self.props['liquid']['Cp']
        aH = self.ai*self.H['liquid']
        th, al, out = self.Tl0 - self.Ts, self.al0, []
        for _ in self.t:
            th = al*rho*c*th/(al*rho*c + self.dt*aH)
            m = aH*th/(self.L - c*th if self.adjust else self.L)
            al = al - self.dt*m/rho
            out.append((th, al, m))
        return out


def closed_form(r, t):
    """theta(t) of the ODE with the adjustment: K = alpha_l rho (L - c theta)
    is constant and ln(theta/(L - c theta))/L falls linearly, with slope
    a_i H/(K c)."""
    rho = r.props['liquid']['rho']
    c = r.props['liquid']['Cp']
    th0 = r.Tl0 - r.Ts
    K = r.al0*rho*(r.L - c*th0)
    R = th0/(r.L - c*th0)*math.exp(-r.ai*r.H['liquid']*r.L*t/(K*c))
    return R*r.L/(1 + c*R)


def maxdiff(rows, ref):
    return max(abs(x - y) for row, y in zip(rows, ref) for x in row)


checks = v.Checks('Phase change in a closed volume (0-D), twoPhase')
runs = {name: Run(name) for name in
        ('dt0.05', 'dt0.025', 'dt0.0125', 'adjustFalse', 'swapped',
         'shiftedReference', 'smallArea')}
base = runs['dt0.05']
rho = base.props['liquid']['rho']
c = base.props['liquid']['Cp']
th0 = base.Tl0 - base.Ts
dAl = base.al0*c*th0/base.L          # liquid fraction evaporated to T_s
E_sens = base.al0*rho*c*th0          # initial superheat of the liquid
print(f'\ntheta_0 = T_l - T_s = {th0:g} K, a_i H_l = '
      f'{base.ai*base.H["liquid"]:g} W/(m3 K), L = {base.L:g} J/kg; liquid '
      f'fraction evaporated to equilibrium {dAl:g}; superheat '
      f'{E_sens:g} J/m3')
print(f'enthalpies at T_s: h_v - h_l - L = '
      f'{base.h("vapour", base.Ts) - base.h("liquid", base.Ts) - base.L:g}'
      ' J/kg')

print(f'\n{"run":>16} {"theta map":>10} {"alpha map":>10} {"|Tv-Ts|":>10} '
      f'{"sum-1":>9} {"dgdt":>9} {"dmdt":>9} {"energy":>9} {"K":>9} '
      f'{"m min":>9} {"m max":>9}')
stats = {}
for name, r in runs.items():
    ref = r.discrete_map()
    thetas = [[x - r.Ts for x in row] for row in r.Tl]
    s = {}
    s['map_theta'] = maxdiff(thetas, [x[0] for x in ref])/th0
    s['map_alpha'] = maxdiff(r.al, [x[1] for x in ref])/dAl
    s['Tv'] = max(abs(x - r.Ts) for row in r.Tv for x in row)/th0
    s['alphaSum'] = max(abs(a + b - 1) for ra, rb in zip(r.al, r.av)
                        for a, b in zip(ra, rb))
    # Vapour volume increment of each step against dt dgdt
    prev = [r.av0]*N
    e = 0.0
    for av, g in zip(r.av, r.dgdt):
        e = max([e] + [abs(a - b - r.dt*x) for a, b, x in zip(av, prev, g)])
        prev = av
    s['dgdt'] = e/dAl
    # Written dmdt against the model with the written temperature
    e = 0.0
    cl = r.props['liquid']['Cp']
    aH = r.ai*r.H['liquid']
    for row_m, row_T in zip(r.m, r.Tl):
        for m, T in zip(row_m, row_T):
            th = T - r.Ts
            mref = aH*th/(r.L - cl*th if r.adjust else r.L)
            e = max(e, abs(m/mref - 1))
    s['dmdt'] = e
    E0 = r.energy(0, 0)
    s['energy'] = max(abs(r.energy(n, i) - E0)
                      for n in range(1, len(r.t) + 1) for i in range(N))/E_sens
    K0 = r.al0*(r.L - cl*(r.Tl0 - r.Ts))
    s['invariant'] = max(abs(a*(r.L - cl*(T - r.Ts))/K0 - 1)
                         for ra, rT in zip(r.al, r.Tl)
                         for a, T in zip(ra, rT))
    s['mmin'] = min(min(row) for row in r.m)
    s['mmax'] = max(max(row) for row in r.m)
    stats[name] = s
    print(f'{name:>16} {s["map_theta"]:>10.2e} {s["map_alpha"]:>10.2e} '
          f'{s["Tv"]:>10.2e} {s["alphaSum"]:>9.1e} {s["dgdt"]:>9.1e} '
          f'{s["dmdt"]:>9.1e} {s["energy"]:>9.1e} {s["invariant"]:>9.1e} '
          f'{s["mmin"]:>9.3g} {s["mmax"]:>9.3g}')

# Checks common to every run
for name, s in stats.items():
    checks.add(f'{name}: theta vs discrete map, max/theta_0', s['map_theta'],
               0, TOL['map_theta'])
    checks.add(f'{name}: alpha_l vs discrete map, max/d alpha_eq',
               s['map_alpha'], 0, TOL['map_alpha'])
    checks.add(f'{name}: |T_v - T_s|, max/theta_0', s['Tv'], 0, TOL['Tv'])
    checks.add(f'{name}: alpha_l + alpha_v - 1, max', s['alphaSum'], 0,
               TOL['alphaSum'])
    checks.add(f'{name}: d alpha_v - dt dgdt_v, max/d alpha_eq', s['dgdt'],
               0, TOL['dgdt'])
    checks.add(f'{name}: dmdt vs a_i H theta/L_eff, max rel.diff', s['dmdt'],
               0, TOL['dmdt'])

# Energy conservation with the adjustment (references consistent)
for name in ('dt0.05', 'dt0.025', 'dt0.0125', 'swapped', 'smallArea'):
    checks.add(f'{name}: energy sum alpha rho h, max change/superheat',
               stats[name]['energy'], 0, TOL['energy'])
    checks.add(f'{name}: alpha_l (L - c theta), max rel. change',
               stats[name]['invariant'], 0, TOL['invariant'])

# Without the adjustment: energy lost, sum of m c theta dt
r = runs['adjustFalse']
E0 = r.energy(0, 0)
lost, e = 0.0, 0.0
for n in range(1, len(r.t) + 1):
    lost += (r.dt*r.m[n - 1][0]*r.props['liquid']['Cp']
             *(r.Tl[n - 1][0] - r.Ts))
    e = max(e, abs(r.energy(n, 0) - E0 + lost))
print(f'\nadjustFalse: energy at {r.t[-1]:g} s minus initial '
      f'{r.energy(len(r.t), 0) - E0:.10g} J/m3, minus sum of m c theta dt '
      f'{-lost:.10g} J/m3 ({lost/E_sens:.4f} of the superheat); change of '
      f'alpha_l (L - c theta) {stats["adjustFalse"]["invariant"]:.3e}')
checks.add('adjustFalse: energy change + sum m c theta dt, max/loss', e/lost,
           0, TOL['drift'])

# Order of convergence against the closed form
names = ['dt0.05', 'dt0.025', 'dt0.0125']
err = {}
for name in names:
    r = runs[name]
    err[name] = (r.Tl[-1][0] - r.Ts) - closed_form(r, r.t[-1])
    print(f'{name}: theta({r.t[-1]:g} s) = {r.Tl[-1][0] - r.Ts:.10f} K, '
          f'closed form {closed_form(r, r.t[-1]):.10f} K, error '
          f'{err[name]:.6e} K')
for coarse, fine in zip(names, names[1:]):
    p = v.observed_order(err[coarse], err[fine],
                         runs[coarse].dt/runs[fine].dt)
    checks.add(f'order vs closed form at 2 s, {coarse} -> {fine}', p, 1.0,
               TOL['order'])


# Runs that must give the fields of the base run
def same(a, b, scale_t=1.0):
    assert len(a.t) == len(b.t)
    assert all(abs(x*scale_t - y) < 1e-9*y for x, y in zip(a.t, b.t))
    eT = max(maxdiff(a.Tl, [row[0] for row in b.Tl]),
             maxdiff(a.Tv, [row[0] for row in b.Tv]))/th0
    eA = max(maxdiff(a.al, [row[0] for row in b.al]),
             maxdiff(a.av, [row[0] for row in b.av]))/dAl
    return eT, eA


for name, what in (('swapped', 'vapour as fluid1'),
                   ('shiftedReference', 'h_l reference + 1e5 J/kg')):
    eT, eA = same(runs[name], base)
    checks.add(f'{name} ({what}): T vs dt0.05, max/theta_0', eT, 0,
               TOL['same'])
    checks.add(f'{name}: alpha vs dt0.05, max/d alpha_eq', eA, 0,
               TOL['same'])
r = runs['smallArea']
scale = base.ai/r.ai
eT, eA = same(r, base, 1/scale)
checks.add(f'smallArea (a_i/{scale:g}, t*{scale:g}): T vs dt0.05, '
           'max/theta_0', eT, 0, TOL['same'])
checks.add('smallArea: alpha vs dt0.05, max/d alpha_eq', eA, 0, TOL['same'])
n_above = sum(1 for row in r.m if row[0] > 1e-2)
n_below = sum(1 for row in r.m if row[0] < 1e-2)
print(f'smallArea: dmdt from {stats["smallArea"]["mmax"]:.4g} to '
      f'{stats["smallArea"]["mmin"]:.4g} kg/(m3 s); {n_above} steps above '
      f'1e-2, {n_below} below')
checks.add_minimum('smallArea: time steps with dmdt > 1e-2', n_above, 1)
checks.add_minimum('smallArea: time steps with dmdt < 1e-2', n_below, 1)

# Start-up check of the references (phaseChangeModel::checkEnergy)
pat = r'differ by up to (\S+) % from the latent heat'
for name, r in runs.items():
    found = re.findall(pat, r.log)
    dh = (r.h('vapour', r.Ts) + r.props['vapour']['Hf']
          - r.h('liquid', r.Ts) - r.props['liquid']['Hf'])
    expected = 100*abs(dh/r.L - 1)
    if expected > 2:
        ok = len(found) == 1
        checks.add(f'{name}: warning on the references, % printed',
                   float(found[0]) if ok else -1, expected,
                   TOL['warning']*expected)
    else:
        checks.add(f'{name}: no warning on the references (number found)',
                   len(found), 0, 0)

sys.exit(checks.report())
