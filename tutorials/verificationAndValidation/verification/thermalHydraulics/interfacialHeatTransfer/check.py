"""
Checks of the interfacialHeatTransfer case (run by Allrun).

Usage: python3 check.py (the runs run/oneIteration, run/dt0.1, run/dt0.05
and run/dt0.025)

Model, from twoPhase as coded (guide, thermalHydraulics/formulationTwoPhase,
energy; FFPair::correct and EEqns_2p.H): without phase change, at the start
of each outer iteration FFPair computes the interfacial temperature from the
temperatures of the previous iteration,
    T_i = (H_1 T_1 + H_2 T_2)/(H_1 + H_2),
and adds to the energy equation of fluid k the heat a_i H_k (T_i - T_k),
linearised in h_k, which with constant c_p is a_i H_k (T_i - T_k,new). With
uniform fields, fluids at rest, no structure, no pressure work, no
continuity-error term and the stabilisation of a vanishing fluid inactive
(thresholds 0), each cell is the 0-D model, C_k = alpha_k rho_k c_p,k:
    C_k (T_k,new - T_k,old)/dt = a_i H_k (T_i - T_k,new).
References, computed from the inputs of the runs:
- one outer iteration per time step (run/oneIteration): T_i from the
  temperatures of the previous time step, so that
      T_k,new = (C_k/dt T_k,old + a_i H_k T_i,old)/(C_k/dt + a_i H_k),
  which the code computes to round-off: tolerance 1e-12 of |T_1,0 - T_2,0|
  = 200 K (2e-10 K; the first run gave 1.1e-14 of it, 2.1e-12 K, after 20
  steps). The written T.interface of each time step is the weighted mean of
  the written temperatures of the previous time step: same tolerance (first
  run: equal to the last digit written). This run does not conserve
  C_1 T_1 + C_2 T_2, since T_i lags by one time step: the drift, -4.9e-3 of
  the energy exchanged to equilibrium at 2 s, is printed;
- converged outer iterations (run/dt*): T_i is the weighted mean of the new
  temperatures, so that
      C_1 T_1 + C_2 T_2 is constant, and
      (dT_new - dT_old)/dt = -k dT_new, dT = T_2 - T_1,
      k = a_i H_1 H_2/(H_1 + H_2) (1/C_1 + 1/C_2) = 0.4861 1/s,
  i.e. dT_n = dT_0 (1 + k dt)^-n (implicit Euler). The error of T_i falls by
  a factor of a_i H_k dt/(C_k + a_i H_k dt), weighted, 0.041 per outer
  iteration with dt = 0.1 s (0.021 and 0.010 with 0.05 and 0.025 s), so that
  20 iterations converge to round-off. Tolerances: 1e-10 of the energy that
  the fluids exchange to equilibrium, Q = C_1 C_2/(C_1 + C_2) |T_1,0 -
  T_2,0| = 6.9e7 J/m3, for C_1 T_1 + C_2 T_2. This sum, 1.6e9 J/m3, carries
  a round-off of about 5e-15 of Q per operation; the first runs gave 1.4e-14,
  4.2e-14 and 1.0e-13 after 20, 40 and 80 steps, so that 1e-10 leaves a
  factor of 1000 and is 5e7 times below the drift of the run with one outer
  iteration. 1e-12 of |dT_0| for dT against implicit Euler (first runs:
  5.1e-15, 1.3e-14, 3.6e-14, growing with the number of steps) and for the
  written T.interface against the weighted mean of the written temperatures
  (first runs: 1.7e-15 at most);
- exact solution dT_0 exp(-k t): the error of implicit Euler at t = 2 s,
  dT_0 [(1 + k dt)^(-t/dt) - exp(-k t)], is -1.752, -0.885 and -0.445 K
  with dt = 0.1, 0.05 and 0.025 s, observed orders 0.986 and 0.993 (the
  same from the formula above and from the runs): tolerance 0.05 on the
  order 1, as in the structureHeatUp case;
- equal temperatures in the four cells (uniform fields): their spread is
  included in the maximum differences above.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

N = 4
CONVERGED = {'dt0.1': 0.1, 'dt0.05': 0.05, 'dt0.025': 0.025}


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
    return sorted((t for t in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', t) and float(t) > 0),
                  key=float)


def field(path):
    f = v.read_field(path)
    return f if isinstance(f, list) else [f]*N


# Inputs, from the case folder
case = os.path.join(here, 'case')
const = f'{case}/constant/fluidRegion'
phase = uncommented(f'{const}/phaseProperties')
pair = block(block(phase, 'heatTransferModels'), 'liquid.vapour')
H = [entry(block(pair, k), 'value') for k in ('liquid', 'vapour')]
for k in ('liquid', 'vapour'):
    assert re.search(r'type\s+constant\s*;', block(pair, k))
area = block(block(block(phase, 'pairGeometryModels'), 'liquid.vapour'),
             'interfacialAreaDensityModel')
assert re.search(r'type\s+constant\s*;', area)
ai = entry(area, 'value')
C, T0 = [], []
for k in ('liquid', 'vapour'):
    props = f'{const}/thermophysicalProperties.{k}'
    alpha = v.read_field(f'{case}/0.orig/fluidRegion/alpha.{k}')
    C.append(alpha*v.read_scalar(props, 'rho')*v.read_scalar(props, 'Cp'))
    T0.append(v.read_field(f'{case}/0.orig/fluidRegion/T.{k}'))
Hs = H[0] + H[1]
k_rate = ai*H[0]*H[1]/Hs*(1/C[0] + 1/C[1])
dT0 = T0[1] - T0[0]
Qinf = C[0]*C[1]/(C[0] + C[1])*abs(dT0)
print(f'\nC_l = {C[0]:.6g}, C_v = {C[1]:.6g} J/(m3 K), a_i = {ai:g} m2/m3, '
      f'H_l = {H[0]:g}, H_v = {H[1]:g} W/(m2 K)')
print(f'k = {k_rate:.10g} 1/s, T_v - T_l at t = 0: {dT0:g} K, energy '
      f'exchanged to equilibrium {Qinf:.6g} J/m3')


def read_run(run):
    """Times and written fields T.liquid, T.vapour, T.interface."""
    out = []
    for t in times(run):
        d = f'{run}/{t}/fluidRegion'
        out.append((float(t), field(f'{d}/T.liquid'), field(f'{d}/T.vapour'),
                    field(f'{d}/T.interface')))
    return out


checks = v.Checks('Interfacial heat transfer without phase change, twoPhase')

# One outer iteration: the discrete map
run = 'run/oneIteration'
dt = v.read_scalar(f'{run}/system/controlDict', 'deltaT')
assert v.read_scalar(f'{run}/system/fluidRegion/fvSolution',
                     'nOuterCorrectors') == 1
T1, T2 = T0
errT = errTi = 0.0
prev1, prev2 = [T0[0]]*N, [T0[1]]*N
data = read_run(run)
for t, w1, w2, wi in data:
    Ti = (H[0]*T1 + H[1]*T2)/Hs
    T1 = (C[0]/dt*T1 + ai*H[0]*Ti)/(C[0]/dt + ai*H[0])
    T2 = (C[1]/dt*T2 + ai*H[1]*Ti)/(C[1]/dt + ai*H[1])
    errT = max([errT] + [abs(x - T1) for x in w1] + [abs(x - T2) for x in w2])
    # T.interface of this step: weighted mean of the written temperatures of
    # the previous step
    errTi = max([errTi] + [abs(x - (H[0]*a + H[1]*b)/Hs)
                           for x, a, b in zip(wi, prev1, prev2)])
    prev1, prev2 = w1, w2
drift = (C[0]*data[-1][1][0] + C[1]*data[-1][2][0]
         - C[0]*T0[0] - C[1]*T0[1])/Qinf
print(f'\n{run}: {len(data)} time steps of {dt:g} s; T_l, T_v at '
      f'{data[-1][0]:g} s: {data[-1][1][0]:.12f}, {data[-1][2][0]:.12f} K '
      f'(map {T1:.12f}, {T2:.12f})')
print(f'  drift of C_l T_l + C_v T_v (one outer iteration, T_i lagged): '
      f'{drift:.3e} of the energy exchanged to equilibrium')
checks.add('one iteration: T_l, T_v vs discrete map, max/|dT0|',
           errT/abs(dT0), 0, 1e-12)
checks.add('one iteration: T.interface vs mean of T(t-dt), max/|dT0|',
           errTi/abs(dT0), 0, 1e-12)

# Converged outer iterations
err2 = {}
print(f'\n{"run":>8} {"dt [s]":>7} {"max |dE|/Qinf":>14} '
      f'{"max dT err/|dT0|":>17} {"max Ti err/|dT0|":>17} '
      f'{"dT(2 s) [K]":>14} {"exact [K]":>14} {"error [K]":>10}')
for name, dt_ in CONVERGED.items():
    run = f'run/{name}'
    dt = v.read_scalar(f'{run}/system/controlDict', 'deltaT')
    assert abs(dt - dt_) < 1e-12*dt_
    E0 = C[0]*T0[0] + C[1]*T0[1]
    errE = errD = errTi = 0.0
    data = read_run(run)
    for n, (t, w1, w2, wi) in enumerate(data, start=1):
        assert abs(t - n*dt) < 1e-9
        ref = dT0*(1 + k_rate*dt)**(-n)
        for a, b, x in zip(w1, w2, wi):
            errE = max(errE, abs(C[0]*a + C[1]*b - E0)/Qinf)
            errD = max(errD, abs(b - a - ref)/abs(dT0))
            errTi = max(errTi, abs(x - (H[0]*a + H[1]*b)/Hs)/abs(dT0))
    t, w1, w2, _ = data[-1]
    exact = dT0*math.exp(-k_rate*t)
    err2[name] = (w2[0] - w1[0]) - exact
    print(f'{name:>8} {dt:>7g} {errE:>14.2e} {errD:>17.2e} {errTi:>17.2e} '
          f'{w2[0] - w1[0]:>14.9f} {exact:>14.9f} {err2[name]:>10.6f}')
    checks.add(f'{name}: C_l T_l + C_v T_v, max |change|/Qinf', errE, 0,
               1e-10)
    checks.add(f'{name}: T_v - T_l vs implicit Euler, max/|dT0|', errD, 0,
               1e-12)
    checks.add(f'{name}: T.interface vs weighted mean of T, max/|dT0|',
               errTi, 0, 1e-12)

names = list(CONVERGED)
for coarse, fine in zip(names, names[1:]):
    p = v.observed_order(err2[coarse], err2[fine],
                         CONVERGED[coarse]/CONVERGED[fine])
    print(f'observed order {coarse} -> {fine}: {p:.4f}')
    checks.add(f'order vs exp(-k t) at t = 2 s, {coarse} -> {fine}', p, 1.0,
               0.05)

sys.exit(checks.report())
