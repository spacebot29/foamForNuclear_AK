"""
Checks of the lumpedStructure case (run by Allrun).

Usage: python3 check.py (the runs run/oneNode_dt0.1, run/oneNode_dt0.05,
run/oneNode_dt0.025, run/oneNodeSteady, run/threeNodesSteady, run/threeNodes
and run/threeNodesOuter3)

Model, from powerModels/lumpedNuclearStructure as coded
(lumpedNuclearStructure.C, updateLocalTemperatureProfile), with kappaMatrix
0: in each cell of its zone, after each energy solve, the temperatures T_i
of the N nodes are advanced by one implicit-Euler step of, per unit volume
of structure,
    C_i dT_i/dt = q f_i + H_i (T_i-1 - T_i) - H_i+1 (T_i - T_i+1),
with C_i = volumeFractions_i rhoCp_i, f_i the powerFractions,
q = Q x fractionOfPowerFromNeutronics/alpha (Q the cellPowerDensity, per
unit cell volume, alpha the structure volume fraction), H_i the
heatConductances (H_0 and H_N at the ends), no H_0 term in the equation of
node 0 (zero gradient) and, for the last node, the term
G (T_N-1 - T*) in place of the exchange with a node N, where
    G = H_N H_c/(H_N + H_c),   H_c = H a/alpha,
H the heat-transfer coefficient (here type constant), a the volumetricArea
and T* the fluid temperature before the energy solve. After the solve the
model sets
    Tmax = T_0 + q f_0/H_0,   Tsurface = (H_N T_N-1 + H_c T*)/(H_N + H_c),
gives Tsurface to the fluid (heatFlux.structure = H (Tsurface - T*)) and
T_nodeFuel, T_nodeClad to the neutronics fields T.fuelAvForNeutronics and
T.cladAvForNeutronics, and prints Q x fractionOfPowerFromNeutronics x
sum_i f_i x V summed over its cells. The fluid enthalpy is held by the
fvOptions constraint at the value of T_f = 500 K (hConst,
T_std = 298.15 K), so that T* = T_f in every outer iteration and every
cell is the same lumped model.
References, fixed before the runs:
- one node (q = 4e8 W/m3 of structure, H_c = 4e6, G = 2e6 W/(m3 K),
  C = 2e6 J/(m3 K)): tau = C/G = 1 s, T_ss = T_f + q f_0/G = 700 K;
  implicit Euler with time step dt, after n steps:
      T^n = T_ss + (T^0 - T_ss) (1 + dt/tau)^-n,
  which the code computes to round-off: tolerance 1e-12 of T_ss - T^0
  (2e-10 K; the round-off of 80 updates near 700 K is below 1e-12 K), the
  same for Tmax and Tsurface computed from this T^n with the formulas
  above;
- exact solution T_ss + (T^0 - T_ss) exp(-t/tau): at t = tau the error of
  implicit Euler is -3.533, -1.802 and -0.910 K with dt = 0.1, 0.05 and
  0.025 s, observed orders 0.971 and 0.985 (from the formula above):
  tolerance 0.05 on the order 1;
- steady state of one node (run/oneNodeSteady, 40 steps of 5 tau, so that
  the transient left is 200 x 6^-40 K): T = 700 K, Tsurface = 600 K,
  Tmax = 750 K, tolerance 1e-10 K (round-off of values near 700 K, about
  1e-13 K); change of T between 150 and 200 s below 1e-10 K;
- steady state of three nodes (q = 3e8 W/m3 of structure, G = 3e6
  W/(m3 K), slowest time constant 1.80 s, run/threeNodesSteady, 40 steps of
  5 s): the closed form of the conductances in series with the power of
  each node entering at its node,
      T_N-1 = T_f + q sum_j f_j/G,
      T_i-1 = T_i + q sum_{j<i} f_j/H_i,
      Tmax = T_0 + q f_0/H_0,   Tsurface = T_f + q sum_j f_j/H_c,
  that is 715, 645, 600, 757 and 575 K, tolerance 1e-10 K; heat flux to the
  fluid Q x fractionOfPowerFromNeutronics x sum_j f_j/a = 4.5e5 W/m2,
  relative tolerance 1e-10; T.fuelAvForNeutronics = T_0 and
  T.cladAvForNeutronics = T_1 (nodeFuel 0, nodeClad 1), tolerance 1e-12 K;
- energy balance of each time step of run/threeNodes, per unit cell volume:
      alpha sum_i C_i (T_i^n - T_i^n-1)
          = dt (Q x fractionOfPowerFromNeutronics x sum_i f_i - a q_w^n),
  with T_i the written node temperatures (T.lumpedNuclearStructure) and
  q_w the written heatFlux.structure: relative tolerance 1e-10 of the
  energy produced in a step (round-off about 1e-14). The balance holds
  only if the node equations, Tsurface and the heat flux given to the
  fluid use the same conductances, heat capacities and power. The fluid
  energy equation of a step uses the surface temperature of the previous
  structure update (the structure is updated after the energy solve), as
  for every power model; with the fluid held fixed this does not enter;
- node temperatures of run/threeNodes against the implicit-Euler solution
  of the three-node system, solved here step by step from T^0 = T0:
  tolerance 1e-12 of the steady rise of node 0 (2.15e-10 K); written
  Tsurface and Tmax against the formulas above from the written node
  temperatures, tolerance 1e-10 K;
- run/threeNodesOuter3 (three outer iterations per time step): the node
  temperatures are updated from those of the start of the time step in
  every outer iteration, with the same fluid temperature, so that they
  equal those of run/threeNodes: tolerance 1e-12 of the steady rise of
  node 0;
- fluid temperature T_f in every cell, tolerance 1e-10 K;
- power printed by the model at each call, Q x fractionOfPowerFromNeutronics
  x sum_i f_i x V (2.4e6 W for one node, 1.8e6 W for three nodes),
  relative tolerance 1e-12.
Matrix diffusion (kappaMatrix) is not tested: a decision on its
formulation is pending.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

T_STD = 298.15      # OpenFOAM's standard temperature, origin of hConst
V = 0.1*0.1*1.0     # volume of the channel (blockMeshDict)
NCELLS = 4

oneNodeRuns = {'oneNode_dt0.1': 0.1, 'oneNode_dt0.05': 0.05,
               'oneNode_dt0.025': 0.025}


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
    """Text with the content of the sub-dictionaries blanked."""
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


def list_entry(text, key):
    """List entry 'key (v1 ... vn);' of the top level of a dictionary text."""
    m = re.findall(r'(?:^|[\s;}])' + re.escape(key) + r'\s*\(([^()]*)\)\s*;',
                   top_level(text))
    if len(m) != 1:
        raise ValueError(f'{len(m)} entries {key}, expected one')
    return [float(x) for x in m[0].split()]


def times(case):
    return sorted((d for d in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
                  key=float)


def cells(value, n=NCELLS):
    """A field read by read_field as a list of n values."""
    return [value]*n if isinstance(value, float) else list(value)


def nodes(path):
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


def powers(log):
    """Every power printed by the model in a solver log."""
    with open(log) as f:
        return [float(x) for x in re.findall(
            r'Total power in lumpedNuclearStructure = (\S+) W', f.read())]


def solve(A, b):
    """Solution of A x = b by Gaussian elimination with partial pivoting."""
    n = len(b)
    M = [row[:] + [bi] for row, bi in zip(A, b)]
    for k in range(n):
        p = max(range(k, n), key=lambda r: abs(M[r][k]))
        M[k], M[p] = M[p], M[k]
        for r in range(k + 1, n):
            f = M[r][k]/M[k][k]
            for c in range(k, n + 1):
                M[r][c] -= f*M[k][c]
    x = [0.0]*n
    for k in reversed(range(n)):
        x[k] = (M[k][n] - sum(M[k][c]*x[c] for c in range(k + 1, n)))/M[k][k]
    return x


def inputs(case):
    phase = uncommented(f'{case}/constant/fluidRegion/phaseProperties')
    heater = block(block(phase, 'structureProperties'), 'heater')
    power = block(heater, 'powerModel')
    assert re.search(r'type\s+lumpedNuclearStructure\s*;', power)
    assert entry(power, 'kappaMatrix', 0.0) == 0
    htc = block(block(phase, 'heatTransferModels'), 'heater')
    assert re.search(r'type\s+constant\s*;', htc)
    p = dict(alpha=entry(heater, 'volumeFraction'),
             a=entry(power, 'volumetricArea'),
             Q=entry(power, 'cellPowerDensity'),
             fN=entry(power, 'fractionOfPowerFromNeutronics', 1.0),
             N=round(entry(power, 'nodesNumber')),
             nodeFuel=round(entry(power, 'nodeFuel')),
             nodeClad=round(entry(power, 'nodeClad')),
             Hs=list_entry(power, 'heatConductances'),
             rhoCp=list_entry(power, 'rhoCp'),
             vf=list_entry(power, 'volumeFractions'),
             f=list_entry(power, 'powerFractions'),
             T0=entry(power, 'T0'),
             H=entry(htc, 'value'),
             dt=v.read_scalar(f'{case}/system/controlDict', 'deltaT'))
    cp = v.read_scalar(f'{case}/constant/fluidRegion/thermophysicalProperties',
                       'Cp')
    p['Tf'] = T_STD + v.read_scalar(f'{case}/system/fluidRegion/fvOptions',
                                    'h')/cp
    N = p['N']
    assert len(p['Hs']) == N + 1 and len(p['rhoCp']) == N
    assert len(p['vf']) == N and len(p['f']) == N
    # Power per unit volume of structure, coolant conductance per unit
    # volume of structure, conductance from the last node to the fluid
    p['q'] = p['Q']*p['fN']/p['alpha']
    p['Hc'] = p['H']*p['a']/p['alpha']
    p['G'] = p['Hs'][N]*p['Hc']/(p['Hs'][N] + p['Hc'])
    p['C'] = [x*y for x, y in zip(p['vf'], p['rhoCp'])]
    p['power'] = p['Q']*p['fN']*sum(p['f'])*V
    return p


def tsurface(p, Tlast):
    N = p['N']
    return (p['Hs'][N]*Tlast + p['Hc']*p['Tf'])/(p['Hs'][N] + p['Hc'])


def tmax(p, T0):
    return T0 + p['q']*p['f'][0]/p['Hs'][0]


def euler_step(p, Told):
    """One implicit-Euler step of the node equations, as coded."""
    N, Hs, dt = p['N'], p['Hs'], p['dt']
    A = [[0.0]*N for _ in range(N)]
    b = [p['C'][i]/dt*Told[i] + p['q']*p['f'][i] for i in range(N)]
    for i in range(N):
        A[i][i] = p['C'][i]/dt
        if i > 0:
            A[i][i] += Hs[i]
            A[i][i - 1] = -Hs[i]
        if i < N - 1:
            A[i][i] += Hs[i + 1]
            A[i][i + 1] = -Hs[i + 1]
    A[N - 1][N - 1] += p['G']
    b[N - 1] += p['G']*p['Tf']
    return solve(A, b)


def steady_closed_form(p):
    """Node temperatures of the conductance network at steady state."""
    N, Hs, q, f = p['N'], p['Hs'], p['q'], p['f']
    T = [0.0]*N
    T[N - 1] = p['Tf'] + q*sum(f)/p['G']
    for i in range(N - 1, 0, -1):
        T[i - 1] = T[i] + q*sum(f[:i])/Hs[i]
    return T


def field(case, t, name):
    return cells(v.read_field(f'{case}/{t}/fluidRegion/{name}'))


def common_checks(name, case, p):
    """Fluid temperature and printed power of a run."""
    errTf = max(max(abs(x - p['Tf']) for x in field(case, t, 'T'))
                for t in times(case))
    checks.add(f'{name}: fluid temperature - T_f [K], max', errTf, 0, 1e-10)
    printed = powers(f'{case}/log.GeN-Foam')
    assert printed
    checks.add(f'{name}: power printed by the model, max rel.diff',
               max(abs(x - p['power'])/p['power'] for x in printed), 0, 1e-12)


checks = v.Checks('Node temperatures of a lumpedNuclearStructure, onePhase')

# * * * * * * * * * * * * * * One node, transient * * * * * * * * * * * * * * #

errors = {}
for name, dt in oneNodeRuns.items():
    case = f'run/{name}'
    p = inputs(case)
    assert p['N'] == 1 and abs(dt - p['dt']) < 1e-15
    tau = p['C'][0]/p['G']
    Tss = p['Tf'] + p['q']*p['f'][0]/p['G']
    dTss = Tss - p['T0']
    print(f'\n{name}: tau = {tau:.10g} s, T_f = {p["Tf"]:.12g} K, '
          f'T_ss = {Tss:.12g} K\n')
    print(f'{"t [s]":>6} {"T [K]":>20} {"implicit Euler [K]":>20} '
          f'{"exact [K]":>20}')
    errT = errTs = errTm = errFlux = 0.0
    for t in times(case):
        n = round(float(t)/dt)
        T = [c[0] for c in nodes(f'{case}/{t}/fluidRegion/'
                                 'T.lumpedNuclearStructure')]
        Ts = field(case, t, 'Tsurface.lumpedNuclearStructure')
        Tm = field(case, t, 'Tmax.lumpedNuclearStructure')
        qw = field(case, t, 'heatFlux.structure')
        disc = Tss + (p['T0'] - Tss)*(1 + dt/tau)**(-n)
        exact = Tss + (p['T0'] - Tss)*math.exp(-float(t)/tau)
        print(f'{t:>6} {T[0]:>20.14f} {disc:>20.14f} {exact:>20.14f}')
        errT = max(errT, max(abs(x - disc) for x in T)/dTss)
        errTs = max(errTs, max(abs(x - tsurface(p, disc)) for x in Ts)/dTss)
        errTm = max(errTm, max(abs(x - tmax(p, disc)) for x in Tm)/dTss)
        errFlux = max(errFlux, max(
            abs(w - p['H']*(x - p['Tf']))/(p['H']*(x - p['Tf']))
            for w, x in zip(qw, Ts)))
        if abs(float(t) - tau) < 1e-12:
            errors[dt] = T[0] - exact
    assert len(T) == NCELLS
    checks.add(f'{name}: T node / (T_ss - T0) vs implicit Euler, max', errT,
               0, 1e-12)
    checks.add(f'{name}: Tsurface / (T_ss - T0) vs implicit Euler, max',
               errTs, 0, 1e-12)
    checks.add(f'{name}: Tmax / (T_ss - T0) vs implicit Euler, max', errTm,
               0, 1e-12)
    checks.add(f'{name}: heat flux H (Tsurface - T_f), max rel.diff',
               errFlux, 0, 1e-10)
    common_checks(name, case, p)

# Every run must have a written time at t = tau: an input that moves tau off
# the written times would otherwise drop runs from the order checks
assert len(errors) == len(oneNodeRuns), sorted(errors)
dts = sorted(errors, reverse=True)
print('\nError against the exact solution at t = tau: '
      + ', '.join(f'dt {dt}: {errors[dt]:.6g} K' for dt in dts))
for coarse, fine in zip(dts, dts[1:]):
    checks.add(f'one node: observed order in dt, {coarse}/{fine} s',
               v.observed_order(errors[coarse], errors[fine], coarse/fine),
               1.0, 0.05)

# * * * * * * * * * * * * * * One node, steady state * * * * * * * * * * * * #

case = 'run/oneNodeSteady'
p = inputs(case)
assert p['N'] == 1
t = times(case)
T = [c[0] for c in nodes(f'{case}/{t[-1]}/fluidRegion/'
                         'T.lumpedNuclearStructure')]
Tprev = [c[0] for c in nodes(f'{case}/{t[-2]}/fluidRegion/'
                             'T.lumpedNuclearStructure')]
Tss = steady_closed_form(p)
print(f'\noneNodeSteady at {t[-1]} s: T {T[0]:.12f} K (closed form '
      f'{Tss[0]:.12f}), Tsurface '
      f'{field(case, t[-1], "Tsurface.lumpedNuclearStructure")[0]:.12f} K, '
      f'Tmax {field(case, t[-1], "Tmax.lumpedNuclearStructure")[0]:.12f} K')
checks.add(f'oneNodeSteady: change of T between {t[-2]} and {t[-1]} s [K]',
           max(abs(x - y) for x, y in zip(T, Tprev)), 0, 1e-10)
checks.add('oneNodeSteady: T node - closed form [K], max',
           max(abs(x - Tss[0]) for x in T), 0, 1e-10)
checks.add('oneNodeSteady: Tsurface - T_f - q/H_c [K], max',
           max(abs(x - p['Tf'] - p['q']*sum(p['f'])/p['Hc'])
               for x in field(case, t[-1], 'Tsurface.lumpedNuclearStructure')),
           0, 1e-10)
checks.add('oneNodeSteady: Tmax - closed form [K], max',
           max(abs(x - tmax(p, Tss[0]))
               for x in field(case, t[-1], 'Tmax.lumpedNuclearStructure')),
           0, 1e-10)

# * * * * * * * * * * * * * * Three nodes, steady state * * * * * * * * * * * #

case = 'run/threeNodesSteady'
p = inputs(case)
assert p['N'] == 3
t = times(case)
T = nodes(f'{case}/{t[-1]}/fluidRegion/T.lumpedNuclearStructure')
Tprev = nodes(f'{case}/{t[-2]}/fluidRegion/T.lumpedNuclearStructure')
assert len(T) == NCELLS and all(len(c) == 3 for c in T)
Tss = steady_closed_form(p)
print(f'\nthreeNodesSteady at {t[-1]} s: nodes '
      + ', '.join(f'{x:.12f}' for x in T[0]) + ' K (closed form '
      + ', '.join(f'{x:.12f}' for x in Tss) + ' K)')
checks.add(f'threeNodesSteady: change of T between {t[-2]} and {t[-1]} s '
           '[K]', max(abs(x - y) for c, d in zip(T, Tprev)
                      for x, y in zip(c, d)), 0, 1e-10)
for i in range(3):
    checks.add(f'threeNodesSteady: T node {i} - closed form [K], max',
               max(abs(c[i] - Tss[i]) for c in T), 0, 1e-10)
checks.add('threeNodesSteady: Tmax - closed form [K], max',
           max(abs(x - tmax(p, Tss[0]))
               for x in field(case, t[-1], 'Tmax.lumpedNuclearStructure')),
           0, 1e-10)
checks.add('threeNodesSteady: Tsurface - T_f - q sum f/H_c [K], max',
           max(abs(x - p['Tf'] - p['q']*sum(p['f'])/p['Hc'])
               for x in field(case, t[-1], 'Tsurface.lumpedNuclearStructure')),
           0, 1e-10)
flux = p['Q']*p['fN']*sum(p['f'])/p['a']
checks.add('threeNodesSteady: heat flux - Q f_N sum f/a, max rel.diff',
           max(abs(x - flux) for x in field(case, t[-1],
                                            'heatFlux.structure'))/flux,
           0, 1e-10)
checks.add('threeNodesSteady: T.fuelAvForNeutronics - T node nodeFuel [K]',
           max(abs(x - c[p['nodeFuel']]) for x, c in zip(
               field(case, t[-1], 'T.fuelAvForNeutronics'), T)), 0, 1e-12)
checks.add('threeNodesSteady: T.cladAvForNeutronics - T node nodeClad [K]',
           max(abs(x - c[p['nodeClad']]) for x, c in zip(
               field(case, t[-1], 'T.cladAvForNeutronics'), T)), 0, 1e-12)
common_checks('threeNodesSteady', case, p)

# * * * * * * * * * * * * * * Three nodes, transient * * * * * * * * * * * * #

case = 'run/threeNodes'
p = inputs(case)
assert p['N'] == 3
rise = steady_closed_form(p)[0] - p['T0']
produced = p['dt']*p['Q']*p['fN']*sum(p['f'])
Told = [[p['T0']]*3 for _ in range(NCELLS)]
Tie = [p['T0']]*3
worst = errT = errTs = errTm = 0.0
history = {}
for t in times(case):
    T = nodes(f'{case}/{t}/fluidRegion/T.lumpedNuclearStructure')
    qw = field(case, t, 'heatFlux.structure')
    Ts = field(case, t, 'Tsurface.lumpedNuclearStructure')
    Tm = field(case, t, 'Tmax.lumpedNuclearStructure')
    Tie = euler_step(p, Tie)
    for c in range(NCELLS):
        stored = p['alpha']*sum(Ci*(x - y) for Ci, x, y in
                                zip(p['C'], T[c], Told[c]))
        source = produced - p['dt']*p['a']*qw[c]
        worst = max(worst, abs(stored - source)/produced)
        errT = max(errT, max(abs(x - y) for x, y in zip(T[c], Tie))/rise)
        errTs = max(errTs, abs(Ts[c] - tsurface(p, T[c][2])))
        errTm = max(errTm, abs(Tm[c] - tmax(p, T[c][0])))
    history[t] = T
    Told = T
print(f'\nthreeNodes at {t} s: nodes ' + ', '.join(f'{x:.12f}' for x in T[0])
      + ' K (implicit Euler ' + ', '.join(f'{x:.12f}' for x in Tie) + ' K)')
checks.add('threeNodes: energy balance of each step, max error / energy '
           'produced in a step', worst, 0, 1e-10)
checks.add('threeNodes: T nodes / rise of node 0 vs implicit Euler, max',
           errT, 0, 1e-12)
checks.add('threeNodes: Tsurface - formula from T node 2 [K], max', errTs, 0,
           1e-10)
checks.add('threeNodes: Tmax - formula from T node 0 [K], max', errTm, 0,
           1e-10)
common_checks('threeNodes', case, p)

# * * * * * * * * * * * Three nodes, three outer iterations * * * * * * * * * #

case = 'run/threeNodesOuter3'
p3 = inputs(case)
outer = entry(block(uncommented(f'{case}/system/fluidRegion/fvSolution'),
                    'PIMPLE'), 'nOuterCorrectors')
assert outer == 3 and p3['N'] == 3
assert times(case) == list(history)
diff = max(abs(x - y) for t in times(case) for c, d in zip(
    nodes(f'{case}/{t}/fluidRegion/T.lumpedNuclearStructure'), history[t])
    for x, y in zip(c, d))
checks.add('threeNodesOuter3: T nodes - threeNodes / rise of node 0, max',
           diff/rise, 0, 1e-12)
common_checks('threeNodesOuter3', case, p3)

sys.exit(checks.report())
