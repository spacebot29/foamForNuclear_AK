"""
Checks of the pumpAndHeatExchanger case (run by Allrun).

Usage: python3 check.py (the runs run/loop_faceCentered,
run/loop_cellCenteredFaceReconstruction and run/heatExchanger)

References, from the equations of onePhase as coded (guide,
thermalHydraulics/formulation.rst; pump, fixedPower, fixedTemperature and
heatExchanger of porousMediaModels), fixed before the runs except where
stated.

Loop. With the structure volume fraction alpha_s uniform (fluid fraction
alpha = 1 - alpha_s) and constant properties, the steady interstitial
velocity U is uniform, and the momentum balance of a cell is
alpha dp/dx = alpha S - K_d U, with S the momentum source of the pump zone
(per unit volume of fluid, as it enters the face fluxes through
alpha/A) and K_d = alpha rho U f/(2 D_h). With f = 64/Re, K_d/alpha =
32 mu/D_h^2 does not depend on U, and around the loop
    S L_p = (32 mu/D_h^2) U L_d,   L_p, L_d the lengths of the pump and of
the zones with drag. In faceCentered the face fluxes take the drag of the
two cells with equal weights, and U follows from this balance. In
cellCenteredFaceReconstruction the face flux is that of H/A plus
(alpha/A)_f (S_f - grad(p)_f), with A = A' + c + K_d (A' from convection,
rho alpha U/dx, and viscosity, 2 alpha mu/dx^2; c = alpha rho/dt) and
H/A = (A' + c) U/A for a uniform U: on the two faces between the pump zone
(no drag) and a zone with drag, the drag enters with the weight
    w = (A' + c)/(2 (A' + c) + K_d)
instead of 1/2, so that n_p S = (32 mu/D_h^2) U (n_d - 1 + 2 w), with n_p
and n_d the numbers of cells of the pump zone and of the zones with drag
(w = 0.3994 here: U is 1.27 % above the balance of faceCentered; this
reference was derived after a first run had shown the difference).
Checks, tolerances relative: U in every cell (1e-10); the pressure rise of
the pump zone, extrapolated linearly from the pressures of its cells,
(p_last - p_first) n_p/(n_p - 1), against S L_p (1e-10), and the pressure
drop of the zones with drag, extrapolated in the same way, against
(32 mu/D_h^2) U L_d (1e-10); p in pRefCell equal to pRefValue (1e-6 Pa).
Heat, at the steady state: the cooler (fixedTemperature T_c, heat flux
H (T - T_c) per unit area, area a per unit volume) removes the power of the
heater, sum over the cooler of a H (T - T_c) V = P = alpha_s q''' V_heater
(relative 1e-10); the temperature of the riser exceeds that of the
downcomer by P/(m_dot c_p), with m_dot = rho alpha U A, both taken two
cells from the zone ends, where the heat conducted from the heater and the
cooler (cell Peclet number 4.4e4, the perturbation falls by that factor in
each cell) is below 1e-10 of the rise (relative tolerance 1e-8); in each
heater cell T_s - T = alpha_s q'''/(a H) (fixedPower at the steady state,
relative 1e-10). The temperatures change by less than 1e-10 K over the
last 10 time steps.

Heat exchanger. At convergence the wall temperatures of the two sides,
T.HX in the primary (T_wp) and in the secondary (T_ws) zone, satisfy, cell
pair by cell pair,
    H_p (T_wp - T_p) = H_w (T_ws - T_wp) = -H_s (T_ws - T_s)
(heatExchanger.yaml), so that the heat given to the primary fluid,
Q_p = sum a H_p (T_wp - T_p) V, is minus that given to the secondary,
Q_s = sum a H_s (T_ws - T_s) V, and each pair exchanges
U_o a V (T_s - T_p), 1/U_o = 1/H_p + 1/H_w + 1/H_s. Checks, relative
tolerance 1e-10: the two equalities above in every pair (relative to the
flux); Q_p + Q_s against |Q_s|; m_dot c_p (T_out - T_in) of each channel
against its Q (outlet in the exit zone, of uniform temperature; the heat
conducted back through the inlet, through the entry zone of 5 cells, is
below 1e-20 of Q); and the temperature of every cell against the solution
of the discrete energy equations of the two channels: upwind convection
m_dot c_p (T_i - T_i-1), conduction alpha kappa A (T_j - T_i)/dx between
neighbours (dx/2 to the fixed inlet temperature, none through the outlet,
kappa = c_p mu/Pr) and U_o a V (T_other,i - T_i) in the exchanger zones,
solved as one linear system (relative to the inlet temperature
difference). The continuous parallel-flow solution, effectiveness
(1 - exp(-2 NTU))/2 for equal heat-capacity rates, is printed for
information (first-order upwind: 2.1 % lower).
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402


def uncommented(path):
    with open(path) as f:
        text = re.sub(r'/\*.*?\*/', ' ', f.read(), flags=re.S)
    return re.sub(r'//[^\n]*', ' ', text)


def block(text, name):
    """Text of the dictionary 'name { ... }' that occurs once at the top
    level of text."""
    def depth(i):
        return text.count('{', 0, i) - text.count('}', 0, i)
    starts = [m.end() for m in re.finditer(
        r'(?:^|\s)"?' + re.escape(name) + r'"?\s*\{', text)
        if depth(m.start()) == 0]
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
    m = re.findall(r'(?:^|[\s;}])' + re.escape(key) + r'\s+([^\s;()]+)\s*;',
                   ''.join(top))
    if len(m) != 1:
        raise ValueError(f'{len(m)} entries {key}, expected one')
    return float(m[0])


def vector_entry(text, key):
    m = re.findall(re.escape(key) + r'\s+\(([^()]*)\)\s*;', text)
    if len(m) != 1:
        raise ValueError(f'{len(m)} entries {key}, expected one')
    return [float(x) for x in m[0].split()]


def zone_cells(case, zone):
    text = uncommented(f'{case}/constant/fluidRegion/polyMesh/cellZones')
    m = re.search(r'(?:^|\s)' + re.escape(zone) + r'\s*\{\s*type\s+cellZone'
                  r'\s*;\s*cellLabels\s+List<label>\s+(\d+)\s*\(([^)]*)\)',
                  text)
    cells = [int(c) for c in m.group(2).split()]
    assert len(cells) == int(m.group(1))
    return sorted(cells)


def times(case):
    return sorted((d for d in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
                  key=float)


def cells(value, n):
    return [value]*n if isinstance(value, float) else value


def properties(case):
    props = f'{case}/constant/fluidRegion/thermophysicalProperties'
    rho = v.read_scalar(props, 'rho')
    cp = v.read_scalar(props, 'Cp')
    mu = v.read_scalar(props, 'mu')
    Pr = v.read_scalar(props, 'Pr')
    return rho, cp, mu, cp*mu/Pr


def solve(M, b):
    """Gaussian elimination with partial pivoting."""
    n = len(b)
    M = [row[:] + [bi] for row, bi in zip(M, b)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            f = M[i][k]/M[k][k]
            if f:
                for j in range(k, n + 1):
                    M[i][j] -= f*M[k][j]
    x = [0.0]*n
    for i in reversed(range(n)):
        x[i] = (M[i][n] - sum(M[i][j]*x[j] for j in range(i + 1, n)))/M[i][i]
    return x


def rel(a, b):
    return abs(a - b)/abs(b)


checks = v.Checks('Pump, heater, cooler and heat exchanger, onePhase')

# * * * * * * * * * * * * * * * * * * Loop  * * * * * * * * * * * * * * * * * #

for mode in ('faceCentered', 'cellCenteredFaceReconstruction'):
    case = f'run/loop_{mode}'
    rho, cp, mu, kappa = properties(case)
    phase = uncommented(f'{case}/constant/fluidRegion/phaseProperties')
    structures = block(phase, 'structureProperties')
    pump = block(structures, 'pump')
    S = vector_entry(block(pump, 'pump'), 'momentumSource')[0]
    alphas = entry(pump, 'volumeFraction')
    Dh = entry(pump, 'Dh')
    alpha = 1 - alphas
    heater = block(block(structures, 'heater'), 'powerModel')
    cooler = block(block(structures, 'cooler'), 'powerModel')
    q3, aH = entry(heater, 'powerDensity'), entry(heater, 'volumetricArea')
    Tc, aC = entry(cooler, 'T'), entry(cooler, 'volumetricArea')
    physics = block(phase, 'physicsModels')
    drag = block(block(physics, 'dragModels'), 'heater:riser:cooler:downcomer')
    assert entry(drag, 'coeff') == 64 and entry(drag, 'exp') == -1
    H = entry(block(block(physics, 'heatTransferModels'), 'heater:cooler'),
              'value')
    fvs = uncommented(f'{case}/system/fluidRegion/fvSolution')
    pRefCell = int(entry(block(fvs, 'PIMPLE'), 'pRefCell'))
    pRefValue = entry(block(fvs, 'PIMPLE'), 'pRefValue')
    dt = v.read_scalar(f'{case}/system/controlDict', 'deltaT')

    zones = {z: zone_cells(case, z)
             for z in ('pump', 'heater', 'riser', 'cooler', 'downcomer')}
    n = sum(len(c) for c in zones.values())
    dx, A = 1.0/n, 0.1*0.1
    V = dx*A
    np_, nd = len(zones['pump']), n - len(zones['pump'])
    Lp, Ld = np_*dx, nd*dx
    KdByAlpha = 32*mu/Dh**2

    if mode == 'faceCentered':
        Uref = S*Lp/(KdByAlpha*Ld)
    else:
        def balance(U):
            Ap = rho*alpha*U/dx + 2*alpha*mu/dx**2 + alpha*rho/dt
            w = Ap/(2*Ap + alpha*KdByAlpha)
            return np_*S - KdByAlpha*U*(nd - 1 + 2*w)
        Uref = v.bisect(balance, 0.5*S*Lp/(KdByAlpha*Ld),
                        2*S*Lp/(KdByAlpha*Ld))

    ts = times(case)
    region = f'{case}/{ts[-1]}/fluidRegion'
    U = [u[0] for u in v.read_field(f'{region}/U')]
    p = v.read_field(f'{region}/p')
    T = v.read_field(f'{region}/T')
    Tprev = v.read_field(f'{case}/{ts[-2]}/fluidRegion/T')
    Ts = v.read_field(f'{region}/T.fixedPower')

    pc, dc = zones['pump'], sorted(zones['heater'] + zones['riser']
                                   + zones['cooler'] + zones['downcomer'])
    assert pc == list(range(pc[0], pc[-1] + 1)) and dc == list(
        range(dc[0], dc[-1] + 1)) and pc[-1] + 1 == dc[0]
    rise = (p[pc[-1]] - p[pc[0]])*np_/(np_ - 1)
    fall = (p[dc[0]] - p[dc[-1]])*nd/(nd - 1)
    mdot = rho*alpha*Uref*A
    P = alphas*q3*len(zones['heater'])*V
    Qc = sum(aC*H*(T[i] - Tc)*V for i in zones['cooler'])
    rTriser = T[zones['riser'][1]] - T[zones['downcomer'][2]]
    errTs = max(rel(Ts[i] - T[i], alphas*q3/(aH*H)) for i in zones['heater'])
    print(f'\nloop, {mode} (time {ts[-1]}): U = {U[0]:.12g} m/s, reference '
          f'{Uref:.12g} (balance of faceCentered {S*Lp/(KdByAlpha*Ld):.12g}); '
          f'pump rise {rise:.10g} Pa, S L_p = {S*Lp:.10g} Pa; P = {P:.10g} W, '
          f'cooler {Qc:.10g} W')
    checks.add(f'loop {mode}: U in every cell, max rel.diff',
               max(rel(u, Uref) for u in U), 0, 1e-10)
    checks.add(f'loop {mode}: pressure rise of the pump zone', rise, S*Lp,
               1e-10, relative=True)
    checks.add(f'loop {mode}: pressure drop of the zones with drag', fall,
               KdByAlpha*Uref*Ld, 1e-10, relative=True)
    checks.add(f'loop {mode}: p in pRefCell [Pa]', p[pRefCell], pRefValue,
               1e-6)
    checks.add(f'loop {mode}: heat removed by the cooler', Qc, P, 1e-10,
               relative=True)
    checks.add(f'loop {mode}: T riser - T downcomer', rTriser,
               P/(mdot*cp), 1e-8, relative=True)
    checks.add(f'loop {mode}: T_s - T in the heater, max rel.diff', errTs, 0,
               1e-10)
    checks.add(f'loop {mode}: T change over the last 10 steps [K]',
               max(abs(a - b) for a, b in zip(T, Tprev)), 0, 1e-10)

# * * * * * * * * * * * * * * * Heat exchanger  * * * * * * * * * * * * * * * #

case = 'run/heatExchanger'
rho, cp, mu, kappa = properties(case)
phase = uncommented(f'{case}/constant/fluidRegion/phaseProperties')
structures = block(phase, 'structureProperties')
zone = block(structures, 'pEntry:pHX:pExit:sEntry:sHX:sExit')
alpha = 1 - entry(zone, 'volumeFraction')
hx = block(block(structures, 'heatExchangers'), 'pIHX')
aX, Hw = entry(hx, 'volumetricArea'), entry(hx, 'wallConductance')
htcs = block(block(phase, 'physicsModels'), 'heatTransferModels')
Hp, Hs = entry(block(htcs, 'pHX'), 'value'), entry(block(htcs, 'sHX'), 'value')
Uo = 1/(1/Hp + 1/Hw + 1/Hs)

ts = times(case)
region = f'{case}/{ts[-1]}/fluidRegion'
T = v.read_field(f'{region}/T')
Tw = v.read_field(f'{region}/T.HX')
Tprev = v.read_field(f'{case}/{ts[-2]}/fluidRegion/T')
U0 = v.read_field(f'{case}/0/fluidRegion/U')
Uin = U0[0] if isinstance(U0, tuple) else U0[0][0]
TinP = v.read_patch(f'{region}/T', 'inletP')[0]
TinS = v.read_patch(f'{region}/T', 'inletS')[0]
chan = {'p': sorted(zone_cells(case, 'pEntry') + zone_cells(case, 'pHX')
                    + zone_cells(case, 'pExit')),
        's': sorted(zone_cells(case, 'sEntry') + zone_cells(case, 'sHX')
                    + zone_cells(case, 'sExit'))}
hxP, hxS = zone_cells(case, 'pHX'), zone_cells(case, 'sHX')
n = len(chan['p'])
dx, A = 1.0/n, 0.1*0.1
V = dx*A
mdot = rho*alpha*Uin*A
for side in 'ps':
    mOut = v.read_patch(f'{region}/alphaRhoPhi', f'outlet{side.upper()}')[0]
    assert rel(mOut, mdot) < 1e-12, (mOut, mdot)

Qp = sum(aX*Hp*(Tw[i] - T[i])*V for i in hxP)
Qs = sum(aX*Hs*(Tw[i] - T[i])*V for i in hxS)
errWall = 0.0
for ip, is_ in zip(hxP, hxS):
    qp = Hp*(Tw[ip] - T[ip])
    errWall = max(errWall, rel(Hw*(Tw[is_] - Tw[ip]), qp),
                  rel(-Hs*(Tw[is_] - T[is_]), qp))

# Discrete energy equations of the two channels (unknowns: T of the
# primary cells, then of the secondary cells, in the order along x)
D = alpha*kappa*A/dx
C = mdot*cp
K = Uo*aX*V
M = [[0.0]*(2*n) for _ in range(2*n)]
b = [0.0]*(2*n)
order = {'p': chan['p'], 's': chan['s']}
pairs = dict(zip(hxP, hxS))
pairs.update(zip(hxS, hxP))
index = {c: k for k, c in enumerate(chan['p'] + chan['s'])}
for side, Tin in (('p', TinP), ('s', TinS)):
    for j, c in enumerate(order[side]):
        r = index[c]
        M[r][r] += C
        if j == 0:
            b[r] += C*Tin + 2*D*Tin
            M[r][r] += 2*D
        else:
            M[r][index[order[side][j - 1]]] -= C + D
            M[r][r] += D
        if j < n - 1:
            M[r][r] += D
            M[r][index[order[side][j + 1]]] -= D
        if c in pairs:
            M[r][r] += K
            M[r][index[pairs[c]]] -= K
Tref = solve(M, b)
errT = max(abs(T[c] - Tref[index[c]]) for c in chan['p'] + chan['s'])
errT /= abs(TinP - TinS)

# Outlet temperatures: the last cells (zeroGradient outlets)
TpOut, TsOut = T[chan['p'][-1]], T[chan['s'][-1]]
NTU = Uo*aX*len(hxP)*V/C
eps = (1 - math.exp(-2*NTU))/2
print(f'\nheat exchanger (time {ts[-1]}): Q_p = {Qp:.10g} W, '
      f'Q_s = {Qs:.10g} W; outlets {TpOut:.10g} K and {TsOut:.10g} K; '
      f'effectiveness '
      f'{(TinP - TpOut)/(TinP - TinS):.6f}, continuous parallel flow '
      f'{eps:.6f} (NTU {NTU:.6f})')
checks.add('heat exchanger: wall heat flux of each pair, max rel.diff',
           errWall, 0, 1e-10)
checks.add('heat exchanger: (Q_p + Q_s)/|Q_s|', (Qp + Qs)/abs(Qs), 0, 1e-10)
checks.add('heat exchanger: primary m_dot c_p (T_out - T_in)',
           C*(TpOut - TinP), Qp, 1e-10, relative=True)
checks.add('heat exchanger: secondary m_dot c_p (T_out - T_in)',
           C*(TsOut - TinS), Qs, 1e-10, relative=True)
checks.add('heat exchanger: T of every cell vs discrete equations', errT, 0,
           1e-10)
checks.add('heat exchanger: T change over the last 10 steps [K]',
           max(abs(a - b) for a, b in zip(T, Tprev)), 0, 1e-10)

sys.exit(checks.report())
