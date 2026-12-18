"""
Checks of the heatedChannelEnergyBalance case (run by Allrun).

Usage: python3 check.py <mode> ... (the runs run/<mode>)

References, from the equations of onePhase as coded (guide,
thermalHydraulics/formulation.rst, and powerModels/fixedPower), for the
steady state, with alpha_s the structure volume fraction, alpha = 1 - alpha_s,
q''' the powerDensity of fixedPower (per unit volume of structure), a its
volumetricArea, H the heat-transfer coefficient (field htc):
  structure   fixedPower updates its temperature T_s cell by cell from
              alpha_s rho_s c_s (T_s - T_s^0)/dt = alpha_s q''' - a H (T_s - T*),
              T* the fluid temperature before the energy solve; at the steady
              state T_s = T_s^0 and T* = T, so that
                  T_s - T = alpha_s q'''/(a H)   and   a q_w = alpha_s q''',
              with q_w = H (T_s - T*) the field heatFlux.structure;
  fluid       the energy equation in h = c_p (T - T_std) (hConst) receives
              Q_s = a H (T_s - T) per unit volume; integrated over the channel
              at the steady state, with no heat flux through the walls
              (empty sides), none by conduction through the outlet
              (zeroGradient T) and none through the inlet (unheated entry:
              the heat conducted back from the heater decays by the cell
              Peclet number, rho c_p U dx/kappa = 3.5e5, in each cell), the
              power of the structure leaves with the flow:
                  m_dot c_p (T_out - T_in) = P = sum over the heater cells of
                  alpha_s q''' V,
              with m_dot = rho alpha U_in A (interstitial inlet velocity
              U_in, cross section A) and T_out the outlet face value (the last
              cell, zeroGradient). The kinetic energy term cancels (U
              uniform), dp/dt and the continuity error vanish, g = 0. In
              cellCentered the velocity of the end cells differs from the
              inlet value by about 5e-7 (viscous boundary coefficients, see
              porousChannelPressureDrop), and the kinetic energy carried
              out differs from that brought in by about 1e-11 of P;
  htc         Dittus-Boelter, H = 0.023 Re^0.8 Pr^0.4 kappa/Dh, Re =
              |U| Dh/nu, Pr = c_p mu/kappa (as in the correlations case).
With 1e8 W/m3, alpha_s 0.6, a = 400 m2/m3 and m_dot = 4 kg/s: P = 3e5 W,
T_out - T_in = 18.75 K, T_s - T = 28.78 K.

Checks, for each momentum mode: T_out against the global balance (relative
to T_out - T_in); m_dot through the outlet (written alphaRhoPhi) against
rho alpha U_in A; in each heater cell T_s - T and a q_w against the balance
of the structure, and H against Dittus-Boelter with the written U; the total
power printed by fixedPower against P; and, for the assumption of the global
balance, the conductive flux through the inlet face, alpha kappa A
(T_1 - T_in)/(dx/2), against P. Tolerances, fixed before the runs: relative
difference 1e-10 (1e-12 for the printed power). The energy equation is linear
in h with constant c_p, the linear solvers converge to round-off, and the
structure temperature converges by a factor of about a H/(a H + rho c_p alpha
U/dx) = 0.06 per outer iteration (60 iterations): the differences should be
round-off, about 1e-14 of the temperature rise.
"""

import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

TOL = 1e-10

modes = sys.argv[1:] or ['cellCentered', 'cellCenteredFaceReconstruction',
                         'faceCentered']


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


def zone_cells(case, zone):
    text = uncommented(f'{case}/constant/fluidRegion/polyMesh/cellZones')
    m = re.search(re.escape(zone) + r'\s*\{\s*type\s+cellZone\s*;\s*'
                  r'cellLabels\s+List<label>\s+(\d+)\s*\(([^)]*)\)', text)
    cells = [int(c) for c in m.group(2).split()]
    assert len(cells) == int(m.group(1))
    return cells


def bounding_box(case):
    text = uncommented(f'{case}/constant/fluidRegion/polyMesh/points')
    pts = [tuple(float(x) for x in t.split())
           for t in re.findall(r'\(([^()]*)\)', text.split('(', 1)[1])]
    return [(min(p[k] for p in pts), max(p[k] for p in pts)) for k in range(3)]


def last_power(log):
    with open(log) as f:
        found = re.findall(r'Total power in fixedPower model for region '
                           r'heater = (\S+) W', f.read())
    return float(found[-1])


def rel(a, b):
    return abs(a - b)/abs(b)


checks = v.Checks('Energy balance of a heated porous channel, onePhase')

for mode in modes:
    case = f'run/{mode}'
    t = sorted((d for d in os.listdir(case)
                if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
               key=float)[-1]
    region = f'{case}/{t}/fluidRegion'

    # Inputs
    props = f'{case}/constant/fluidRegion/thermophysicalProperties'
    rho = v.read_scalar(props, 'rho')
    cp = v.read_scalar(props, 'Cp')
    mu = v.read_scalar(props, 'mu')
    Pr = v.read_scalar(props, 'Pr')
    kappa = cp*mu/Pr
    phase = uncommented(f'{case}/constant/fluidRegion/phaseProperties')
    heater = block(block(phase, 'structureProperties'), 'heater')
    alphas = entry(heater, 'volumeFraction')
    alpha = 1 - alphas
    Dh = entry(heater, 'Dh')
    power = block(heater, 'powerModel')
    q3 = entry(power, 'powerDensity')
    a = entry(power, 'volumetricArea')
    nu_ = block(block(phase, 'heatTransferModels'), 'heater')
    assert re.search(r'type\s+NusseltReynoldsPrandtlPower\s*;', nu_)
    A_, B_, C_, D_ = (entry(nu_, k) for k in ('const', 'coeff', 'expRe',
                                               'expPr'))
    Tin = v.read_patch(f'{region}/T', 'left')[0]
    Uin = v.read_patch(f'{region}/U', 'left')[0][0]
    box = bounding_box(case)
    L = box[0][1] - box[0][0]
    A = (box[1][1] - box[1][0])*(box[2][1] - box[2][0])
    cells = zone_cells(case, 'heater')

    # Written fields
    T = v.read_field(f'{region}/T')
    n = len(T)
    dx = L/n
    Ts = v.read_field(f'{region}/T.fixedPower')
    htc = v.read_field(f'{region}/htc')
    qw = v.read_field(f'{region}/heatFlux.structure')
    U = v.read_field(f'{region}/U')
    mdotOut = v.read_patch(f'{region}/alphaRhoPhi', 'right')[0]

    # References
    P = alphas*q3*len(cells)*dx*A
    mdot = rho*alpha*Uin*A
    dT = P/(mdot*cp)
    dTs = alphas*q3
    errDT = errQ = errH = 0.0
    print(f'\n{mode} (time {t}): P = {P:.10g} W, m_dot = {mdot:.10g} kg/s, '
          f'T_out - T_in = {dT:.10g} K\n')
    print(f'{"cell":>4} {"T [K]":>14} {"T_s [K]":>14} {"T_s - T [K]":>14} '
          f'{"rel.diff":>9} {"H [W/m2/K]":>12} {"H rel.diff":>10}')
    for i in cells:
        magU = (U[i][0]**2 + U[i][1]**2 + U[i][2]**2)**0.5
        Re = magU*Dh*rho/mu
        H = (A_ + B_*Re**C_*Pr**D_)*kappa/Dh
        ref = dTs/(a*htc[i])
        errDT = max(errDT, rel(Ts[i] - T[i], ref))
        errQ = max(errQ, rel(a*qw[i], dTs))
        errH = max(errH, rel(htc[i], H))
        print(f'{i:>4} {T[i]:>14.9f} {Ts[i]:>14.9f} {Ts[i] - T[i]:>14.9f} '
              f'{rel(Ts[i] - T[i], ref):>9.1e} {htc[i]:>12.6f} '
              f'{rel(htc[i], H):>10.1e}')
    qIn = alpha*kappa*A*(T[0] - Tin)/(dx/2)
    print(f'\nT_out = {T[-1]:.12f} K, reference {Tin + dT:.12f} K; '
          f'conduction through the inlet {qIn:.3e} W')

    checks.add(f'{mode}: T_out - T_in', T[-1] - Tin, dT, TOL, relative=True)
    checks.add(f'{mode}: m_dot at the outlet', mdotOut, mdot, TOL,
               relative=True)
    checks.add(f'{mode}: T_s - T in the heater, max rel.diff', errDT, 0, TOL)
    checks.add(f'{mode}: a q_w in the heater, max rel.diff', errQ, 0, TOL)
    checks.add(f'{mode}: htc in the heater, max rel.diff', errH, 0, TOL)
    checks.add(f'{mode}: power printed by fixedPower',
               last_power(f'{case}/log.GeN-Foam'), P, 1e-12, relative=True)
    checks.add(f'{mode}: conduction through the inlet / P', abs(qIn)/P, 0,
               TOL)

sys.exit(checks.report())
