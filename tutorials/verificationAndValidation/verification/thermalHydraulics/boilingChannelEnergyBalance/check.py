"""
Checks of the boilingChannelEnergyBalance case (run by Allrun).

Usage: python3 check.py (the runs run/twoPhaseInlet, run/adjustFalse,
run/liquidInlet, run/cutoff)

References, from the equations of twoPhase as coded (guide,
thermalHydraulics/formulationTwoPhase.rst, phaseChangeModel, heatDriven,
latentHeatModel, fixedPower), for the steady state, with k = l (liquid,
fluid 1) or v (vapour), alpha_s the structure volume fraction, q''' the
powerDensity of fixedPower, a_w its volumetricArea, H_w the fluid-structure
heat-transfer coefficient, f the contact partition of the liquid (1 - f for
the vapour), a_i the interfacial area, H_k the interfacial heat-transfer
coefficients, T_i the saturation temperature, L_0 the latent heat:
  enthalpy    h_k(T) = c_p,k (T - Tref_k) + Href_k (hConst, rhoConst) is the
              solved (sensible) energy and H_k = h_k + Hf_k the total one;
              Href and Hf are chosen so that H_v(T_i) - H_l(T_i) = L_0
              (consistent references);
  balance     the energy equations are solved in conservative form
              (heContinuityErrorCompensationMode none), g = 0, no dp/dt,
              no kinetic energy; at the steady state, summed over the cells
              and the two fluids, the convective flows through the inlet and
              the outlet balance the sources:
                  E_out - E_in = P + Q_cond + Q_adj + Q_b,
              with E the sum over the fluids of the face values of
              alphaRhoPhi times H_k(T_k) (fixed T at the inlet, the last
              cell at the outlet, zeroGradient), P = sum over the heater of
              alpha_s q''' V (the structure, at the steady state, gives all
              its power to the fluids), and:
              Q_cond  the conduction into the domain through the inlet face,
                      the sum over k of alpha_k,b (mu_k/Pr_k) A (2/dx)
                      c_p,k (T_k,b - T_k,0) (laplacian of h with the
                      diffusivity kappa/c_p = mu/Pr, uncorrected, boundary
                      distance dx/2); none at the outlet (zeroGradient);
              Q_adj   the energy of a fluid that changes phase away from
                      saturation without the adjustment of L: zero with
                      adjust true; with adjust false, the sum over the cells
                      of |m| [h_d(T_i) - h_d] V, d the fluid that loses mass
                      (latentHeatModel);
              Q_b     the interfacial heat not matched by the phase change:
                      in the cells with |m| > 1e-2 kg/(m3 s) each fluid gives
                      q_k m L/(q_l + q_v) to the interface, so that this is
                      zero there; in the other cells the
                      interfacial heat flows -q_k = a_i H_k (T_i - T_k) are
                      applied in full whatever m is, so that
                      Q_b = sum over those cells of [m L - (q_l + q_v)] V,
                      with L the adjusted latent heat. It is zero where m
                      follows the heatDriven formula below, and equal to
                      -(q_l + q_v) V where m is set to 0 because the fluid
                      that would lose mass is absent (phaseChangeModel::
                      limitMassTransfer): condensation is blocked where
                      alpha_v = 0, while the subcooled liquid still gains
                      a_i H_l (T_i - T_l);
  vapour      the vapour fraction equation at the steady state: the vapour
              outflow minus the inflow equals the sum of m V (constant
              densities); the total mass flows in and out are equal;
  m           heatDriven conductionLimited: m = a_i [H_l (T_l - T_i)
              + H_v (T_v - T_i)]/L in every cell, with L = L_0 - (h_l -
              h_l(T_i)) where m > 0 and L = L_0 + (h_v - h_v(T_i)) where
              m < 0 (adjust true), L = L_0 (adjust false); 0 where m < 0
              and alpha_v = 0;
  structure   fixedPower at the steady state, in each heater cell:
              a_w [f H_w (T_s - T_l) + (1 - f) H_w (T_s - T_v)] = alpha_s q'''
              and a_w q_w = alpha_s q''' (q_w the field heatFlux.structure).
In run/twoPhaseInlet (m_l = 3.5 kg/s and 0.15 kg/s of vapour at the inlet,
P = 2e5 W) the vapour condenses in the entry, where the liquid is subcooled
by 5 K, and the liquid boils in the heater and the exit; no cell has
|m| <= 1e-2, so that Q_b = 0, and the balance holds with P and Q_cond
alone. In run/adjustFalse it holds with Q_adj = -8.5e-3 P.

The runs run/liquidInlet and run/cutoff have liquid alone at the inlet, the
setting of the PSBT tutorials. Without the relaxation of dmdt (0.01) and
massTransferSafetyFactor (0.4) set by Allrun, the run stops at the onset of
boiling (0.19 to 0.33 s):
  - partition f = 1 (no structure heat to the vapour), thermoResidualAlpha
    0 (source) or 1e-2 (cutoff): floating point exception in the solution
    of h.vapour, whose matrix has no diagonal in the first boiling cell:
    alpha_v = 0 there, the interfacial coefficients are set to 0 since
    |m| > 1e-2, and the term that replaces them, c_2/h_2 of the guide (here
    q_v/h_v), is 0 with T_v = T_i;
  - f = 0.8, thermoResidualAlpha 0: the vapour temperature of a cell falls
    to -250 K;
  - f = 1, thermoResidualAlpha 1e-9 (source): the vapour temperature of the
    first boiling cell rises to 726 K within the time step, as the vapour
    fraction there follows the mass transfer of the previous outer iteration;
    negative temperature at 0.20 s; with 1e-2: at 0.30 s; f = 0.8, cutoff:
    at 0.33 s.
With the relaxation and the limiter, f = 1 (source, 1e-2) still stops at
0.47 s; f = 0.8 with thermoResidualAlpha 0 (run/liquidInlet) and with the
cutoff (run/cutoff) reach the steady state after about 8 s, where neither
acts (m equals the formula to 2.6e-13).

In run/liquidInlet the subcooled liquid of the six cells without vapour (the
entry and the first heater cell) gains a_i H_l (T_i - T_l) at the interface
while condensation is blocked: Q_b = 0.343 P, the whole imbalance to
round-off; checked as a minimum of 0.1 P, so that the check fails if the
code changes. In run/cutoff the vapour enthalpy is reset to h_v(T_i) after
the solution where the normalised vapour fraction is not above 1e-2 (cells
5 to 7); the heat the structure gives to the vapour there, a_w (1 - f) H_w
(T_s - T_i) V, is lost but for the part the vapour carries into the next
cell within the solution: -6.03e-2 P beyond Q_b, estimate -6.06e-2 P;
printed, no tolerance.

Tolerances (relative to P for the energy, to the inlet mass flow for the
mass, to the vapour generation for the vapour, to the largest |m| for m):
1e-10 for the balances, m and the structure, as in heatedChannelEnergyBalance,
100 times the largest deviation of the first runs: 8.9e-13 for the energy
(the enthalpy flows are 17 times P, and the linear solvers end the run at
initial residuals of 1e-13), 5.1e-14 for the mass, 1.4e-13 for the vapour,
2.6e-13 for m in a cell, 1.0e-13 for the structure. The conduction through
the inlet face, included in the balance, is checked against a bound of
1e-5 P, so that it stays a small term (5.3e-7 P and 5.7e-7 P: the first cell
is 1 K warmer than the inlet). The steady state: the largest change of T_l,
T_v and alpha_v over the last 5 s, 1.0e-11 at most, checked against 1e-8
(K, or absolute for alpha_v). The minimum of -Q_adj, 1e-3 P (8.5e-3 P
measured), shows that the energy check detects a missing adjustment.
"""

import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

TOL = 1e-10
FLUIDS = ('liquid', 'vapour')
DMDT_MIN = 1e-2        # phaseChangeModel.C, dmdtMin
RESIDUAL_IA = 1e-3     # phaseChangeModel, residualInterfacialArea default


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
    """Entry 'key value;' of the top level of a dictionary text (a float
    when it reads as one)."""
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
    try:
        return float(m[0])
    except ValueError:
        return m[0]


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


def times(case):
    return sorted((d for d in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
                  key=float)


class Run:
    """Inputs and written fields of one run at its last written time."""

    def __init__(self, case):
        self.case = case
        ts = times(case)
        self.t, self.tPrev = ts[-1], ts[-2]
        cst = f'{case}/constant/fluidRegion'
        # Fluid properties
        self.cp, self.Tref, self.Href, self.Hf, self.mu, self.Pr = (
            {}, {}, {}, {}, {}, {})
        for k in FLUIDS:
            props = f'{cst}/thermophysicalProperties.{k}'
            for d, key in ((self.cp, 'Cp'), (self.Tref, 'Tref'),
                           (self.Href, 'Href'), (self.Hf, 'Hf'),
                           (self.mu, 'mu'), (self.Pr, 'Pr')):
                d[k] = v.read_scalar(props, key)
        # Models
        phase = uncommented(f'{cst}/phaseProperties')
        heater = block(block(phase, 'structureProperties'), 'heater')
        self.alphas = entry(heater, 'volumeFraction')
        power = block(heater, 'powerModel')
        self.q3 = entry(power, 'powerDensity')
        self.aw = entry(power, 'volumetricArea')
        models = block(phase, 'physicsModels')
        htm = block(models, 'heatTransferModels')
        ff = block(htm, 'liquid.vapour')
        self.H = {k: entry(block(ff, k), 'value') for k in FLUIDS}
        self.Hw = {k: entry(block(block(htm, f'{k}.structure'), 'heater'),
                            'value') for k in FLUIDS}
        geo = block(models, 'pairGeometryModels')
        self.f = entry(block(block(geo, 'liquid.structure'),
                             'contactPartitionModel'), 'value')
        pc = block(models, 'phaseChangeModel')
        self.ai = max(entry(block(block(geo, 'liquid.vapour'),
                                  'interfacialAreaDensityModel'), 'value'),
                      entry(pc, 'residualInterfacialArea', RESIDUAL_IA))
        lh = block(pc, 'latentHeatModel')
        self.L0 = entry(lh, 'value')
        self.adjust = entry(lh, 'adjust', 'true') in ('true', 'on', 'yes')
        self.Ti = entry(block(pc, 'saturationModel'), 'value')
        self.tv = entry(block(phase, 'vapourProperties'),
                        'thermoResidualAlpha', 0.0)
        pimple = block(uncommented(f'{case}/system/fluidRegion/fvSolution'),
                       'PIMPLE')
        self.cutoff = (entry(pimple, 'enthalpyStabilizationMode', 'cutoff')
                       == 'cutoff')
        # Mesh
        box = bounding_box(case)
        self.A = (box[1][1] - box[1][0])*(box[2][1] - box[2][0])
        self.heater = zone_cells(case, 'heater')
        # Fields
        r = f'{case}/{self.t}/fluidRegion'
        self.T = {k: self.field(r, f'T.{k}') for k in FLUIDS}
        self.n = len(self.T['liquid'])
        self.dx = (box[0][1] - box[0][0])/self.n
        self.V = self.A*self.dx
        self.alpha = {k: self.field(r, f'alpha.{k}') for k in FLUIDS}
        self.m = self.field(r, 'dmdt.liquid.vapour')
        self.Ts = self.field(r, 'T.fixedPower')
        self.qw = self.field(r, 'heatFlux.structure')
        self.Tint = self.field(r, 'T.interface')
        self.Tin = {k: v.read_patch(f'{r}/T.{k}', 'left')[0] for k in FLUIDS}
        self.alphaIn = {k: v.read_patch(f'{r}/alpha.{k}', 'left')[0]
                        for k in FLUIDS}
        self.flow = {(k, p): v.read_patch(f'{r}/alphaRhoPhi.{k}', p)[0]
                     for k in FLUIDS for p in ('left', 'right')}
        rp = f'{case}/{self.tPrev}/fluidRegion'
        self.change = max(
            max(abs(a - b) for a, b in zip(self.field(r, n),
                                           self.field(rp, n)))
            for n in ('T.liquid', 'T.vapour', 'alpha.vapour'))

    def field(self, region, name):
        f = v.read_field(f'{region}/{name}')
        return f if isinstance(f, list) else [f]*self.n

    def h(self, k, T):
        """Solved (sensible) enthalpy."""
        return self.cp[k]*(T - self.Tref[k]) + self.Href[k]

    def q(self, k, i):
        """Heat flow from fluid k to the interface in cell i, W/m3."""
        return self.ai*self.H[k]*(self.T[k][i] - self.Ti)

    def L(self, i):
        """Latent heat used in cell i (adjusted with adjust true)."""
        if not self.adjust:
            return self.L0
        if self.m[i] > 0:
            return self.L0 - (self.h('liquid', self.T['liquid'][i])
                              - self.h('liquid', self.Ti))
        if self.m[i] < 0:
            return self.L0 + (self.h('vapour', self.T['vapour'][i])
                              - self.h('vapour', self.Ti))
        return self.L0

    def mFormula(self, i):
        """heatDriven conductionLimited, with the sign of the written m for
        the adjustment, and the block of limitMassTransfer."""
        m = (self.q('liquid', i) + self.q('vapour', i))/self.L(i)
        if m < 0 and self.alpha['vapour'][i] <= 0:
            return 0.0
        if m > 0 and self.alpha['liquid'][i] <= 0:
            return 0.0
        return m

    def balance(self):
        """Terms of E_out - E_in = P + Q_cond + Q_adj + Q_b."""
        E = 0.0
        for k in FLUIDS:
            E += (self.flow[(k, 'left')]*(self.h(k, self.Tin[k]) + self.Hf[k])
                  + self.flow[(k, 'right')]*(self.h(k, self.T[k][-1])
                                             + self.Hf[k]))
        P = self.alphas*self.q3*len(self.heater)*self.V
        Qcond = sum(self.alphaIn[k]*self.mu[k]/self.Pr[k]*self.A*2/self.dx
                    *self.cp[k]*(self.Tin[k] - self.T[k][0]) for k in FLUIDS)
        Qadj = 0.0
        if not self.adjust:
            for i in range(self.n):
                d = 'liquid' if self.m[i] > 0 else 'vapour'
                Qadj += abs(self.m[i])*(self.h(d, self.Ti)
                                        - self.h(d, self.T[d][i]))*self.V
        Qb, nb = 0.0, 0
        for i in range(self.n):
            if abs(self.m[i]) <= DMDT_MIN:
                nb += 1
                Qb += (self.m[i]*self.L(i)
                       - self.q('liquid', i) - self.q('vapour', i))*self.V
        return E, P, Qcond, Qadj, Qb, nb

    def cutoffLoss(self):
        """Estimate of the heat lost by the cutoff: the heat the structure
        gives to the vapour, a_w (1 - f) H_w (T_s - T_v) with the reset
        T_v = T_i, in the heater cells below thermoResidualAlpha."""
        Q = 0.0
        for i in self.heater:
            if self.alpha['vapour'][i]/(1 - self.alphas) <= self.tv:
                Q -= (self.aw*(1 - self.f)*self.Hw['vapour']
                      * (self.Ts[i] - self.T['vapour'][i])*self.V)
        return Q


checks = v.Checks('Energy balance of a boiling channel, twoPhase')

for name in ('twoPhaseInlet', 'adjustFalse', 'liquidInlet', 'cutoff'):
    run = Run(f'run/{name}')
    E, P, Qcond, Qadj, Qb, nb = run.balance()
    mIn = -sum(run.flow[(k, 'left')] for k in FLUIDS)
    mOut = sum(run.flow[(k, 'right')] for k in FLUIDS)
    vapOut = run.flow[('vapour', 'right')] + run.flow[('vapour', 'left')]
    gen = sum(run.m)*run.V
    print(f'\n{name} (time {run.t}): P = {P:.10g} W, inlet mass flow '
          f'{mIn:.10g} kg/s, vapour generation {gen:.10g} kg/s, '
          f'adjust {"true" if run.adjust else "false"}, '
          f'{"cutoff" if run.cutoff else "source"}\n')
    print(f'{"cell":>4} {"alpha_v":>10} {"T_l [K]":>12} {"T_v [K]":>12} '
          f'{"m [kg/m3/s]":>14} {"m rel.diff":>10} {"T_s [K]":>12}')
    errM, errS, errQ = 0.0, 0.0, 0.0
    mMax = max(abs(x) for x in run.m)
    for i in range(run.n):
        mRef = run.mFormula(i)
        errM = max(errM, abs(run.m[i] - mRef)/mMax)
        ts = ''
        if i in run.heater:
            Tw = run.Ts[i]
            src = run.aw*(run.f*run.Hw['liquid']*(Tw - run.T['liquid'][i])
                          + (1 - run.f)*run.Hw['vapour']
                          * (Tw - run.T['vapour'][i]))
            errS = max(errS, abs(src/(run.alphas*run.q3) - 1))
            errQ = max(errQ, abs(run.aw*run.qw[i]/(run.alphas*run.q3) - 1))
            ts = f'{Tw:>12.6f}'
        print(f'{i:>4} {run.alpha["vapour"][i]:>10.3e} '
              f'{run.T["liquid"][i]:>12.6f} {run.T["vapour"][i]:>12.6f} '
              f'{run.m[i]:>14.6e} {abs(run.m[i] - mRef)/mMax:>10.1e} {ts}')
    rest = (E - P - Qcond - Qadj - Qb)/P
    print(f'\nE_out - E_in = {E:.12g} W; P = {P:.12g} W; Q_cond = '
          f'{Qcond:.6e} W ({Qcond/P:.3e} P); Q_adj = {Qadj:.6e} W '
          f'({Qadj/P:.3e} P); Q_b = {Qb:.6e} W ({Qb/P:.3e} P, {nb} cells '
          f'with |m| <= {DMDT_MIN}); remainder {rest:.3e} P')
    print(f'largest change over the last {float(run.t) - float(run.tPrev):g}'
          f' s: {run.change:.3e}')

    if name == 'cutoff':
        est = run.cutoffLoss()
        print(f'cutoff: E_out - E_in - P - Q_cond - Q_b = {rest*P:.6e} W '
              f'({rest:.4e} P); estimate {est:.6e} W ({est/P:.4e} P), '
              'no tolerance')
        checks.add(f'{name}: mass out - in, rel. to the inflow',
                   (mOut - mIn)/mIn, 0, TOL)
        checks.add(f'{name}: change over the last 5 s', run.change, 0, 1e-8)
        continue

    checks.add(f'{name}: energy (E_out - E_in - P - Q) / P', rest, 0, TOL)
    if name == 'adjustFalse':
        # The energy of adjust false is the term that closes the balance:
        # without it the balance fails by more than 1e-3 P
        checks.add_minimum(f'{name}: -Q_adj / P (adjust false)', -Qadj/P,
                           1e-3)
    elif name == 'liquidInlet':
        # Known source: the subcooled liquid of the cells without vapour
        # gains a_i H_l (T_i - T_l) with no phase change
        checks.add_minimum(f'{name}: Q_b / P (cells without vapour)', Qb/P,
                           0.1)
    else:
        checks.add(f'{name}: cells with |m| <= 1e-2', nb, 0, 0)
    checks.add(f'{name}: conduction through the inlet / P', abs(Qcond)/P,
               0, 1e-5)
    checks.add(f'{name}: vapour out - in - sum m V, rel.', (vapOut - gen)/gen,
               0, TOL)
    checks.add(f'{name}: mass out - in, rel. to the inflow',
               (mOut - mIn)/mIn, 0, TOL)
    checks.add(f'{name}: m against heatDriven, max rel.diff', errM, 0, TOL)
    checks.add(f'{name}: structure balance, max rel.diff', errS, 0, TOL)
    checks.add(f'{name}: a_w q_w = alpha_s q\'\'\', max rel.diff', errQ, 0,
               TOL)
    checks.add(f'{name}: power printed by fixedPower',
               last_power(f'{run.case}/log.GeN-Foam'), P, 1e-12,
               relative=True)
    checks.add(f'{name}: T.interface - T_sat, max [K]',
               max(abs(x - run.Ti) for x in run.Tint), 0, 0)
    checks.add(f'{name}: change over the last 5 s', run.change, 0, 1e-8)

sys.exit(checks.report())
