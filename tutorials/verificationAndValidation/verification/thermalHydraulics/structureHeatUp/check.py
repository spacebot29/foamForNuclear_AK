"""
Checks of the structureHeatUp case (run by Allrun).

Usage: python3 check.py (the runs run/dt0.1, run/dt0.05, run/dt0.025,
run/noTransfer, run/noTransferOuter3, run/profile and run/profileRestart)

Model, from powerModels/fixedPower as coded (guide,
thermalHydraulics/formulation.rst): in each cell of its zone, fixedPower
updates the structure temperature T_s after each energy solve by one
implicit-Euler step of
    alpha_s rho c_p dT_s/dt = alpha_s q''' - a H (T_s - T*),
with T* the fluid temperature before the energy solve, alpha_s the
structure volume fraction, q''' the powerDensity (per unit volume of
structure), a the volumetricArea and H the heat-transfer coefficient (here
type constant). The fluid enthalpy is held by the fvOptions constraint at
h = c_p (T_f - T_std) (hConst, T_std = 298.15 K), so that T* = T_f in every
outer iteration and every cell is the same lumped model, with
    tau = alpha_s rho c_p/(a H) = 1 s,   T_ss = T_f + alpha_s q'''/(a H) = 600 K.
References, fixed before the runs:
- implicit Euler with time step dt, after n steps:
      T_s^n = T_ss + (T_s^0 - T_ss) (1 + dt/tau)^-n,
  which the code computes to round-off: tolerance 1e-12 of T_ss - T_s^0
  (1e-10 K; the round-off of 80 updates near 600 K is about 1e-13 K);
- exact solution T_ss + (T_s^0 - T_ss) exp(-t/tau): at t = tau the error of
  implicit Euler is -1.766, -0.901 and -0.455 K with dt = 0.1, 0.05 and
  0.025 s, observed orders 0.971 and 0.985 (from the formula above):
  tolerance 0.05 on the order 1;
- heat flux to the fluid (field heatFlux.structure) H (T_s - T_f), relative
  tolerance 1e-10;
- fluid temperature T_f in every cell, tolerance 1e-10 K;
- total power printed by fixedPower, alpha_s q''' V, relative tolerance
  1e-12;
- without heat transfer (H = 0, fluid not constrained, at rest between
  adiabatic walls): T_s = T_s^0 + q''' t/(rho c_p), 100 K/s, exact for
  implicit Euler (tolerance 1e-12 of the rise), and the fluid keeps its
  initial temperature (tolerance 1e-10 K); the same with three outer
  iterations per time step (the structure is updated from the temperature
  of the start of the step in every outer iteration);
- power time profile (run/profile, time step 0.1 s, to 2 s, written at
  every step): with powerTimeProfile P, fixedPower sets at each time step
  q'''(t) = q'''(t - dt) P(t)/P(t - dt), from the old-time power density,
  so that q'''_n = q'''_0 P(t_n)/P(0), with q'''_0 the input powerDensity;
  the table ((0 2) (0.5 2) (1 4) (1.25 3) (2 1)) is interpolated linearly,
  so that q''' is 4e8 W/m3 to 0.5 s, 8e8 W/m3 at 1 s and 2e8 W/m3 at 2 s.
  P(0) = 2 tells this scaling apart from q''' = q'''_0 P(t) (twice the
  power). The structure temperature is then the implicit-Euler recursion
      T_s^n = (a H T_f + alpha_s q'''_n + C/dt T_s^n-1)/(C/dt + a H),
  C = alpha_s rho c_p, computed here (553.97 K at 0.7 s, 594.79 K at
  2 s): tolerance 1e-12 of T_ss - T_s^0 = 100 K, as above; the written
  powerDensity.fixedPower equals q'''_n (relative tolerance 1e-12) and the
  power printed at 2 s alpha_s q'''(2 s) V (1e-12);
- restart (run/profileRestart: the same run stopped at 0.7 s, during the
  rise of the profile, and restarted from its written time): the first
  time step after the restart ends at 0.8 s, and T_s and the power density
  at each written time from 0.8 to 2 s equal those of run/profile (relative
  tolerance 1e-12; the fields are written with 17 digits, so that the
  restart reads them exactly) and the recursion above. A restart that
  took the input powerDensity instead of the written one as q'''(0.7 s)
  would end at 572.17 K.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

T_STD = 298.15      # OpenFOAM's standard temperature, origin of hConst

runs = {'dt0.1': 0.1, 'dt0.05': 0.05, 'dt0.025': 0.025}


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


def cells(value, n):
    """A field read by read_field as a list of n values."""
    return [value]*n if isinstance(value, float) else value


def last_power(log):
    with open(log) as f:
        found = re.findall(r'Total power in fixedPower model for region '
                           r'heater = (\S+) W', f.read())
    return float(found[-1])


def inputs(case):
    phase = uncommented(f'{case}/constant/fluidRegion/phaseProperties')
    heater = block(block(phase, 'structureProperties'), 'heater')
    power = block(heater, 'powerModel')
    htc = block(block(phase, 'heatTransferModels'), 'heater')
    assert re.search(r'type\s+constant\s*;', htc)
    props = f'{case}/constant/fluidRegion/thermophysicalProperties'
    return dict(alphas=entry(heater, 'volumeFraction'),
                a=entry(power, 'volumetricArea'),
                q=entry(power, 'powerDensity'),
                T0=entry(power, 'T'),
                rhoCp=entry(power, 'rho')*entry(power, 'Cp'),
                H=entry(htc, 'value'),
                cp=v.read_scalar(props, 'Cp'),
                V=0.1*0.1*1.0)     # volume of the channel (blockMeshDict)


checks = v.Checks('Heat-up of a fixedPower structure, onePhase')

# * * * * * * * * * * * * * * Heat transfer to the fluid * * * * * * * * * * #

errors = {}
for name, dt in runs.items():
    case = f'run/{name}'
    p = inputs(case)
    Tf = T_STD + v.read_scalar(f'{case}/system/fluidRegion/fvOptions',
                               'h')/p['cp']
    tau = p['alphas']*p['rhoCp']/(p['a']*p['H'])
    Tss = Tf + p['alphas']*p['q']/(p['a']*p['H'])
    dTss = Tss - p['T0']
    assert abs(dt - v.read_scalar(f'{case}/system/controlDict',
                                  'deltaT')) < 1e-15
    print(f'\n{name}: tau = {tau:.10g} s, T_f = {Tf:.12g} K, '
          f'T_ss = {Tss:.12g} K\n')
    print(f'{"t [s]":>6} {"T_s [K]":>20} {"implicit Euler [K]":>20} '
          f'{"exact [K]":>20}')
    errFlux = errTf = 0.0
    for t in times(case):
        n = round(float(t)/dt)
        region = f'{case}/{t}/fluidRegion'
        Ts = cells(v.read_field(f'{region}/T.fixedPower'), 4)
        T = cells(v.read_field(f'{region}/T'), 4)
        qw = cells(v.read_field(f'{region}/heatFlux.structure'), 4)
        disc = Tss + (p['T0'] - Tss)*(1 + dt/tau)**(-n)
        exact = Tss + (p['T0'] - Tss)*math.exp(-float(t)/tau)
        print(f'{t:>6} {Ts[0]:>20.14f} {disc:>20.14f} {exact:>20.14f}')
        checks.add(f'{name}: T_s at {t} s, max over cells', max(
            abs(x - disc) for x in Ts)/dTss, 0, 1e-12)
        errFlux = max(errFlux, max(abs(f - p['H']*(x - Tf))/(p['H']*(x - Tf))
                                   for f, x in zip(qw, Ts)))
        errTf = max(errTf, max(abs(x - Tf) for x in T))
        if abs(float(t) - tau) < 1e-12:
            errors[dt] = Ts[0] - exact
    checks.add(f'{name}: heat flux H (T_s - T_f), max rel.diff', errFlux,
               0, 1e-10)
    checks.add(f'{name}: fluid temperature - T_f [K], max', errTf, 0, 1e-10)
    checks.add(f'{name}: power printed by fixedPower',
               last_power(f'{case}/log.GeN-Foam'),
               p['alphas']*p['q']*p['V'], 1e-12, relative=True)

# Every run must have a written time at t = tau: an input that moves tau off
# the written times would otherwise drop runs from the order checks
assert len(errors) == len(runs), sorted(errors)
dts = sorted(errors, reverse=True)
print('\nError against the exact solution at t = tau: '
      + ', '.join(f'dt {dt}: {errors[dt]:.6g} K' for dt in dts))
for coarse, fine in zip(dts, dts[1:]):
    checks.add(f'observed order in dt, {coarse}/{fine} s',
               v.observed_order(errors[coarse], errors[fine], coarse/fine),
               1.0, 0.05)

# * * * * * * * * * * * * * * No heat transfer  * * * * * * * * * * * * * * * #

# run/noTransfer with one outer iteration, run/noTransferOuter3 with three:
# the structure is updated after each energy solve, from the temperature of
# the start of the time step, so that the outer iterations give the same rise
for name in ('noTransfer', 'noTransferOuter3'):
    case = f'run/{name}'
    p = inputs(case)
    assert p['H'] == 0 and not os.path.exists(f'{case}/system/fluidRegion/fvOptions')
    outer = entry(block(uncommented(f'{case}/system/fluidRegion/fvSolution'),
                        'PIMPLE'), 'nOuterCorrectors')
    assert outer == (3 if name.endswith('3') else 1), (case, outer)
    Tf0 = v.read_field(f'{case}/0/fluidRegion/T')
    errTf = 0.0
    for t in times(case):
        region = f'{case}/{t}/fluidRegion'
        Ts = cells(v.read_field(f'{region}/T.fixedPower'), 4)
        T = cells(v.read_field(f'{region}/T'), 4)
        rise = p['q']*float(t)/p['rhoCp']
        checks.add(f'{name}: T_s at {t} s, max over cells', max(
            abs(x - p['T0'] - rise) for x in Ts)/rise, 0, 1e-12)
        errTf = max(errTf, max(abs(x - Tf0) for x in T))
    checks.add(f'{name}: fluid temperature change [K], max', errTf, 0, 1e-10)

# * * * * * * * * * * * * * * Power time profile * * * * * * * * * * * * * * #


def profile(case):
    """Points (t, P) of the table of the powerTimeProfile."""
    phase = uncommented(f'{case}/constant/fluidRegion/phaseProperties')
    prof = block(block(block(block(phase, 'structureProperties'), 'heater'),
                       'powerModel'), 'powerTimeProfile')
    assert re.search(r'type\s+table\s*;', prof)
    assert not re.search(r'startTime', prof)
    body = prof[re.search(r'table\s+table\s*\(', prof).end():]
    return [(float(x), float(y)) for x, y in
            re.findall(r'\(\s*([^()\s]+)\s+([^()\s]+)\s*\)', body)]


def interpolate(table, x):
    """Linear interpolation in a table, x within its range."""
    assert table[0][0] <= x <= table[-1][0] + 1e-12, (x, table)
    for (x0, y0), (x1, y1) in zip(table, table[1:]):
        if x <= x1 + 1e-12:
            return y0 + (y1 - y0)*(x - x0)/(x1 - x0)


def first_step(log):
    with open(log) as f:
        return float(re.search(r'^Time = (\S+)', f.read(), flags=re.M)
                     .group(1))


fields = {}
for name in ('profile', 'profileRestart'):
    case = f'run/{name}'
    p = inputs(case)
    P = profile(case)
    dt = v.read_scalar(f'{case}/system/controlDict', 'deltaT')
    Tf = T_STD + v.read_scalar(f'{case}/system/fluidRegion/fvOptions',
                               'h')/p['cp']
    C = p['alphas']*p['rhoCp']
    dTss = p['alphas']*p['q']/(p['a']*p['H'])
    # Implicit-Euler recursion with the power density of the profile
    ref, Ts, q = {}, p['T0'], p['q']
    for n in range(1, round(2/dt) + 1):
        q = p['q']*interpolate(P, n*dt)/interpolate(P, 0)
        aH = p['a']*p['H']
        Ts = (aH*Tf + p['alphas']*q + C/dt*Ts)/(C/dt + aH)
        ref[n] = (Ts, q)
    errT = errQ = 0.0
    fields[name] = {}
    for t in times(case):
        n = round(float(t)/dt)
        region = f'{case}/{t}/fluidRegion'
        T = cells(v.read_field(f'{region}/T.fixedPower'), 4)
        Q = cells(v.read_field(f'{region}/powerDensity.fixedPower'), 4)
        fields[name][n] = (T, Q)
        errT = max(errT, max(abs(x - ref[n][0]) for x in T)/dTss)
        errQ = max(errQ, max(abs(x - ref[n][1]) for x in Q)/ref[n][1])
    print(f'\n{name}: {len(fields[name])} written times, T_s '
          f'{fields[name][7][0][0]:.14f} K at 0.7 s (recursion '
          f'{ref[7][0]:.14f}), {fields[name][20][0][0]:.14f} K at 2 s '
          f'(recursion {ref[20][0]:.14f})')
    assert len(fields[name]) == 20
    checks.add(f'{name}: T_s - implicit Euler, max over times and cells '
               f'/ (T_ss - T_s^0)', errT, 0, 1e-12)
    checks.add(f'{name}: powerDensity.fixedPower - q0 P(t)/P(0), max rel.',
               errQ, 0, 1e-12)
    checks.add(f'{name}: power printed by fixedPower at 2 s',
               last_power(f'{case}/log.GeN-Foam.2'),
               p['alphas']*ref[20][1]*p['V'], 1e-12, relative=True)

checks.add('profileRestart: end of the first time step after the restart '
           '[s]', first_step('run/profileRestart/log.GeN-Foam.2'), 0.8,
           1e-12)
errT = errQ = 0.0
for n in range(8, 21):
    (T, Q), (Tr, Qr) = fields['profile'][n], fields['profileRestart'][n]
    errT = max(errT, max(abs(a - b)/b for a, b in zip(Tr, T)))
    errQ = max(errQ, max(abs(a - b)/b for a, b in zip(Qr, Q)))
checks.add('profileRestart - profile: T_s from 0.8 to 2 s, max rel.', errT,
           0, 1e-12)
checks.add('profileRestart - profile: powerDensity.fixedPower, max rel.',
           errQ, 0, 1e-12)

sys.exit(checks.report())
