"""
Checks of the powerOffCriterion case (run by Allrun).

Usage: python3 check.py (the runs run/uninterrupted, run/restartInDelay,
run/restartAfterOff and run/heatedPin)

Reference, fixed before the runs, from the documented behaviour of
fieldValueThreshold (powerOffCriterionFieldValue.yaml) and of fixedPower:
- fixedPower evaluates the criterion at each update of its temperature,
  after the energy solve (one outer iteration: once per time step, at the
  new time t_n), and with the power off it heats with a power density of
  zero from that update on;
- the criterion is met when the maximum of T over the mesh, the inlet face
  included, is at or above the threshold (600 K); the delay (0.105 s)
  counts the time during which it has been met without interruption, and
  restarts if it is lost before the delay has elapsed; once off, the power
  stays off; the time since which the criterion is met and the power-off
  state are written in <time>/uniform/powerOffCriterion.<name> and read
  back on a restart;
- without heat transfer the structure temperature rises by
  q''' dt/(rho c_p) = 1 K in each time step with the power on: it counts
  them.
check.py replays this sequence with the inlet temperature of the table of
0/fluidRegion/T and the cell temperature of the discrete energy balance
T_n = (C T_n-1 + (M + D) T_in,n)/(C + M + D), C = alpha rho c_p V/dt,
M = rho alpha U A c_p, D = alpha kappa A/(dx/2) (the cell temperature
follows the inlet within 1 % of a step in one time step). The inlet is at
700 K from 0.50 to 0.54 s (5 steps, 0.04 s, shorter than the delay) and
from 1.00 to 1.49 s: the delay restarts at 1.00 s and the power goes off
at 1.11 s (the first step with t >= 1.105 s), so that the structure
temperature is 500 + 100 min(t, 1.10) K. A delay counted from the first
crossing would switch the power off at 1.00 s, a criterion that does not
latch would let the power come back at 1.50 s, and a restart that lost the
state would switch it off at 1.17 s (from 1.05 s) or turn it on again (from
1.6 s). Tolerances: temperatures 1e-10 K, times 1e-9 s, power density
exact (0 or the input value).

run/heatedPin: a heatedPin structure heats with its own power density
(powerDensity.heatedPin), which the criterion must set to zero. With
timeThreshold at 0.505 s the power goes off at the update of t = 0.51 s;
without heat transfer the average pin temperature rises by 1 K per time
step (the ring areas sum to the pin cross-section), so that
Tav.heatedPin = 500 + 100 min(t, 0.50) K. Earlier versions zeroed only the
power density of the neutronics, and the pin reached 600 K at 1 s.
Tolerances: 1e-9 K, power density exact.
"""

import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

TOL_T, TOL_TIME = 1e-10, 1e-9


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
    return m[0]


def times(case):
    return sorted((d for d in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
                  key=float)


def interpolate(table, t):
    for (t0, v0), (t1, v1) in zip(table, table[1:]):
        if t0 <= t <= t1:
            return v0 + (v1 - v0)*(t - t0)/(t1 - t0)
    raise ValueError(f'time {t} outside the table')


def power_off_lines(log):
    """(time, met since) of every 'Power off' line of a log."""
    with open(log) as f:
        return [(float(a), float(b)) for a, b in re.findall(
            r'Power off at t = (\S+) s \(criterion on \S+ met since t = '
            r'(\S+) s\)', f.read())]


def state(case, t):
    """criterionMet, criterionMetSince, powerOff written at time t, or None
    if the file does not exist."""
    path = f'{case}/{t}/fluidRegion/uniform/' \
        'powerOffCriterion.powerOffCriterionModel'
    if not os.path.exists(path):
        return None
    return (v.read_scalar(path, 'criterionMet'),
            v.read_scalar(path, 'criterionMetSince'),
            v.read_scalar(path, 'powerOff'))


# * * * * * * * * * * * * * * * Inputs and reference * * * * * * * * * * * * #

case0 = 'run/uninterrupted'
phase = uncommented(f'{case0}/constant/fluidRegion/phaseProperties')
power = block(block(block(phase, 'structureProperties'), 'heater'),
              'powerModel')
crit = block(power, 'powerOffCriterionModel')
assert entry(crit, 'fieldOperation') == 'max'
assert entry(crit, 'criterion') == 'valueAboveThreshold'
threshold, delay = float(entry(crit, 'threshold')), float(entry(crit,
                                                                 'timeDelay'))
q3 = float(entry(power, 'powerDensity'))
rhoCp = float(entry(power, 'rho'))*float(entry(power, 'Cp'))
Ts0 = float(entry(power, 'T'))
alphas = float(entry(block(block(phase, 'structureProperties'), 'heater'),
                     'volumeFraction'))
alpha = 1 - alphas
props = f'{case0}/constant/fluidRegion/thermophysicalProperties'
rho, cp = v.read_scalar(props, 'rho'), v.read_scalar(props, 'Cp')
kappa = cp*v.read_scalar(props, 'mu')/v.read_scalar(props, 'Pr')
dt = v.read_scalar(f'{case0}/system/controlDict', 'deltaT')
tEnd = v.read_scalar(f'{case0}/system/controlDict', 'endTime')
U = v.read_field(f'{case0}/0/fluidRegion/U')
U = U[0] if isinstance(U, tuple) else U[0][0]
with open(f'{case0}/0/fluidRegion/T') as f:
    text = re.sub(r'//[^\n]*', ' ', f.read())
rows = re.search(r'uniformValue\s+table\s*\(((?:\s*\([^()]*\))*)\s*\)', text)
table = [tuple(float(x) for x in r.split())
         for r in re.findall(r'\(([^()]*)\)', rows.group(1))]
T0 = v.read_field(f'{case0}/0/fluidRegion/T')
dx, A = 0.01, 0.1*0.1      # one cell (blockMeshDict)
V = dx*A
C, M, D = alpha*rho*cp*V/dt, rho*alpha*U*A*cp, alpha*kappa*A/(dx/2)

nSteps = round(tEnd/dt)
T = T0
met, since, off = False, None, False
TsRef, onRef = {0: Ts0}, {}
tOff = None
for n in range(1, nSteps + 1):
    t = n*dt
    Tin = interpolate(table, t)
    T = (C*T + (M + D)*Tin)/(C + M + D)
    if not off:
        if max(Tin, T) >= threshold:
            if not met:
                met, since = True, t
            if t >= since + delay - 1e-12:
                off, tOff, tSince = True, t, since
        else:
            met = False
    onRef[n] = not off
    TsRef[n] = TsRef[n - 1] + (0 if off else q3*dt/rhoCp)
print(f'Reference: power off at t = {tOff:.6g} s (criterion met since '
      f'{tSince:.6g} s), structure temperature at the end '
      f'{TsRef[nSteps]:.10g} K')

checks = v.Checks('Power-off criterion fieldValueThreshold, onePhase')


def Ts_at(case, t):
    return v.read_field(f'{case}/{t}/fluidRegion/T.fixedPower')


# * * * * * * * * * * * * * * * Uninterrupted run  * * * * * * * * * * * * * #

case = case0
written = times(case)
errTs = errPower = 0.0
print(f'\n{"t [s]":>6} {"T_s [K]":>14} {"reference":>10} '
      f'{"power density":>14}')
for t in written:
    n = round(float(t)/dt)
    Ts = Ts_at(case, t)
    pd = v.read_field(f'{case}/{t}/fluidRegion/powerDensity.fixedPower')
    errTs = max(errTs, abs(Ts - TsRef[n]))
    errPower = max(errPower, abs(pd - (q3 if onRef[n] else 0.0)))
    print(f'{t:>6} {Ts:>14.10f} {TsRef[n]:>10.4f} {pd:>14.6g}')

checks.add('uninterrupted: T_s at 1 s (first crossing shorter than the '
           'delay) [K]', Ts_at(case, 1), TsRef[round(1/dt)], TOL_T)
checks.add('uninterrupted: T_s at 1.1 s (power on until the delay '
           'elapsed) [K]', Ts_at(case, 1.1), TsRef[round(1.1/dt)], TOL_T)
checks.add('uninterrupted: T_s at 2 s (latched below the threshold) [K]',
           Ts_at(case, 2), TsRef[nSteps], TOL_T)
checks.add('uninterrupted: T_s at all written times, max diff [K]', errTs,
           0, TOL_T)
checks.add('uninterrupted: power density at all written times, max diff',
           errPower, 0, 0)
lines = power_off_lines(f'{case}/log.GeN-Foam')
checks.add('uninterrupted: number of "Power off" messages', len(lines), 1, 0)
checks.add('uninterrupted: time of the power-off [s]',
           lines[0][0] if lines else float('nan'), tOff, TOL_TIME)
checks.add('uninterrupted: criterion met since [s]',
           lines[0][1] if lines else float('nan'), tSince, TOL_TIME)
s = state(case, 0.55)
checks.add('uninterrupted: state at 0.55 s, criterionMet (lost)',
           s[0] if s else float('nan'), 0, 0)
s = state(case, 1.05)
checks.add('uninterrupted: state at 1.05 s, criterionMetSince [s]',
           s[1] if s else float('nan'), tSince, TOL_TIME)
checks.add('uninterrupted: state at 1.05 s, powerOff',
           s[2] if s else float('nan'), 0, 0)
s = state(case, 2)
checks.add('uninterrupted: state at 2 s, powerOff',
           s[2] if s else float('nan'), 1, 0)

# * * * * * * * * * * * * * * * * * Restarts * * * * * * * * * * * * * * * * #

case = 'run/restartInDelay'
checks.add('restartInDelay (from 1.05 s): T_s at 2 s [K]', Ts_at(case, 2),
           TsRef[nSteps], TOL_T)
lines = power_off_lines(f'{case}/log.GeN-Foam')
checks.add('restartInDelay: number of "Power off" messages', len(lines), 1,
           0)
checks.add('restartInDelay: time of the power-off [s]',
           lines[0][0] if lines else float('nan'), tOff, TOL_TIME)

case = 'run/restartAfterOff'
checks.add('restartAfterOff (from 1.6 s): T_s at 2 s [K]', Ts_at(case, 2),
           TsRef[nSteps], TOL_T)
checks.add('restartAfterOff: number of "Power off" messages',
           len(power_off_lines(f'{case}/log.GeN-Foam')), 0, 0)
s = state(case, 2)
checks.add('restartAfterOff: state at 2 s, powerOff',
           s[2] if s else float('nan'), 1, 0)

# * * * * * * * * * * * * * * * * heatedPin  * * * * * * * * * * * * * * * * #

case = 'run/heatedPin'
tTrip = 0.505
errTav = errPower = 0.0
for t in times(case):
    n = round(float(t)/dt)
    on = n*dt < tTrip
    Tav = v.read_field(f'{case}/{t}/fluidRegion/Tav.heatedPin')
    pd = v.read_field(f'{case}/{t}/fluidRegion/powerDensity.heatedPin')
    errTav = max(errTav, abs(Tav - (Ts0 + q3/rhoCp*min(n, 50)*dt)))
    errPower = max(errPower, abs(pd - (q3 if on else 0.0)))
checks.add('heatedPin: Tav at 1 s (power off from 0.51 s) [K]',
           v.read_field(f'{case}/1/fluidRegion/Tav.heatedPin'),
           Ts0 + q3/rhoCp*0.5, 1e-9)
checks.add('heatedPin: Tav at all written times, max diff [K]', errTav, 0,
           1e-9)
checks.add('heatedPin: power density at all written times, max diff',
           errPower, 0, 0)
with open(f'{case}/log.GeN-Foam') as f:
    offs = re.findall(r'Power off at t = (\S+) s', f.read())
checks.add('heatedPin: number of "Power off" messages', len(offs), 1, 0)
checks.add('heatedPin: time of the power-off [s]',
           float(offs[0]) if offs else float('nan'), 0.51, TOL_TIME)

sys.exit(checks.report())
