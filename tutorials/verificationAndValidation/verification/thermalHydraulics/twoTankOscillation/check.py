"""
Checks of the twoTankOscillation case (run by Allrun).

Usage: python3 check.py (the runs run/dt0.02, run/dt0.01, run/restart and
run/drag)

References and tolerances, fixed before the runs, from the lumped model of
the case and from the equations of onePhase and pressureTank as coded
(pEqnf_1p.H, pressureTankFvPatchScalarField.C).

Lumped model. A horizontal pipe of length L and flow area A_p joins two
tanks of areas A_1 and A_2, with free-surface levels h_1 and h_2 above the
pipe axis and the same gas pressure p0. pressureTank sets at each opening
the hydrostatic pressure p0 + rho |g| h (in p_rgh: p0 + rho (|g| h - ghf)),
without the dynamic pressure. For a liquid of constant density, without
friction, the velocity U in the pipe is uniform and
    rho L dU/dt = rho |g| (h_1 - h_2),
    A_1 dh_1/dt = -A_p U,  A_2 dh_2/dt = A_p U,
so that eta = h_1 - h_2 oscillates with
    omega^2 = |g| A_p (1/A_1 + 1/A_2)/L,   T_0 = 2 pi/omega.
With a linear drag K_d U per unit volume, eta'' + 2 gamma eta' +
omega^2 eta = 0 with gamma = K_d/(2 rho): decay rate gamma and period
T_d = 2 pi/sqrt(omega^2 - gamma^2). Here omega = 2.7125 rad/s (T_0 =
2.3164 s), eta_0 = 2 mm and the amplitude of U is 7.2 mm/s: the dynamic
pressure rho U^2/2, which the condition leaves out, is at most 0.026 Pa,
0.13 % of the initial level difference rho |g| eta_0 = 19.6 Pa.
K_d = 32 mu/D_h^2 (f = 64/Re, drag/phaseProperties) = 320 kg/(m3 s),
gamma = 0.16 1/s.

Discrete scheme. faceCentered momentum: for a uniform velocity the face
momentum equation of every face reduces to
    rho (U^n+1 - U^n)/dt + K_d U^n+1 = -(dp/dx)
(convection and viscous terms cancel, gravity has no component along the
pipe), and the pressure gradients of the faces add up to the pressure
difference of the two patches over L. pressureTank advances the tank mass
with the mass flux alphaRhoPhi, which onePhase updates once per outer
iteration from the flux of the previous one: with one outer iteration per
time step the levels at t^n+1 use the flux of t^n,
    M_i^n+1 = M_i^n -+ dt rho A_p U^n,  h_i = M_i/(rho A_i),
    U^n+1 = (U^n + dt |g| (h_1 - h_2)^n+1/L)/(1 + K_d^n dt/rho),
explicit Euler for the levels and implicit Euler for the velocity
(semi-implicit or symplectic Euler, amplitude conserved without drag).
K_d^n is computed from U^n: zero in the first time step (U = 0), K_d after.
check.py iterates this recurrence. Its period is
T = pi dt/asin(omega dt/2), shorter than T_0 by (omega dt)^2/24 (1.23e-4
with dt = 0.02 s, 3.07e-5 with 0.01 s); with the drag, from the
eigenvalues r exp(+-i phi) of one step, r^2 = 1/(1 + c),
cos(phi) = (2 + c - (omega dt)^2)/(2 sqrt(1 + c)), c = 2 gamma dt: decay
rate -ln(r)/dt, 1.60e-3 below gamma, and period 2 pi dt/phi, 7.66e-4 above
T_d, with dt = 0.01 s (first order, from the implicit drag).

Measurements. eta^n from the tank masses that pressureTank prints at every
time step (printed in time step n+1 for t^n, 17 digits with writePrecision
17). Period: from the first and the last zero crossings of eta (linear
interpolation between time steps, error below 1e-6 of the period here),
T = 2 (t_last - t_first)/(number of crossings - 1), over 4 periods. Decay
rate: least-squares slope of ln|eta| at the extremes (parabola through
three time steps).

Checks:
- dt0.02, dt0.01, drag: eta^n against the recurrence at every time step,
  tolerance 1e-7 eta_0 (pressure correctors converged to Courant^4, about
  1e-10 of the change of U in a time step; round-off 1e-13 eta_0);
- dt0.02, dt0.01: period against T_0, tolerance twice the error of the
  scheme, (omega dt)^2/12 (relative); observed order of the period error
  between the two time steps, 2 +- 0.1;
- drag: decay rate against gamma and period against T_d, tolerances twice
  the errors of the scheme (relative 3.2e-3 and 1.5e-3);
- dt0.01, drag, restart: total liquid mass, the masses of the two tanks
  plus the content of the pipe rho (1 - alpha_s) A_p L (constant density),
  at every time step against the initial one, relative tolerance 1e-12
  (round-off of about 2000 additions to masses of 10 to 20 kg, below
  1e-14 each);
- dt0.01: totalMass written in p_rgh for each tank equal to the mass
  printed for the same time (relative 1e-15): a restart reads it back;
- dt0.01: static pressure p written on each tank patch against
  p0 + rho |g| level, with the level written by the condition, at every
  written time (1e-6 Pa; the pipe axis is at y = 1 m, so that ghf =
  -9.81 m2/s2 enters p_rgh);
- restart, continued from 5.5 s of dt0.01 (eta and U both about 0.7 of
  their amplitudes): eta^n at every time step to 10 s against dt0.01,
  tolerance 1e-10 eta_0, and U at 10 s, tolerance 1e-10 of its amplitude
  (all fields are written with 17 digits: the restart should repeat the
  uninterrupted run to round-off).

Setup changed after the first runs (references and tolerances unchanged).
These gave the relaxation factor 1 to all equations, as the other cases.
eta departed from the recurrence from the third time step on, by up to
1.6e-3 eta_0 (dt = 0.02 s) and 8.2e-4 eta_0 (0.01 s); the period errors
were -6.09e-5 and +8.6e-8 instead of -1.23e-4 and -3.07e-5 (opposite
signs, no order), and the amplitude grew by 1.1e-4 and 2.7e-5 over
4 periods. fvMatrix::relax, called by UEqn.relax() whenever U has a factor,
even 1, makes every cell diagonally dominant: in the cell at the inflow end
the upwind convection diagonal is zero (outflow face F, zeroGradient inflow
face -F, F the mass flux alphaRhoPhi when the matrix is built, that of
t^n-1), and relax raises it to 2 F with 2 F U^o added to the source, so
that the momentum equation of that cell gains 2 F (U - U^o). In
faceCentered this enters the faces of that cell through interpolate(A) and
interpolate(H): the pressure gradient on the boundary face and on the next
face exceeded that of the other faces by 2 F (U - U^o)/V and half of it
(6.10e-3 Pa/m in the third time step with dt = 0.02 s, as this term gives).
Over the pipe the term adds 2 U dt/L to the inertia: it vanishes at a
steady state and is of first order in dt in a transient. The runs now give
no relaxation factor.
"""

import math
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

L, Ap = 1.0, 0.1*0.1       # pipe (blockMeshDict)
TOL_DISCRETE, TOL_ORDER, TOL_MASS = 1e-7, 0.1, 1e-12
TOL_WRITTEN_MASS, TOL_P, TOL_RESTART = 1e-15, 1e-6, 1e-10
T_RESTART = 5.5


def uncommented(path):
    with open(path) as f:
        text = re.sub(r'/\*.*?\*/', ' ', f.read(), flags=re.S)
    return re.sub(r'//[^\n]*', ' ', text)


def patch_entry(path, patch, key):
    """Scalar entry 'key value;' of a patch dictionary of a field file."""
    text = uncommented(path)
    m = re.search(r'boundaryField\s*\{', text)
    body = re.search(r'(?:^|\s)"?' + re.escape(patch) + r'"?\s*\{([^{}]*)\}',
                     text[m.end():])
    if not body:
        raise ValueError(f'{path}: no patch {patch}')
    e = re.findall(r'(?:^|[\s;])' + re.escape(key) + r'\s+([^\s;]+)\s*;',
                   body.group(1))
    if len(e) != 1:
        raise ValueError(f'{path}: {len(e)} entries {key} in {patch}')
    return float(e[0])


def times(case):
    return sorted((d for d in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
                  key=float)


def log_masses(case):
    """{time: (M_1, M_2)} from the tank masses printed in the log: the
    masses printed in the time step that ends at t^n+1 are those of t^n."""
    with open(f'{case}/log.GeN-Foam') as f:
        text = f.read()
    steps = re.split(r'^Time = (\S+)\s*$', text, flags=re.M)
    out = {}
    for t, body in zip(steps[1::2], steps[2::2]):
        m1 = re.findall(r'Total mass in tank tank1: (\S+)', body)
        m2 = re.findall(r'Total mass in tank tank2: (\S+)', body)
        if len(m1) != 1 or len(m2) != 1:
            raise ValueError(f'{case}: {len(m1)}, {len(m2)} tank masses '
                             f'in the time step to {t}')
        out[float(t)] = (float(m1[0]), float(m2[0]))
    return out


def series(case, dt):
    """Times t^n and the masses (M_1, M_2) of t^n, from the log."""
    masses = log_masses(case)
    ts = sorted(masses)
    return [round(t - dt, 10) for t in ts], [masses[t] for t in ts]


def eta(M):
    return M[0]/(rho*A1) - M[1]/(rho*A2)


def recurrence(dt, n, Kd):
    """Tank masses of t^0 ... t^n of the discrete scheme (header)."""
    M1, M2, U = rho*A1*h1, rho*A2*h2, 0.0
    out = [(M1, M2)]
    for _ in range(n):
        Kdn = Kd if U != 0 else 0.0
        Q = rho*Ap*U
        M1, M2 = M1 - dt*Q, M2 + dt*Q
        U = (U + dt*g*eta((M1, M2))/L)/(1 + Kdn*dt/rho)
        out.append((M1, M2))
    return out


def crossings(ts, e):
    return [ts[i] - e[i]*(ts[i + 1] - ts[i])/(e[i + 1] - e[i])
            for i in range(len(e) - 1) if e[i]*e[i + 1] < 0]


def period(ts, e):
    c = crossings(ts, e)
    return 2*(c[-1] - c[0])/(len(c) - 1), len(c)


def extremes(ts, e):
    """(time, |eta|) of the interior extremes, parabola through three
    time steps."""
    out = []
    for i in range(1, len(e) - 1):
        y0, y1, y2 = e[i - 1], e[i], e[i + 1]
        if (y1 - y0)*(y2 - y1) < 0:
            d = 0.5*(y0 - y2)/(y0 - 2*y1 + y2)
            out.append((ts[i] + d*(ts[i + 1] - ts[i]),
                        abs(y1 - 0.25*(y0 - y2)*d)))
    return out


def slope(points):
    n = len(points)
    mx = sum(x for x, _ in points)/n
    my = sum(y for _, y in points)/n
    return (sum((x - mx)*(y - my) for x, y in points)
            / sum((x - mx)**2 for x, _ in points))


# * * * * * * * * * * * * * * * Inputs and references  * * * * * * * * * * * #

case0 = 'run/dt0.01'
prgh0 = f'{case0}/0/fluidRegion/p_rgh'
A1, A2 = (patch_entry(prgh0, p, 'area') for p in ('tank1', 'tank2'))
h1, h2 = (patch_entry(prgh0, p, 'level') for p in ('tank1', 'tank2'))
p0 = patch_entry(prgh0, 'tank1', 'p0')
assert p0 == patch_entry(prgh0, 'tank2', 'p0')
props = f'{case0}/constant/fluidRegion/thermophysicalProperties'
rho, mu = v.read_scalar(props, 'rho'), v.read_scalar(props, 'mu')
g = abs(v.read_list(f'{case0}/constant/fluidRegion/g', 'value')[1])
eta0 = h1 - h2
omega = math.sqrt(g*Ap*(1/A1 + 1/A2)/L)
T0 = 2*math.pi/omega
Uamp = eta0*omega/(Ap*(1/A1 + 1/A2))

phase = uncommented('run/drag/constant/fluidRegion/phaseProperties')
assert re.search(r'type\s+ReynoldsPower;', phase)
assert float(re.search(r'\sexp\s+(\S+);', phase).group(1)) == -1
assert float(re.search(r'volumeFraction\s+(\S+);', phase).group(1)) == 0
coeff = float(re.search(r'\scoeff\s+(\S+);', phase).group(1))
Dh = float(re.search(r'\sDh\s+(\S+);', phase).group(1))
Kd = coeff/2*mu/Dh**2                   # rho |U| f/(2 Dh), f = coeff/Re
gamma = Kd/(2*rho)
Td = 2*math.pi/math.sqrt(omega**2 - gamma**2)

print(f'omega = {omega:.10g} rad/s, T_0 = {T0:.10g} s, eta_0 = {eta0:.6g} m, '
      f'U amplitude = {Uamp:.6g} m/s')
print(f'rho U^2/2 = {0.5*rho*Uamp**2:.4g} Pa, rho |g| eta_0 = '
      f'{rho*g*eta0:.4g} Pa')
print(f'K_d = {Kd:.6g} kg/(m3 s), gamma = {gamma:.6g} 1/s, '
      f'T_d = {Td:.10g} s')


def scheme_period(dt):
    return math.pi*dt/math.asin(omega*dt/2)


def scheme_damped(dt):
    """Decay rate and period of the scheme with the drag."""
    c, th = 2*gamma*dt, omega*dt
    phi = math.acos((2 + c - th*th)/(2*math.sqrt(1 + c)))
    return math.log(1 + c)/(2*dt), 2*math.pi*dt/phi


checks = v.Checks('Two tanks joined by a pipe (pressureTank), onePhase')


def dt_of(case):
    return v.read_scalar(f'{case}/system/controlDict', 'deltaT')


def total_mass(M, case):
    alphas = v.read_field(f'{case}/{times(case)[0]}/fluidRegion/'
                          'alpha.structure')
    alphas = alphas if isinstance(alphas, float) else max(alphas)
    return M[0] + M[1] + rho*(1 - alphas)*Ap*L


def discrete(name, case, Kdrag):
    dt = dt_of(case)
    ts, M = series(case, dt)
    ref = recurrence(dt, len(ts) - 1, Kdrag)
    err = max(abs(eta(a) - eta(b)) for a, b in zip(M, ref))
    checks.add(f'{name}: eta at every time step against the recurrence, '
               'max diff / eta_0', err/eta0, 0, TOL_DISCRETE)
    return dt, ts, [eta(m) for m in M], M


# * * * * * * * * * * * * * * * Without drag * * * * * * * * * * * * * * * * #

errors = {}
for case in ('run/dt0.02', 'run/dt0.01'):
    name = case[4:]
    dt, ts, e, M = discrete(name, case, 0.0)
    T, n = period(ts, e)
    errors[dt] = T/T0 - 1
    pred = scheme_period(dt)/T0 - 1
    peaks = extremes(ts, e)
    print(f'\n{name}: {n} zero crossings, period {T:.10g} s, error '
          f'{errors[dt]:.4e} (scheme {pred:.4e}); last/first extreme '
          f'{peaks[-1][1]/peaks[0][1]:.10f}')
    checks.add(f'{name}: period against T_0 (relative)', T/T0, 1,
               2*abs(pred))
dts = sorted(errors)
order = math.log(errors[dts[1]]/errors[dts[0]])/math.log(dts[1]/dts[0])
print(f'\nObserved order of the period error: {order:.4f}')
checks.add('period error, observed order (dt 0.02 and 0.01 s)', order, 2,
           TOL_ORDER)

case = case0
dt = dt_of(case)
ts, M = series(case, dt)
Mtot0 = total_mass((rho*A1*h1, rho*A2*h2), case)
checks.add('dt0.01: total mass at every time step, max diff (relative)',
           max(abs(total_mass(m, case) - Mtot0) for m in M)/Mtot0, 0,
           TOL_MASS)
byTime = dict(zip(ts, M))
errM = errP = errW = 0.0
for t in times(case):
    prgh = f'{case}/{t}/fluidRegion/p_rgh'
    Mw = [patch_entry(prgh, p, 'totalMass') for p in ('tank1', 'tank2')]
    errW = max(errW, abs(total_mass(Mw, case) - Mtot0)/Mtot0)
    for i, patch in enumerate(('tank1', 'tank2')):
        # The masses of the last time are not printed (no next time step)
        if float(t) in byTime:
            errM = max(errM, abs(Mw[i] - byTime[float(t)][i])/Mw[i])
        level = patch_entry(prgh, patch, 'level')
        pw = v.read_patch(f'{case}/{t}/fluidRegion/p', patch)[0]
        errP = max(errP, abs(pw - (p0 + rho*g*level)))
checks.add('dt0.01: total mass from the written totalMass, max diff '
           '(relative)', errW, 0, TOL_MASS)
checks.add('dt0.01: written totalMass against the mass of that time, max '
           'diff (relative)', errM, 0, TOL_WRITTEN_MASS)
checks.add('dt0.01: p on the tank patches against p0 + rho |g| level, max '
           'diff [Pa]', errP, 0, TOL_P)
t = times(case)[-1]
pw = v.read_patch(f'{case}/{t}/fluidRegion/p', 'tank1')[0]
level = patch_entry(f'{case}/{t}/fluidRegion/p_rgh', 'tank1', 'level')
print(f'\ndt0.01 at {t} s: p on tank1 {pw:.10g} Pa, p0 + rho |g| level '
      f'{p0 + rho*g*level:.10g} Pa')

# * * * * * * * * * * * * * * * * * Restart  * * * * * * * * * * * * * * * * #

caseR = 'run/restart'
tsR, MR = series(caseR, dt)
err = 0.0
for t, m in zip(tsR, MR):
    err = max(err, abs(eta(m) - eta(byTime[t])))
print(f'\nrestart: {len(tsR)} time steps from {tsR[0]:g} s, first masses '
      f'{MR[0][0]:.17g} {MR[0][1]:.17g}')
checks.add(f'restart (from {T_RESTART:g} s): first time = restart time [s]',
           tsR[0], T_RESTART, 1e-9)
checks.add('restart: eta at every time step against dt0.01, max diff / '
           'eta_0', err/eta0, 0, TOL_RESTART)
tEnd = times(case)[-1]
U1 = v.read_field(f'{case}/{tEnd}/fluidRegion/U')
UR = v.read_field(f'{caseR}/{tEnd}/fluidRegion/U')
U1 = [U1] if isinstance(U1, tuple) else U1
UR = [UR] if isinstance(UR, tuple) else UR
checks.add(f'restart: U at {tEnd} s against dt0.01, max diff / U amplitude',
           max(abs(a[0] - b[0]) for a, b in zip(U1, UR))/Uamp, 0,
           TOL_RESTART)
checks.add('restart: total mass at every time step, max diff (relative)',
           max(abs(total_mass(m, caseR) - Mtot0) for m in MR)/Mtot0, 0,
           TOL_MASS)

# * * * * * * * * * * * * * * * * Linear drag  * * * * * * * * * * * * * * * #

caseD = 'run/drag'
dt, ts, e, M = discrete('drag', caseD, Kd)
T, n = period(ts, e)
peaks = extremes(ts, e)
gm = -slope([(t, math.log(a)) for t, a in peaks])
gPred, TPred = scheme_damped(dt)
print(f'\ndrag: {n} zero crossings, period {T:.10g} s, error '
      f'{T/Td - 1:.4e} (scheme {TPred/Td - 1:.4e}); {len(peaks)} extremes, '
      f'decay rate {gm:.10g} 1/s, error {gm/gamma - 1:.4e} (scheme '
      f'{gPred/gamma - 1:.4e})')
checks.add('drag: decay rate against gamma (relative)', gm/gamma, 1,
           2*abs(gPred/gamma - 1))
checks.add('drag: period against T_d (relative)', T/Td, 1,
           2*abs(TPred/Td - 1))
checks.add('drag: total mass at every time step, max diff (relative)',
           max(abs(total_mass(m, caseD) - Mtot0) for m in M)/Mtot0, 0,
           TOL_MASS)

sys.exit(checks.report())
