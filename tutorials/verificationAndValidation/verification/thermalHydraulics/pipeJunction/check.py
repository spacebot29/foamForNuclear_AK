"""
Checks of the pipeJunction case (run by Allrun).

Usage: python3 check.py <mode> ... (the runs run/<mode>)

Two pipes of 1 m along x, 10 cells each, cross section A = 0.01 m2, joined at
x = 1 m by a discontinuousCyclicAMI pair: pipe1 with fluid fraction
alpha_1 = 0.8 and Dh_1 = 0.1 m, pipe2 with alpha_2 = 0.4 and Dh_2 = 0.01 m.
Constant properties (rho 1000 kg/m3, mu 1e-3 Pa s), interstitial inlet
velocity 1 m/s (fixedFluxExtrapolatedPressure on p_rgh), p_rgh = 0 at the
outlet, no heating. conditionalCyclicAMI on
U, pressureJumpAMI on p_rgh (source S = 500 Pa times a table that reaches 1 at
2 s, loss coefficient K = 1.5, Bernoulli term), 200 steps of 0.05 s to the
steady state.

References, from the equations of onePhase as coded (guide,
thermalHydraulics/formulation.rst and the numerics page, "Junction
patches"), for the steady state:
  velocity   the superficial velocity j = alpha_1 U_in is the same in both
             pipes, and the interstitial velocity of pipe k is U_k = j/alpha_k
             (1 and 2 m/s);
  drag       ReynoldsPower, f_k = 0.316 Re_k^-0.25 with Re_k = rho U_k Dh_k/mu,
             Kd_k = 0.5/Dh_k alpha_k rho U_k f_k; with U uniform in a pipe the
             momentum equation reduces to alpha dp/dx = -Kd U, so that the
             pressure gradient of pipe k is G_k = 0.5 rho U_k^2 f_k/Dh_k;
  junction   the jump of pressureJumpAMI, neighbour minus owner, with the flow
             from the owner (pipe1) to the neighbour,
                 J = S - K rho U_1^2/2 + rho (U_1^2 - U_2^2)/2,
             and the two half-cells in series, so that between the centres of
             the last cell of pipe1 and the first cell of pipe2
                 p_9 - p_10 = G_1 dx/2 - J + G_2 dx/2;
  outlet     p_19 = G_2 dx/2.
With these values: U_1 = 1, U_2 = 2 m/s, G_1 = 88.850, G_2 = 5314.47 Pa/m,
J = -1750 Pa, p_9 - p_10 = 2020.17 Pa.

Checks, for each momentum mode: the mass flow leaving pipe1 against that
entering pipe2 (written alphaRhoPhi of the two junction patches), and against
the inflow rho alpha_1 U_in A; the cell velocities of every cell but the two
next to the inlet against U_k (the inlet treatment is not what this case
tests); the pressure gradient between neighbouring cells of each pipe,
outside the two inlet cells, against G_k; p_9 - p_10 against the
junction relation; p_19 against the outlet relation. Tolerances, fixed before
the runs: 1e-12 relative for the two sides of the junction (equal by
construction), 1e-6 relative for the others (the pressure solver converges
to 1e-12).
"""

import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

TOL = 1e-6
TOL_PAIR = 1e-12

modes = sys.argv[1:] or ['cellCentered', 'cellCenteredFaceReconstruction',
                         'faceCentered']

# Inputs (case/ files)
case = os.path.join(here, 'case')
thermo = f'{case}/constant/fluid/thermophysicalProperties'
rho = v.read_scalar(thermo, 'rho')
mu = v.read_scalar(thermo, 'mu')
props = f'{case}/constant/fluid/phaseProperties'
alpha1 = 1 - float(re.search(r'pipe1\s*\{[^}]*volumeFraction\s+([^;\s]+)',
                             v._text(props)).group(1))
alpha2 = 1 - float(re.search(r'pipe2\s*\{[^}]*volumeFraction\s+([^;\s]+)',
                             v._text(props)).group(1))
Dh1 = float(re.search(r'pipe1\s*\{[^}]*Dh\s+([^;\s]+)',
                      v._text(props)).group(1))
Dh2 = float(re.search(r'pipe2\s*\{[^}]*Dh\s+([^;\s]+)',
                      v._text(props)).group(1))
coeff = v.read_scalar(props, 'coeff')
expo = v.read_scalar(props, 'exp')
prgh = f'{case}/0.orig/fluid/p_rgh'
K = v.read_scalar(prgh, 'lossCoeff')
S = float(re.search(r'pSource\s+uniform\s+([^;\s]+)',
                    v._text(prgh)).group(1))
Uin = v.read_patch(f'{case}/0.orig/fluid/U', 'inlet')[0][0]
A = 0.1*0.1
dx = 0.1
nCells = 10

# References
j = alpha1*Uin
U1, U2 = j/alpha1, j/alpha2


def gradient(U, Dh):
    Re = rho*U*Dh/mu
    f = coeff*Re**expo
    return 0.5*rho*U**2*f/Dh


G1, G2 = gradient(U1, Dh1), gradient(U2, Dh2)
J = S - K*rho*U1**2/2 + rho*(U1**2 - U2**2)/2
dpJunction = G1*dx/2 - J + G2*dx/2
mdot = rho*j*A

print(f'U_1 = {U1:.6g} m/s, U_2 = {U2:.6g} m/s, G_1 = {G1:.10g} Pa/m, '
      f'G_2 = {G2:.10g} Pa/m, J = {J:.10g} Pa, p_9 - p_10 = '
      f'{dpJunction:.10g} Pa, m_dot = {mdot:.10g} kg/s')


def rel(a, b):
    return abs(a - b)/abs(b)


def last_time(run):
    times = [d for d in os.listdir(run)
             if re.fullmatch(r'[0-9.eE+-]+', d) and d != '0']
    return max(times, key=float)


checks = v.Checks('Pipe junction between two porous pipes, onePhase')

for mode in modes:
    run = os.path.join(here, 'run', mode)
    t = last_time(run)
    p = v.read_field(f'{run}/{t}/fluid/p_rgh')
    U = v.read_field(f'{run}/{t}/fluid/U')
    phi = f'{run}/{t}/fluid/alphaRhoPhi'
    mOwner = v.read_patch(phi, 'pipe1_outletAMI')[0]
    mNbr = v.read_patch(phi, 'pipe2_inletAMI')[0]

    errU = max(rel(U[i][0], U1 if i < nCells else U2)
               for i in range(2, 2*nCells))
    errG1 = max(rel((p[i] - p[i + 1])/dx, G1) for i in range(2, nCells - 1))
    errG2 = max(rel((p[i] - p[i + 1])/dx, G2)
                for i in range(nCells, 2*nCells - 1))
    print(f'\n{mode} (t = {t} s): mass flows {mOwner:.12g} and {mNbr:.12g} '
          f'kg/s; inlet cells U = {U[0][0]:.9g}, {U[1][0]:.9g} m/s; '
          f'p_9 - p_10 = {p[nCells - 1] - p[nCells]:.10g} Pa')

    checks.add(f'{mode}: mass flow into pipe2 / out of pipe1', -mNbr, mOwner,
               TOL_PAIR, relative=True)
    checks.add(f'{mode}: mass flow out of pipe1', mOwner, mdot, TOL,
               relative=True)
    checks.add(f'{mode}: cell velocities, max rel.diff', errU, 0, TOL)
    checks.add(f'{mode}: pressure gradient of pipe1, max rel.diff', errG1, 0,
               TOL)
    checks.add(f'{mode}: pressure gradient of pipe2, max rel.diff', errG2, 0,
               TOL)
    checks.add(f'{mode}: p_9 - p_10 across the junction',
               p[nCells - 1] - p[nCells], dpJunction, TOL, relative=True)
    checks.add(f'{mode}: p_19 at the outlet cell', p[2*nCells - 1], G2*dx/2,
               TOL, relative=True)

sys.exit(checks.report())
