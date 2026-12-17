"""
Checks of the porousChannelPressureDrop case (run by Allrun).

Usage: python3 check.py (the runs run/<mode>/Us<Us>/n<cells> and
run/fixedFluxPressure/<mode>/Us<Us>/n<cells>)

Analytical solution, from the equations of onePhase as coded (guide,
thermalHydraulics/formulation.rst), for a steady one-dimensional flow along x
in a zone of uniform structure volume fraction alpha_s, fluid fraction
alpha = 1 - alpha_s, constant rho and mu, no gravity:
  continuity  d(alpha rho U)/dx = 0, so that the interstitial velocity is
              uniform, U = Us/alpha, with Us the superficial velocity;
  momentum    with U uniform, convection (minus the continuity-error term)
              and viscous stress vanish, so that Kd U = -alpha dp/dx, with
              Kd = alpha rho |U| f(Re)/(2 Dh), Re = max(rho |U| Dh/mu, 10)
              (FSDragFactor::correctField, FSPair::correct);
  pressure    dp/dx = -G,  G = f(Re)/Dh rho U^2/2  (Darcy convention, with
              the interstitial velocity), Delta p = G L between the inlet and
              the outlet of a channel of length L.
ReynoldsPower: f = coeff Re^exp + const; the runs use 64/Re at Us = 0.008
m/s (Re = 100, G = 32 mu U/Dh^2 = 25.6 Pa/m) and 0.316 Re^-0.25 (Blasius) at
Us = 1.6 m/s (Re = 2e4, G = 42515.7 Pa/m).

What the discretisation gives (guide, discretizationSolution.rst). With U
and Kd uniform, the face flux of the pressure equation reduces to
Kd U = -alpha (p_N - p_P)/dx at every interior face and at the outlet face
(half a cell from the last centre), in the three momentum modes: the
interpolated 1/A multiplies both the drag in H/A and the pressure gradient.
On the inlet, fixedFluxExtrapolatedPressure keeps H/A extrapolated from the
cell (constrainHbyA leaves it), so that its gradient is -G as well. Hence:
  faceCentered, cellCenteredFaceReconstruction (cell velocity from the
    face fluxes): p linear with slope -G, Delta p = G L and U = Us/alpha in
    every cell, to round-off;
  cellCentered: the cell velocity is H/A plus the reconstruction of
    (alpha/A)_f times the pressure fluxes of the faces, and A is not the
    same in every cell: the viscous term (implicit Laplacian, U fixed on
    the inlet, zeroGradient on the outlet) adds alpha rho nu/dx^2 more to A
    in the inlet cell, and alpha rho nu/dx^2 less in the outlet cell, than
    the 2 alpha rho nu/dx^2 of the other cells. The reconstructed velocity
    of the end cells differs from the face velocity by about
    (Kd/A) (dA/A)/2 U, dA = alpha rho nu/dx^2, A = Kd + alpha rho U/dx +
    alpha rho/dt + 2 alpha rho nu/dx^2, and Kd and the pressure gradient of
    those cells change with it.
With fixedFluxPressure on the inlet (runs run/fixedFluxPressure, cell-centred
modes only), constrainHbyA sets H/A to the inlet velocity on the patch, the
gradient of p_rgh there is 0, and p on the inlet patch is p of the first
cell: the drag of the inlet half cell is lost, Delta p = G (L - dx/2) in
cellCenteredFaceReconstruction. In cellCentered the inlet face also brings no
pressure flux to the reconstruction, and the first cell has a velocity low
by about Kd/(2A) U (printed, not checked).

Tolerances, fixed before the runs: relative difference 1e-9 for Delta p
between the patches, the pressure gradient between the first and the last
cell centres and the velocity of every cell, for faceCentered and
cellCenteredFaceReconstruction (round-off of p, about 1e-11 Pa at 1e5 Pa,
against the 25.6 Pa of the laminar runs); 1e-9 of Delta p for the change of p
over the last 10 time steps. cellCentered: the estimate above, 1e-9 +
(Kd/A)(dA/A) for the velocity and 1e-9 + (dA/A)(dx/L) for Delta p and the
gradient; the estimate was made before the runs, these tolerances once the
first runs had shown the deviation.
"""

import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../../common'))
import verification as v  # noqa: E402

TOL = 1e-9
RE_MIN = 10.0

modes = ['cellCentered', 'cellCenteredFaceReconstruction', 'faceCentered']


def uncommented(path):
    with open(path) as f:
        text = re.sub(r'/\*.*?\*/', ' ', f.read(), flags=re.S)
    return re.sub(r'//[^\n]*', ' ', text)


def times(case):
    return sorted((t for t in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', t) and float(t) > 0),
                  key=float)


def runs(folder):
    """(Us, run folder) of the runs under folder, by Us and cells."""
    found = []
    for flow in os.listdir(folder):
        for mesh in os.listdir(f'{folder}/{flow}'):
            found.append((float(flow[2:]), int(mesh[1:]),
                          f'{folder}/{flow}/{mesh}'))
    return [(Us, case) for Us, _, case in sorted(found)]


class Run:
    """Inputs, analytical solution and results of one run."""

    def __init__(self, case, Us):
        props = f'{case}/constant/fluidRegion/thermophysicalProperties'
        rho = v.read_scalar(props, 'rho')
        mu = v.read_scalar(props, 'mu')
        phase = f'{case}/constant/fluidRegion/phaseProperties'
        Dh = v.read_scalar(phase, 'Dh')
        alpha = 1 - v.read_scalar(phase, 'volumeFraction')
        model = re.search(r'dragModels\s*\{\s*channel\s*\{([^}]*)\}',
                          uncommented(phase)).group(1)
        assert re.search(r'type\s+ReynoldsPower\s*;', model)

        def get(key, default=None):
            m = re.search(r'(?:^|\s)' + key + r'\s+([^\s;]+)\s*;', model)
            return float(m.group(1)) if m else default
        coeff, exp, const = get('coeff'), get('exp'), get('const', 0.0)
        dt = v.read_scalar(f'{case}/system/controlDict', 'deltaT')

        # Analytical solution
        self.U = U = Us/alpha
        self.Re = max(rho*U*Dh/mu, RE_MIN)
        f = coeff*self.Re**exp + const
        self.G = f/Dh*rho*U**2/2
        self.Kd = alpha*rho*U*f/(2*Dh)

        # Written results at the last two written times
        tPrev, t = times(case)[-2:]
        self.dtWrite = float(t) - float(tPrev)
        region = f'{case}/{t}/fluidRegion'
        self.p = v.read_field(f'{region}/p')
        self.pPrev = v.read_field(f'{case}/{tPrev}/fluidRegion/p')
        self.Ucells = [u[0] for u in v.read_field(f'{region}/U')]
        self.pIn = v.read_patch(f'{region}/p', 'left')[0]
        self.pOut = v.read_patch(f'{region}/p', 'right')[0]
        self.n = len(self.p)
        points = uncommented(f'{case}/constant/fluidRegion/polyMesh/points')
        x = [float(t.split()[0]) for t in
             re.findall(r'\(([^()]*)\)', points.split('(', 1)[1])]
        self.L = max(x) - min(x)
        self.dx = self.L/self.n

        # Diagonal coefficient of an interior cell and the estimate of the
        # effect of the viscous boundary coefficients (cellCentered)
        nu = mu/rho
        self.A = (self.Kd + alpha*rho*U/self.dx + alpha*rho/dt
                  + 2*alpha*rho*nu/self.dx**2)
        self.dAbyA = alpha*rho*nu/self.dx**2/self.A

    def dp(self):
        return self.pIn - self.pOut

    def grad(self):
        return (self.p[0] - self.p[-1])/(self.L - self.dx)

    def URel(self):
        return max(abs(u - self.U) for u in self.Ucells)/self.U

    def steady(self):
        return (max(abs(a - b) for a, b in zip(self.p, self.pPrev))
                / (self.G*self.L))


def header(title):
    print(f'\n{title}\n')
    print(f'{"mode":<31} {"Us":>6} {"cells":>5} {"Re":>7} {"G [Pa/m]":>10} '
          f'{"dp patches":>11} {"grad centres":>12} {"U cells":>9}')
    print(f'{"":<31} {"[m/s]":>6} {"":>5} {"":>7} {"":>10} '
          f'{"rel.diff":>11} {"rel.diff":>12} {"rel.diff":>9}')


def row(mode, Us, r):
    print(f'{mode:<31} {Us:>6g} {r.n:>5} {r.Re:>7.5g} {r.G:>10.6g} '
          f'{r.dp()/(r.G*r.L) - 1:>11.2e} {r.grad()/r.G - 1:>12.2e} '
          f'{r.URel():>9.2e}')


def note(text):
    print(f'{"":<31} {"":>6} {"":>5} {"":>7} {"":>10} {text}')


checks = v.Checks('Pressure drop of a uniform porous channel, onePhase')

header('Inlet fixedFluxExtrapolatedPressure (run/<mode>)')
for mode in modes:
    for Us, case in runs(f'run/{mode}'):
        r = Run(case, Us)
        row(mode, Us, r)
        if mode == 'cellCentered':
            tolDp = TOL + r.dAbyA*r.dx/r.L
            tolU = TOL + r.Kd/r.A*r.dAbyA
            note(f'{tolDp:>11.1e} {tolDp:>12.1e} {tolU:>9.1e}   (tolerances)')
        else:
            tolDp = tolU = TOL
        label = f'{mode}, Us {Us:g} m/s, {r.n} cells'
        checks.add(f'{label}: dp patches', r.dp(), r.G*r.L, tolDp,
                   relative=True)
        checks.add(f'{label}: grad centres', r.grad(), r.G, tolDp,
                   relative=True)
        checks.add(f'{label}: U cells, max rel.diff', r.URel(), 0, tolU)
        checks.add(f'{label}: p change {r.dtWrite:g} s', r.steady(), 0, TOL)

header('Inlet fixedFluxPressure (run/fixedFluxPressure/<mode>)')
for mode in modes[:2]:
    for Us, case in runs(f'run/fixedFluxPressure/{mode}'):
        r = Run(case, Us)
        row(mode, Us, r)
        if mode == 'cellCenteredFaceReconstruction':
            note(f'{-r.dx/(2*r.L):>11.2e}   (-dx/(2L): no pressure drop over '
                 'the inlet half cell)')
            label = f'{mode}, fixedFluxPressure, Us {Us:g} m/s, {r.n} cells'
            checks.add(f'{label}: dp patches = G (L - dx/2)', r.dp(),
                       r.G*(r.L - r.dx/2), TOL, relative=True)
            checks.add(f'{label}: grad centres', r.grad(), r.G, TOL,
                       relative=True)
            checks.add(f'{label}: U cells, max rel.diff', r.URel(), 0, TOL)
        else:
            note(f'{"":>11} {"":>12} {r.Ucells[0]/r.U - 1:>9.2e}   (first '
                 f'cell; -Kd/(2A) = {-r.Kd/(2*r.A):.2e})')

sys.exit(checks.report())
