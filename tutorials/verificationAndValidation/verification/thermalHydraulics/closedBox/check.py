"""
Checks of the closedBox case (run by Allrun).

Usage: python3 check.py (the runs run/compressible, run/compressibleNoEnergy,
run/rhoConst, run/perfectFluid)

In a closed domain onePhase corrects the pressure at the last pressure
corrector of each outer iteration (pEqnRoutines/updatePP_rghRho_1p.H):
  compressible fluid (domain average of psi at least 1e-8 s2/m2): p and rho
      change uniformly by dp = (M0 - M)/integral(alpha psi), with M0 the
      initial fluid mass, integral(alpha rho), and M the mass after the
      density update of the corrector, so that the mass is M0 again;
  incompressible fluid: p changes uniformly so that p = pRefValue in
      pRefCell (p_rgh is defined up to a constant, and p = p_rgh + rho g.x).
References:
  compressible  perfect gas, rho = p/(R T): the fluid mass from the written
      fields, M = sum of alpha p/(R T) V over the cells, equal to the
      initial mass M0 (p = 1e5 Pa, T = 350 K, alpha = 0.4); the ratio M/M0
      depends on neither R nor the cell volume.
      * run/compressible (energy on): the energy solve follows the pressure
        correction in each outer iteration and changes rho at fixed p, so
        that the written mass differs from M0 by the change of the last
        energy solve of the time step. Tolerance 1e-6 relative, as asked;
        with 20 outer iterations the change should be several orders below
        it. The box must heat for the check to mean something: mean p up by
        at least 1 % at 3 s.
      * run/compressibleNoEnergy (energy off, continued from 3 s, with the
        stored initialFluidMass, which a continued run reads, lowered by
        1 %): the correction must bring the mass to 0.99 M0 at the first
        outer iteration and keep it there. Without the energy equation the
        pressure correction is the last change of rho and p, and rho = psi p
        stays exact for a perfect gas at fixed T (rho is updated with psi
        times the change of p_rgh and of the shift, which is the change of
        p): M = 0.99 M0 to 1e-10 relative (round-off), mean p about 1 %
        lower, T unchanged. Before d826b5e37 the shift was 0.4 of the one
        needed (integral of psi, not of alpha psi, in the denominator) and
        was not added to the density: without the energy equation rho kept
        the mass of the start while p fell by 0.4 % at every outer
        iteration.
  incompressible  p in pRefCell equal to pRefValue, to 1e-6 Pa (round-off of
      1e5 Pa is 1.5e-11 Pa). Before 327a92237, p in pRefCell was pRefValue +
      rho g.x: -932 Pa at the centre of cell 95 (y = 0.095 m) for rho = 1000
      kg/m3.
      * run/rhoConst: the fluid stays at rest (constant density, no
        buoyancy), so that p is hydrostatic: p - pRefValue = rho g.(x - x_ref)
        in every cell, to 1e-6 Pa.
      * run/perfectFluid: psi = 1/(R T) is below 1e-8 s2/m2 in every cell, so
        that the incompressible branch is taken: no "Compressible relative
        mass defect" line in the log.
"""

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


def times(case):
    return sorted((t for t in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', t)), key=float)


class Box:
    """Mesh of the box: cell counts and y of the cell centres."""

    def __init__(self, case):
        text = uncommented(f'{case}/system/fluidRegion/blockMeshDict')
        self.nx, self.ny = (int(c) for c in re.search(
            r'box\s*\(\s*(\d+)\s+(\d+)\s+1\s*\)', text).groups())
        pts = uncommented(f'{case}/constant/fluidRegion/polyMesh/points')
        pts = [tuple(float(x) for x in t.split())
               for t in re.findall(r'\(([^()]*)\)', pts.split('(', 1)[1])]
        lo = [min(p[k] for p in pts) for k in range(3)]
        hi = [max(p[k] for p in pts) for k in range(3)]
        self.n = self.nx*self.ny
        dy = (hi[1] - lo[1])/self.ny
        # blockMesh numbers the cells of one block with x fastest
        self.y = [lo[1] + (i//self.nx + 0.5)*dy for i in range(self.n)]


def field(case, t, name, n):
    x = v.read_field(f'{case}/{t}/fluidRegion/{name}')
    return x if isinstance(x, list) else [x]*n


def mass_over_R(case, t, n, alpha):
    """Sum of alpha p/T over the cells (the mass times R/V)."""
    p = field(case, t, 'p', n)
    T = field(case, t, 'T', n)
    return sum(a*pi/Ti for a, pi, Ti in zip(alpha, p, T))


def mass_defect_lines(case):
    with open(f'{case}/log.GeN-Foam') as f:
        return len(re.findall(r'Compressible relative mass defect', f.read()))


checks = v.Checks('Closed porous box, onePhase')

# * * * * * * * * * * * * * * * * Compressible  * * * * * * * * * * * * * * * #

case = 'run/compressible'
box = Box(case)
n = box.n
alpha = [1 - a for a in field(case, times(case)[-1], 'alpha.structure', n)]
M0 = mass_over_R(case, '0', n, alpha)
p0 = sum(field(case, '0', 'p', n))/n

print(f'\n{case}\n')
print(f'{"time [s]":>8} {"M/M0 - 1":>12} {"mean p [Pa]":>14} '
      f'{"mean T [K]":>12}')
for t in times(case)[1:]:
    rel = mass_over_R(case, t, n, alpha)/M0 - 1
    pm = sum(field(case, t, 'p', n))/n
    Tm = sum(field(case, t, 'T', n))/n
    print(f'{t:>8} {rel:>12.3e} {pm:>14.6f} {Tm:>12.6f}')
    checks.add(f'compressible t={t}: fluid mass M/M0 - 1', rel, 0, 1e-6)
checks.add_minimum(f'compressible t={t}: mean p/p0 - 1', pm/p0 - 1, 1e-2)

prev = case
case = 'run/compressibleNoEnergy'
tStart, tEnd = times(case)[0], times(case)[-1]
# Ratio of the stored mass of the continued run to that of the first run
stored = 'fluidRegion/uniform/initialFluidMass'
factor = (v.read_scalar(f'{case}/{tStart}/{stored}', 'value')
          / v.read_scalar(f'{prev}/{tStart}/{stored}', 'value'))
target = factor*M0
relStart = mass_over_R(case, tStart, n, alpha)/target - 1
rel = mass_over_R(case, tEnd, n, alpha)/target - 1
pStart = sum(field(case, tStart, 'p', n))/n
pEnd = sum(field(case, tEnd, 'p', n))/n
dT = max(abs(a - b) for a, b in zip(field(case, tEnd, 'T', n),
                                    field(case, tStart, 'T', n)))
print(f'\n{case}: stored mass {factor:.6g} M0; M/({factor:.6g} M0) - 1 = '
      f'{relStart:.3e} at {tStart} s (start) and {rel:.3e} at {tEnd} s; '
      f'mean p from {pStart:.6f} to {pEnd:.6f} Pa; T changed by {dT:.3e} K')
checks.add(f'compressibleNoEnergy t={tEnd}: M/({factor:.6g} M0) - 1', rel, 0,
           1e-10)
checks.add(f'compressibleNoEnergy t={tEnd}: T change [K]', dT, 0, 1e-12)

# * * * * * * * * * * * * * * * * Incompressible  * * * * * * * * * * * * * * #

for case in ('run/rhoConst', 'run/perfectFluid'):
    sol = f'{case}/system/fluidRegion/fvSolution'
    ref = int(v.read_scalar(sol, 'pRefCell'))
    pRef = v.read_scalar(sol, 'pRefValue')
    g = v.read_list(f'{case}/constant/fluidRegion/g', 'value')[1]
    props = f'{case}/constant/fluidRegion/thermophysicalProperties'
    label = case.split('/')[1]
    t = times(case)[-1]
    p = field(case, t, 'p', n)
    prgh = field(case, t, 'p_rgh', n)
    print(f'\n{case} (time {t}): p - pRefValue in pRefCell {ref} '
          f'{p[ref] - pRef:.3e} Pa, p_rgh - pRefValue {prgh[ref] - pRef:.6f} '
          'Pa')
    checks.add(f'{label} t={t}: p in pRefCell [Pa]', p[ref], pRef, 1e-6)
    if label == 'rhoConst':
        rho = v.read_scalar(props, 'rho')
        hyd = max(abs(p[i] - pRef - rho*g*(box.y[i] - box.y[ref]))
                  for i in range(n))
        print(f'  largest difference from hydrostatic p {hyd:.3e} Pa')
        checks.add(f'{label} t={t}: p hydrostatic, max diff. [Pa]', hyd, 0,
                   1e-6)
    else:
        R = v.read_scalar(props, 'R')
        psiMax = max(1/(R*Ti) for Ti in field(case, t, 'T', n))
        print(f'  largest psi {psiMax:.3e} s2/m2')
        checks.add(f'{label}: largest psi [s2/m2] below 1e-8', psiMax, 0,
                   1e-8)
    checks.add(f'{label}: lines "Compressible relative mass defect"',
               mass_defect_lines(case), 0, 0)

sys.exit(checks.report())
