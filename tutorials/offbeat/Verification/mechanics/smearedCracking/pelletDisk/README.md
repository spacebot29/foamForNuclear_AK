# Smeared Cracking: Radial Cracks in a Pellet Disk

A UO2 pellet slice of radius \( R \) = 4.0965 mm (the K11 rodlet pellet) in
plane strain, without cladding, is heated by a uniform heat source that
rises linearly in time. The outer surface is free and held at 600 K, so the
temperature profile is parabolic and the hoop stress at the surface is
tensile. A quarter of the disk is meshed with an O-grid of 2700 cells,
about 0.1 mm wide at the surface, with symmetry planes along \( x \) and
\( y \) and `empty` front and back patches (2D, plane strain). The case uses the `smearedCracking` damage model and
`multiMaterialCorrection uniform`, which lets the displacement jump across
a cracked cell.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Quarter disk, boundary conditions, imposed temperature difference
and elastic temperature and hoop stress profiles</figcaption>
</figure></div>

The material is elastic with \( E \) = 200 GPa, \( \nu \) = 0.3,
\( \alpha \) = 1e-5 1/K, \( k \) = 3 W/m/K, a cracking stress
\( \sigma_{cr} \) = 130 MPa and \( G_f \) = 11 J/m². The heat source grows
so that the centre-to-surface temperature difference
\( \Delta T = q R^2/(4k) \) rises by 1 K every 10 s, up to 400 K
(linear heat rate \( 4 \pi k \Delta T \) = 15.1 kW/m). Before cracking the
stresses are (plane strain, \( \rho = r/R \))

\[
    \sigma_{rr} = \frac{\alpha E \Delta T}{4(1-\nu)} (\rho^2 - 1),
    \qquad
    \sigma_{\theta\theta} = \frac{\alpha E \Delta T}{4(1-\nu)} (3\rho^2 - 1)
\]

so the first crack forms at the surface when
\( \Delta T = 2(1-\nu)\sigma_{cr}/(\alpha E) \) = 91 K, or 93.35 K at the
centre of the outermost cells (\( \rho \) = 0.9916). The case is run in
six ways:

- **onset**: uniform \( \sigma_{cr} \), \( \Delta T \) up to 100 K in 1 K
  steps after 80 K. It checks the temperature, the elastic stresses and the
  temperature difference at the first crack;
- **macro**: cracking stress sampled per cell from a Weibull distribution
  (modulus 10). Each crack localizes in one row of cells and is resolved as
  a discrete radial crack. New cracks start only at the beginning of a time
  step (`initiation { type timeStep; }`), from the stresses of the previous
  converged step, and the step after each start is limited to 2 s
  (`maxDeltaT 2` in `initiation`); otherwise the time step adapts (up to 50 s). The
  crack pattern then does not depend on the time step;
- **micro**: the same slice as a 1D wedge with
  `smearedCrackingAxisymmetric`: 12 radial cracks smeared over the
  circumference. By default (`snapBack abrupt`) the hoop stress drops to
  zero at \( \sigma_{cr} \); this is the checked run. A run with linear
  softening is shown for comparison: the crack band \( 2\pi r/N \) =
  2.1 mm at the surface is far above the snap-back limit of 0.35 mm, so
  `snapBack reduceStrength` lowers the cracking stress to 38 MPa and the
  cracks open at \( \Delta T \) ≈ 26 K instead of 91 K. The pellet radial
  displacement is compared with macro;
- **micro_gps**: abrupt micro with `modifiedPlaneStrain` (generalized plane
  strain: uniform axial strain, zero net axial force) instead of plane
  strain;
- **full_N8 / micro_N8**: eight resolved cracks against eight smeared ones.
  full_N8 is the full disk (the quarter mirrored twice, 2700 cells of
  0.2 mm at the surface) with the cracking stress \( \sigma_{cr} \) on
  eight radial rows of cells, one cell wide and 45° apart, and
  \( 10\,\sigma_{cr} \) elsewhere (`crackPaths.py` writes the
  `crackingStress` field into `0/`), so that exactly eight cracks form, at
  known places. micro_N8 is abrupt micro with `crackPlanes { nRadial 8; }`. The full
  disk has no symmetry plane left: one cell is pinned (`referencePairs`)
  and the mean rigid rotation is removed after each solve
  (`removeRigidRotation`); without it the disk turns freely once it is
  cracked and the iterations stall. The pellet radial displacement and the
  opening of one crack are compared. The 0.2 mm cells of the full disk are
  close to the snap-back limit (0.35 mm for the cell size along the crack
  normal; see the snapBack case), so the run keeps the abrupt law;
- **full_N8_3D**: full_N8 as a 3D cylinder, two layers of 0.2 mm cells
  (5400 cells), between two planes that slide but do not move axially
  (`fixedDisplacementZeroShear`, plane strain). Every layer must give the
  2D disk: it checks the 3D path of the model (full crack frame, a crack
  normal to the axis allowed but not loaded).

For the abrupt micro runs the solution is known in closed form. Where the
cracks are open the hoop stress is zero, so radial equilibrium with a free
surface also gives \( \sigma_{rr} = 0 \). The uncracked core
\( \rho < \rho_c \) is then a free cylinder with temperature drop
\( \Delta T \rho_c^2 \), whose surface reaches \( \sigma_{cr} \) at

\[
    \rho_c^2 = \frac{2(1-\nu)\sigma_{cr}}{\alpha E \Delta T}
    = \frac{91\,\mathrm{K}}{\Delta T}
\]

(\( \rho_c \) = 0.68 at 200 K, 0.48 at 400 K). The core stresses are the
formulas above with \( R \) and \( \Delta T \) replaced by
\( \rho_c R \) and \( \Delta T \rho_c^2 \), and the axial stress is
\( \sigma_{zz} = \nu(\sigma_{rr} + \sigma_{\theta\theta})
+ E(\varepsilon_{zz} - \alpha (T - T_s)) \), with
\( \varepsilon_{zz} = 0 \) in plane strain and
\( \varepsilon_{zz} = \alpha \Delta T/2 \) in generalized plane strain
(the cracks do not change it, since the core carries no net
\( \sigma_{rr} + \sigma_{\theta\theta} \)). The radial displacement
follows by integrating the radial strain from \( \rho_c \) to 1. The
result does not depend on the number of cracks.

In generalized plane strain the cracked ring carries only axial stress,
\( \sigma_{zz} = \alpha E \Delta T (\rho^2 - 1/2) \), which reaches
387 MPa at the surface at 400 K, three times \( \sigma_{cr} \). No crack
normal to the axis opens because that direction is not solved (`empty`
patches). In a stack of separate pellets this axial stress is not
physical: the pellet ends are free and relieve it by deforming.

`Allrun` copies `baseCase` into `onset`, `macro`, `micro_*` and `full_N8*`,
changes the damage options (and the mesh: `blockMeshDict.wedge` for micro,
the mirrored quarter for the full disk, extruded for the cylinder, built by
`diskFunctions`) and runs each copy there.

Measured pellets show about 10 ± 3 radial cracks after base irradiation at
about 20 kW/m [^1], and finite element analyses give a count rising to about
16 at 40 kW/m [^2]. In this free disk there are 4 cracks from 100 K and 8
from 250 K (9.4 kW/m) to the end of the ramp; with the earlier rule (cracks
starting at any iteration) the count stayed at 8 up to at least 1100 K
(42 kW/m, checked once outside the test). More cracks need the cladding
restraint, which is not modelled here.
Other seeds, a finer mesh and the full disk give 5 to 8 cracks from 250 K
and the same total crack opening within 5 %: see
`testCases/smearedCrackingRobustness` (about 2 hours).

<div style="text-align: center;"><figure>
<img src="crack_pattern.png" alt="run test to generate figure" width="60%">
<figcaption>Macro: hoop crack strain at the end of the ramp</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="crack_count.png" alt="run test to generate figure" width="80%">
<figcaption>Number of radial cracks in the full pellet versus linear heat
rate</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="radial_displacement.png" alt="run test to generate figure"
width="80%">
<figcaption>Pellet radial displacement: elastic, macro, micro and closed
form</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="slice_stress.png" alt="run test to generate figure" width="80%">
<figcaption>micro_gps: stresses at 400 K against the closed form; the
dotted line is the crack front \( \rho_c \)</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="resolved_cracks.png" alt="run test to generate figure"
width="80%">
<figcaption>Opening of one crack along the radius: eight resolved cracks on
the full disk (points) and eight smeared cracks on the wedge
(lines)</figcaption>
</figure></div>

Results: the first crack forms between \( \Delta T \) = 93 and 94 K
(analytical 93.35 K). Abrupt micro is 8 % below macro at 200 K and 4 % at
400 K (macro u_R 14.41 µm): micro opens the whole ring at once, macro one
crack at a time.
Both abrupt micro runs follow the closed form: stresses within 1.3 % of
\( \sigma_{cr} \) away from the front, and u_R 13.796 µm against 13.816 µm
(plane strain) and 11.339 µm against 11.358 µm (generalized plane strain) at
400 K.
Eight resolved and eight smeared cracks give the same pellet: from 200 K
the radial displacement differs by at most 3.9 % (13.832 against
13.796 µm at 400 K) and the opening of one crack near the surface
(r/R = 0.98) by at most 2.8 % (9.91 against 10.19 µm at 400 K); the eight
resolved cracks open by the same amount. The resolved cracks reach a little
deeper (0.4 R against 0.48 R at 400 K): near the tip they soften over one
cell, while the smeared cracks open abruptly.
The 3D cylinder matches the 2D disk: displacement and crack strain within
1e-5 of their largest values at every step (u_R 13.832 µm at 400 K in
both), axial crack strain below 1e-13.

## Verification thresholds

The test passes if the temperature differs from the parabolic profile by
less than 0.05 K, the stresses before cracking differ from the analytical
solution by less than 1 % of \( \sigma_{cr} \), the first crack forms in the
1 K step that contains 93.35 K, and the radial displacement of the abrupt
micro run differs from macro by less than 10 % for \( \Delta T \ge \) 200 K.
For both abrupt micro runs, the stresses more than two cells from the crack
front differ from the closed form by less than 2 % of \( \sigma_{cr} \)
and the radial displacement by less than 1 %. For \( \Delta T \ge \)
200 K, full_N8 and micro_N8 differ by less than 5 % in radial displacement
and in the opening of one crack near the surface. full_N8_3D differs from
full_N8 by less than 0.1 % of the largest value in displacement and crack
strain, and its axial crack strain stays below 0.1 % of
\( \sigma_{cr}/E \).

[^1]: J. Sercombe, I. Aubrun, C. Nonon, Power ramped cladding stresses and
    strains in 3D simulations with burnup-dependent pellet–clad friction,
    Nuclear Engineering and Design 242 (2012) 164–181.
[^2]: M. Oguma, Cracking and relocation behavior of nuclear fuel pellets
    during rise to power, Nuclear Engineering and Design 76 (1983) 35–45.
