# Smeared Cracking: Large Cells (Snap-Back)

A single cubic cell of side \( L \) = 0.5 mm is pulled along \( x \), unloaded
and compressed, using the `smearedCracking` damage model with the crack band
width equal to the cell size (the default). The left, bottom
and back faces are symmetry planes, the top and front faces are free, so the
cell is in uniaxial stress.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and imposed strain history</figcaption>
</figure></div>

The material is elastic with \( E \) = 200 GPa and \( \nu \) = 0.3, with
\( \sigma_{cr} \) = 130 MPa and \( G_f \) = 11 J/m². With linear softening
the band can be at most \( 2 G_f (\lambda + 2\mu)/\sigma_{cr}^2 \) = 0.35 mm
wide, so 0.5 mm gives a snap-back. The case is run twice:

- `snapBack reduceStrength` with linear softening: the cracking stress is
  lowered to \( \sqrt{2 G_f \cdot 0.9 \cdot 2\mu / h} \) = 78.1 MPa, and the
  energy dissipated per unit volume is still \( G_f/h \);
- `softening abrupt`: the stress drops to zero when it reaches
  \( \sigma_{cr} \), and the dissipated energy is the elastic energy at
  cracking, \( \sigma_{cr}^2/2E \), independent of \( G_f \).

In both runs the crack unloads along the secant and closes in compression,
where the cell carries the full stress. The reference is the analytical 1D
solution in `test.py`.

<div style="text-align: center;"><figure>
<img src="sigma_epsilon.png" alt="run test to generate figure" width="80%">
<figcaption>Axial stress versus axial strain for both runs</figcaption>
</figure></div>

`Allrun` copies `baseCase` into `reduceStrength` and `abrupt`, sets the
softening, and runs each copy there.

OFFBEAT matches the analytical solution in both runs (stress differences of
6e-7 of \( \sigma_{cr} \)); with `reduceStrength` the lowered cracking stress
is 78.05 MPa and the dissipated energy differs from \( G_f/h \) by 9e-5
(relative).

The abrupt run has no energy check: with `softening abrupt` the crack carries
no stress after cracking, so there is no softening curve and no fracture
energy \( G_f \) to compare with. The energy it dissipates is the elastic
energy stored at cracking, which `test.py` prints but does not test.

## Verification thresholds

The test passes if the axial stress differs from the analytical solution by
less than 1e-6 of \( \sigma_{cr} \) in both runs, and the energy dissipated
with the lowered strength differs from \( G_f/h \) by less than 0.1 %.
