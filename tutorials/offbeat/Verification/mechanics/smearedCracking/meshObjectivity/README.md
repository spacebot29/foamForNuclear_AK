# Smeared Cracking: Mesh Objectivity

A bar of length \( L \) = 0.2 mm is pulled at one end, using the
`smearedCracking` damage model with the crack band width equal to the cell
size along the crack normal (the default). The same bar is run
on 4, 8 and 16 cells. The cell next to the middle of the bar has a 5 % lower
cracking stress (set with `setFields` in `0/crackingStress`), so the crack
opens there. The lateral faces are free, so the bar is in uniaxial stress.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>The three meshes, with the weak cell in orange</figcaption>
</figure></div>

The material is elastic with \( E \) = 200 GPa and \( \nu \) = 0.3. The weak
cell cracks at \( \sigma_w \) = 123.5 MPa with linear softening and
\( G_f \) = 11 J/m². Since the crack strain is spread over the cell size
\( h \), the crack opening \( w = e\,h \) and the end stress do not depend on
\( h \):

\[
    u = \frac{\sigma L}{E} + w,
    \qquad
    w = \frac{2 G_f}{\sigma_w} \left( 1 - \frac{\sigma}{\sigma_w} \right)
\]

after the peak, until the crack is fully open at \( w = 2 G_f/\sigma_w \)
and the stress is zero. The bar is shorter than \( 2 E G_f/\sigma_w^2 \)
= 0.29 mm, so the softening is stable under displacement control. The
dissipated energy per unit crack area, the area under the stress–displacement
curve, must equal \( G_f \) on every mesh.

The case uses `multiMaterialCorrection` (type `uniform`): the face
displacements then account for the jump of the crack strain between cells,
so the crack stays in one cell. Without it the cell strains are smoothed
over the neighbours, the crack spreads over several cells and about twice
\( G_f \) is dissipated.

<div style="text-align: center;"><figure>
<img src="stress_displacement.png" alt="run test to generate figure" width="80%">
<figcaption>End stress versus end displacement on the three meshes</figcaption>
</figure></div>

`Allrun` copies `baseCase` into `N4`, `N8` and `N16`, sets the number of
cells and the weak-cell zone, and runs each copy there.

OFFBEAT matches the analytical curve on all three meshes: stress differences
of 7e-6 (4 cells), 3e-5 (8 cells) and 3e-4 (16 cells) of \( \sigma_w \), and
dissipated energies within 2e-4 of \( G_f \) (11.0 J/m²).

## Verification thresholds

The test passes if, on each mesh, the end stress differs from the analytical
curve by less than 0.1 % of \( \sigma_w \) and the dissipated energy differs
from \( G_f \) by less than 0.1 %.
