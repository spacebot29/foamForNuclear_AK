# Smeared Cracking: Uniaxial Tension

A single cubic cell of side \( L \) = 0.1 mm is stretched along \( x \) under
uniaxial stress, using the `smearedCracking` damage model. The left, bottom and
back faces are symmetry planes, the front and top faces are traction free, and
the displacement of the right face follows the history shown below: loading
past the cracking stress, unloading into compression, and reloading until the
crack is fully open.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry, boundary conditions and imposed strain history</figcaption>
</figure></div>

The material is elastic with \( E \) = 200 GPa and \( \nu \) = 0.3. The crack
opens at \( \sigma_{cr} \) = 130 MPa and softens linearly with a fracture energy
\( G_f \) = 11 J/m² spread over \( h = L \). The analytical solution follows from
\( \varepsilon = \sigma/E + e \) with the softening law

\[
    \sigma = \sigma_{cr} \left( 1 - \frac{e}{e_u} \right),
    \qquad
    e_u = \frac{2 G_f}{\sigma_{cr} h}
\]

unloading along the secant to the origin, and full compressive stress once the
crack is closed. When the crack is fully open, the work done on the cell
equals the fracture energy per unit volume, \( G_f/h \).

The comparison between OFFBEAT and the analytical solution is shown below.

<div style="text-align: center;"><figure>
<img src="sigma_epsilon.png" alt="run test to generate figure" width="75%">
<figcaption>Axial stress versus axial strain over the full load history</figcaption>
</figure></div>

OFFBEAT reproduces the analytical curve: the largest stress difference is
3e-6 of \( \sigma_{cr} \) and the dissipated energy differs from \( G_f/h \)
by 5e-5 (relative).

## Verification thresholds

The test passes if the largest stress difference from the analytical solution
is below 0.1 % of \( \sigma_{cr} \) and the dissipated energy is within 1 % of
\( G_f/h \).
