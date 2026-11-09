# Smeared Cracking: Multiple Cracks

A single cubic cell of side \( L \) = 0.05 mm follows a fully imposed,
homogeneous strain history, using the `smearedCracking` damage model with
exponential softening and shear retention. All six faces have
`fixedDisplacement` with \( \mathbf{u} = \boldsymbol{\varepsilon}(t)\,\mathbf{x} \)
at the face centre, so the cell strain equals \( \boldsymbol{\varepsilon}(t) \).
The history has five stages: tension along \( x \) opens the first crack, a
shear strain then rotates the principal stresses, tension along \( y \) opens a
second crack, all strains return to zero and the cell is finally compressed
along \( x \).

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry, crack planes and imposed strain history</figcaption>
</figure></div>

The material is elastic with \( E \) = 200 GPa and \( \nu \) = 0.3. Cracks open
at \( \sigma_{cr} \) = 130 MPa with exponential softening

\[
    \sigma_{nn} = \sigma_{cr} \exp\left( -\frac{e}{e_f} \right),
    \qquad
    e_f = \frac{G_f}{\sigma_{cr} h}
\]

with \( G_f \) = 11 J/m² and \( h = L \), and the shear stress on a cracked
plane is \( \beta \) = 0.2 times the uncracked one. The case checks that:

- the first crack opens normal to \( x \) and the crack frame stays along
  \( x, y, z \) when the shear rotates the principal stresses;
- the shear stress across the cracked planes is reduced by \( \beta \);
- the second crack opens normal to \( y \) when its normal stress reaches
  \( \sigma_{cr} \), coupled to the first crack through \( \lambda \);
- both cracks unload along the secant and close, after which the cell carries
  the full compressive stress.

The reference solution in `test.py` is an independent implementation of the
same model: at each time step it minimises the crack energy of the three
planes with a projected Newton method.

<div style="text-align: center;"><figure>
<img src="stress_crack.png" alt="run test to generate figure" width="100%">
<figcaption>Stresses (left) and crack strains (right) versus time</figcaption>
</figure></div>

OFFBEAT matches the reference: the largest stress difference is 6e-10 of
\( \sigma_{cr} \), the crack frame deviates from \( (x, y, z) \) by 3e-16, and
two crack planes exist at the end.

## Verification thresholds

The test passes if the largest difference of any stress component from the
reference is below 0.01 % of \( \sigma_{cr} \), the crack frame stays along
\( x, y, z \) to round-off, and two crack planes exist at the end.
