# Mazars Damage: Tension–Compression Cycle

A single cubic cell follows the tension–compression path of Fig. 2 in
Mazars, Hamon and Grange, *A new 3D damage model for concrete under
monotonic, cyclic and dynamic loadings*, Materials and Structures 48 (2015),
using the `mazars` damage model with the concrete parameters of the paper
(Table 1, Kupfer tests). All six faces have `fixedDisplacement` with
\( \mathbf{u} = \boldsymbol{\varepsilon}(t)\,\mathbf{x} \) at the face
centre, with lateral strains \( -\nu\,\varepsilon_{xx} \), so the cell is in
uniaxial stress along \( x \).

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and imposed axial strain (points of Fig. 2 of the paper)</figcaption>
</figure></div>

The parameters are \( E \) = 30 GPa, \( \nu \) = 0.21,
\( \varepsilon_{t0} \) = 1.1e-4, \( \varepsilon_{c0} \) = 3e-4,
\( A_t \) = 1, \( B_t \) = 1e4, \( A_c \) = 1.25 and \( B_c \) = 517.
The path checks that:

- tension softens after the peak at A and unloads along the secant (B to O);
- in compression the crack closes and the full initial stiffness is
  recovered (O to C), then compression damage grows (C to D);
- tension after compression reloads with the tension damage of B, not the
  compression damage of D (O to B to E), and the reverse (O to D to F).

The reference solution in `test.py` is an independent implementation of
Eqs. (9)–(21) of the paper, evaluated at the same time steps. With these
parameters the uniaxial strengths are 3.3 MPa in tension and 28.9 MPa in
compression (measured in the Kupfer tests: 3.2 and 32.7 MPa).

<div style="text-align: center;"><figure>
<img src="stress_damage.png" alt="run test to generate figure" width="100%">
<figcaption>Axial stress versus strain (left) and damage versus time (right)</figcaption>
</figure></div>

## Verification thresholds

The test passes if the largest difference of any stress component from the
reference is below 1e-6 of the tensile strength \( E\,\varepsilon_{t0} \)
and the largest damage difference is below 1e-6.
