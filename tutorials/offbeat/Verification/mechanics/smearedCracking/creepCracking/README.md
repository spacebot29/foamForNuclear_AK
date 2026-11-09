# Smeared Cracking: Creep and Cracking in One Cell

A single cubic cell of side \( L \) = 0.1 mm is loaded under uniaxial stress
along \( x \), as in the `uniaxialTension` case, but the material also creeps.
The `smearedCracking` damage model is combined with the `misesPlasticCreep`
law (no yielding) and a linear `powerLaw` creep model. The test checks the
coupling between the two inelastic strains: in OFFBEAT the creep law sees the
stress of the cracked cell from the previous outer iteration, and the crack
update runs on the creep-corrected stress.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry, boundary conditions and imposed strain history</figcaption>
</figure></div>

The material is elastic with \( E \) = 200 GPa and \( \nu \) = 0.3. The crack
opens at \( \sigma_{cr} \) = 130 MPa and softens linearly with
\( G_f \) = 11 J/m² over \( h = L \) (\( e_u \) = 1.69·10⁻³). The creep strain
rate is \( \dot\varepsilon_c = B\,\sigma/\sigma_C \) per hour, with
\( B \) = 5·10⁻⁴ and \( \sigma_C \) = 100 MPa, so a stress held at fixed
strain relaxes with a time constant \( \sigma_C/(E B) \) = 1 h.

The imposed strain history (time step 5 s) goes through:

1. compression to \( -10^{-3} \) (−198 MPa), held 1.4 h: creep relaxes the
   stress to −50 MPa;
2. return to zero strain: the creep strain left in the cell puts it in
   tension (118 MPa after the crack opens), the same mechanism that cracks a
   pellet centre at power reduction after creep at power;
3. hold for 1.9 h at zero strain: creep relaxes the stress with the crack
   open, and the crack unloads along the secant;
4. compression again: the crack closes and the cell creeps in compression;
5. slow tension ramp: the crack reopens and softens while creep is active,
   up to full opening.

The reference is the same one-dimensional problem solved with crack and creep
together in each time step (backward Euler, same time steps):

\[
    \varepsilon = \frac{\sigma}{E} + e + \varepsilon_c,
    \qquad
    \Delta\varepsilon_c = \frac{B\,\Delta t}{\sigma_C}\,\sigma,
\]

with the softening and secant unloading law of `uniaxialTension` for the
crack strain \( e \). The comparison is shown below.

<div style="text-align: center;"><figure>
<img src="history.png" alt="run test to generate figure" width="75%">
<figcaption>Axial stress (top), crack and creep strain (bottom) versus time</figcaption>
</figure></div>

OFFBEAT matches the reference to about 10⁻¹⁰ (stress relative to
\( \sigma_{cr} \), strains relative to \( e_u \)), with 2 to 3 outer
iterations per time step.

## Verification thresholds

The test passes if the largest stress difference from the reference is below
0.1 % of \( \sigma_{cr} \) and the largest crack and creep strain differences
are below 0.1 % of \( e_u \).
