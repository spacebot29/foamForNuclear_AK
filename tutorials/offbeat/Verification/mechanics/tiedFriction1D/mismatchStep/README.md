# Tied friction: mismatch in the lower half of the stack only

Verification case of the axial friction in the 1.5D `modifiedPlaneStrain` approach
(`frictionModel tied`, see [the overview](../README.md)). Same rod and materials as
[fullStick](../fullStick/README.md) (gap 1 µm, closed everywhere by the 15 MPa coolant pressure). Fuel and clad
of the lower half are heated from 293 to 443 K (one flat step, then 10 steps); the upper half stays at 293 K.
\( \mu = 0.07 \); 4, 10, 20 and 40 slices.

The fuel expands more than the clad only in the lower half, so the strain mismatch of fuel and clad steps from
\( S \) to zero at mid-height. The case checks where the slip zone lies when the mismatch changes along the rod.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

## Expected result

The stack stands on the bottom plug, so the fuel at a height moves along the clad by the sum of the mismatch of
all slices below it. Far below the step the fuel is stuck with the stick value \( S \) = -919 N; far above it the
fuel is stuck with no friction (\( T \) = 5.3 N, the gas load on the fuel top). In between, the fuel slides over
a zone around the step, not only below it: below the step the hot fuel grows longer than the clad, above the step
the cold fuel is carried up by it. \( T \) changes by the capacity per metre, \( q_u = \mu \, p_u \, 2 \pi R_f \)
= 20.7 kN/m above the step (11.5 MPa) and \( q_l \) = 34.0 kN/m below it (18.9 MPa, the hot fuel presses
harder). The slip zone reaches a distance \( a \) above the step and \( c \) below it; the fuel at both ends does
not move, and the force changes by \( |S| \):

\[
    q_u a^2 = q_l c^2, \qquad q_u a + q_l c = |S| \quad\Rightarrow\quad
    c = \frac{|S|}{\sqrt{q_u q_l} + q_l}, \quad a = c \sqrt{q_l / q_u}
\]

which gives \( a \) = 19.6 mm and \( c \) = 15.3 mm at 443 K (with a uniform capacity the zone is centred on the
step, `mismatchStep` in `frictionReference.py`). The reference for the comparison is the exact Coulomb solution
step by step (`frictionReference.py`) with the contact pressure and gap of the run.

## Result

<div style="text-align: center;"><figure>
<img src="T_profile_mu0.07.png" alt="run test to generate figure" width="100%">
<figcaption>Friction force along the stack at three time steps for 40 slices (left) and its difference to the reference (right)</figcaption>
</figure></div>

Largest differences over all slices and time steps (force in units of the largest stick value, 919 N):

| slices | force T | axial strains | contact pressure | top-down sweep against the reference |
|---|---|---|---|---|
| 4 | 1.6e-6 | 3.2e-10 | 0.03 % | 1.3e-1 |
| 10 | 1.6e-6 | 1.3e-8 | 0.03 % | 3.2e-1 |
| 20 | 1.6e-6 | 3.0e-8 | 0.03 % | 3.8e-1 |
| 40 | 1.6e-6 | 8.7e-8 | 0.03 % | 4.1e-1 |

With 40 slices the run agrees with the closed form above to 0.02 N. The contact pressure of every slice agrees
with the thick-tube solution of that slice also next to the step: in the 1.5D approach the slices are coupled
only by the axial forces. The last column shows how far a top-down sweep that decides each face from the slices
above it only (`sweep_offbeat`) would be: it keeps the whole upper half stuck and puts the slip zone below the
step only, up to 379 N off, with the clad elongation 6.6 µm short (64.1 instead of 70.6 µm).

Run `./Allrun` (cases and comparison) or `./Alltest`.
