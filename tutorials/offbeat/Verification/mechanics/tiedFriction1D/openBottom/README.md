# Tied friction: gap open over the lower half of the stack

Verification case of the axial friction in the 1.5D `modifiedPlaneStrain` approach
(`frictionModel tied`, see [the overview](../README.md)). Same rod and materials as
[contactBottom](../contactBottom/README.md), the other way round: the gap (5 µm) is open over the lower half of
the stack and closed over the upper half. Steps 1 and 2 have no coolant pressure, so the gap is open everywhere;
in step 2 the fuel of the upper half and the whole clad are heated to 443 K, the fuel of the lower half stays at
293 K. In step 3 the coolant pressure (15 MPa) closes the gap in the upper half only (contact pressure 6.9 MPa);
the lower half stays open (cooler fuel). Then the clad of the lower half is heated from 443 to 593 K in 10 steps.
\( \mu = 0.3 \); 4, 10, 20 and 40 slices. A spring preload of 2 kN (applied in step 1, `springModulus 1e3`,
`springPreCompression 2`) keeps the fuel column in compression.

The case checks the main point of Coulomb friction for a stack standing on the bottom plug: the friction force at
a height is decided by how the fuel moves there, and that movement comes from everything below. The heated open
part of the clad grows 45 µm longer than the fuel inside it and lifts the clad of the contact zone, while the
fuel there stands on the cool fuel below. The contact zone has no mismatch of its own (fuel and clad at the same
temperature, no change after contact), yet the bottom of the contact zone must slide.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

## Expected result

In the open part there is no friction, so \( T \) is constant there; its stick value is
\( S = \alpha_c \Delta T_c / C = 1380 \) N (\( C = 1/(EA)_f + 1/(EA)_c \)). The clad pulls the fuel of the contact
zone up: from the bottom of the contact zone the fuel slides over a length \( b \), where \( T \) grows by the
capacity per metre \( q = \mu \, p \, 2 \pi R_f \) = 53.1 kN/m; above that the contact zone is stuck with
\( T = 0 \). The slip length follows from the condition that the fuel at the top of the slip zone does not
move (the slip of the contact zone cancels the mismatch of the open part of length \( L_o \) = 50 mm):

\[
    b^2 + 2 L_o b = \frac{2 L_o S}{q}, \qquad T_{max} = q \, b
\]

which gives \( b \) = 21.4 mm and \( T_{max} \) = 1137 N (`openBottom` in `frictionReference.py`). The reference
for the comparison is the exact Coulomb solution step by step (`frictionReference.py`) with the contact pressure
and gap of the run.

## Result

<div style="text-align: center;"><figure>
<img src="T_profile_mu0.3.png" alt="run test to generate figure" width="100%">
<figcaption>Friction force along the stack at three time steps for 40 slices (left) and its difference to the reference (right)</figcaption>
</figure></div>

Largest differences over all slices and time steps (force in units of the largest stick value, 2766 N):

| slices | force T | axial strains | contact pressure | top-down sweep against the reference |
|---|---|---|---|---|
| 4 | 6.5e-7 | 7.7e-7 | 0.12 % | 1.7e-1 |
| 10 | 6.5e-7 | 7.7e-7 | 0.12 % | 3.2e-1 |
| 20 | 6.5e-7 | 7.7e-7 | 0.12 % | 3.6e-1 |
| 40 | 6.5e-7 | 7.7e-7 | 0.12 % | 3.9e-1 |

The friction force is zero in the stuck top of the contact zone and constant in the open part. With 40 slices it
agrees with the closed form to 0.4 N (1137 N, slip over 21 mm). The last column shows how far a top-down sweep
that decides each face from the slices above it only (`sweep_offbeat`) would be: it sees no mismatch in the
contact zone and gives only 66 N instead of 1137 N, with the clad 37 µm too long (245 instead of 208 µm).

Run `./Allrun` (cases and comparison) or `./Alltest`.
