# Tied friction: contact over the lower half of the stack

Third case of the verification of the axial friction in the 1.5D `modifiedPlaneStrain` approach
(`frictionModel tied`, see [the overview](../README.md)). Same rod and materials as
[fullStick](../fullStick/README.md), but with a gap of 5 µm, which stays open under the 15 MPa coolant pressure at
293 K. The clad and the lower half of the fuel are heated from 293 K to 593 K, the upper half of the fuel only to
443 K (one flat step, then 10 steps). The lower half of the fuel expands more than the clad and closes the gap in
the first heating step (30 K); the upper half stays cooler and its gap stays open (1.4 µm at the end).
\( \mu = 0.15 \); 4, 10, 20 and 40 slices (an even number, so that the contact zone ends at a slice face).

The case checks that friction acts only where fuel and clad touch: from the top of the stack the friction force
must stay zero through the open slices, although their stick value is not zero (the cooler fuel is shorter than
the clad there), and build up only in the contact zone.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

## Expected result

Coulomb friction with the stack standing on the bottom plug: in the open upper half \( T = 0 \). The contact zone
(0 to 50 mm) behaves like the rod of [slipZone](../slipZone/README.md) with its top at 50 mm: a slip zone from
the top of the contact zone downwards, in which \( T \) changes by the capacity per metre
\( q = \mu \, p \, 2 \pi R_f \), and a stuck part below with the stick value. The open part above does not change
this, because it lies above the contact zone (the fuel there is carried along by the contact zone, it does not
push on it). The contact pressure grows from 1 MPa (first contact) to 14.2 MPa (\( q \) = 55 kN/m at 593 K), so
the force also depends on the loading history; the reference is the exact Coulomb solution step by step
(`frictionReference.py`) with the contact pressure and the gap of the run.

## Result

<div style="text-align: center;"><figure>
<img src="T_profile_mu0.15.png" alt="run test to generate figure" width="100%">
<figcaption>Friction force along the stack at three time steps for 40 slices (left) and its difference to the reference (right)</figcaption>
</figure></div>

Largest differences over all slices and time steps (force in units of the largest stick value, 1835 N):

| slices | force T | axial strains | contact pressure |
|---|---|---|---|
| 4 | 2.1e-5 | 7.3e-6 | 0.14 % |
| 10 | 4.2e-5 | 1.4e-5 | 0.14 % |
| 20 | 4.6e-5 | 1.6e-5 | 0.14 % |
| 40 | 5.3e-5 | 1.8e-5 | 0.14 % |

The friction force is zero in every open slice, and in the contact zone it agrees with the reference to 0.1 N
(-1833 N at the bottom at 593 K). The contact pressure of every slice, also next to the edge of the contact
zone, agrees with the thick-tube solution of that slice: in the 1.5D approach the slices are coupled only by the
axial forces.

Run `./Allrun` (cases and comparison) or `./Alltest`.
