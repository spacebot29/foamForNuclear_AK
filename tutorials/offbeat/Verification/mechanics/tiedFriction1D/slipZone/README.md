# Tied friction: slip zone at the top of the stack

Second case of the verification of the axial friction in the 1.5D `modifiedPlaneStrain` approach
(`frictionModel tied`, see [the overview](../README.md)). Same rod, materials, loads and heating as
[fullStick](../fullStick/README.md), but with a friction coefficient \( \mu = 0.07 \) that is too small to
keep fuel and clad stuck over the whole stack.

The fuel and the clad stay stuck near the bottom plug. At the top of the stack the friction force
\( T \) cannot reach the stick value, so the fuel slides along the clad there. The friction capacity per
metre is \( q = \mu \, p \, 2 \pi R_f \) (47.4 kN/m at 593 K, where the contact pressure \( p \) is 26.3 MPa), and
the slip length \( \ell = |S|/q \) grows with the heating up to 39 mm at 593 K (\( |S| = 1844 \) N is the
stick value of the full-stick case). The case uses 5, 10, 20 and 40 slices.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

## Expected result

With a uniform contact pressure the friction force along the stack, with \( z \) measured from the
bottom plug and \( L \) the stack height, is[^1]

\[
    T(z) = S \,\min\!\left(1, \frac{q\,(L - z)}{|S|}\right)
\]

a ramp that grows with \( q \) from zero at the top to the stick value \( S \) over the slip length, then
constant: \( T \) changes between neighbouring slice centres by at most the capacity of the contact
between them. This holds for one load step with a constant \( q \). Here the contact pressure, and with
it \( q \), grows with the temperature (11.5 MPa before the heating, 26.3 MPa at 593 K), so the force in the
slip zone also depends on the loading history. The reference is therefore `frictionReference.py`, which
carries the state of the friction from step to step; for one load step with constant \( q \) it reproduces
the formula above exactly (self-test of `frictionReference.py`). As in
[fullStick](../fullStick/README.md) the reference takes the contact pressure and the gap of every slice from
the run.

## Result

<div style="text-align: center;"><figure>
<img src="T_profile_mu0.07.png" alt="run test to generate figure" width="100%">
<figcaption>Friction force along the stack at three time steps for 40 slices (left) and its difference to the reference (right)</figcaption>
</figure></div>

Largest differences over all slices and time steps (force in units of the largest stick value, 1844 N):

| slices | force T | axial strains | contact pressure |
|---|---|---|---|
| 5 | 1.6e-6 | 1.5e-7 | 0.08 % |
| 10 | 1.6e-6 | 3.6e-7 | 0.08 % |
| 20 | 1.7e-6 | 5.4e-7 | 0.08 % |
| 40 | 1.6e-6 | 4.5e-7 | 0.08 % |

The friction force at the slice centres agrees with the reference to 0.003 N and does not depend on the
number of slices; the slip zone (16 of 40 slices at 593 K, 40 mm) and the stuck zone are reproduced.

## Relaxation: the result must not depend on it

The same case with the strain relaxed (`relax 0.5`) gives the same friction force (1.6e-6 to 1.7e-6 for 5 to 40 slices).

An earlier option, `frictionRelax`, relaxed the friction force itself from one solution of the displacement
equation to the next. With 0.3 the force was 1 to 5 % off the reference and with 0.1 12 to 20 %. A time step ends
when the displacement has converged, which happened while the relaxed force still had about 30 % of that step's
change to go, and fuel and clad stuck together keep the strain mismatch that this leaves for all later steps.
With 30 outer iterations per step forced, `frictionRelax 0.1` gave the exact result. The option was introduced
to stop a slice whose contact opens and closes between iterations from switching its friction on and off. It was
removed; instead only the capacity of a slice whose capacity jumps back and forth between iterations is relaxed,
and the time step converges only when that capacity has settled (`frictionTolerance`), so the result does not
depend on the relaxation. In this case no slice jumps, and the friction force is the same as without it.

Run `./Allrun` (cases and comparison) or `./Alltest`.

[^1]: Shear-lag problem of a rod pulled out of a sleeve with Coulomb friction, e.g. the fibre pull-out model
     of a fibre in a matrix. The constant ramp follows from the force balance of the sliding part:
     \( dT/dz = -q \).
