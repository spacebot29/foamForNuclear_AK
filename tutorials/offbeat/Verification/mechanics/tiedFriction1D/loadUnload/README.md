# Tied friction: heating and cooling (load, unload, reload)

Fourth case of the verification of the axial friction in the 1.5D `modifiedPlaneStrain` approach
(`frictionModel tied`, see [the overview](../README.md)). Same rod and materials as
[fullStick](../fullStick/README.md), with \( \mu = 0.07 \). Fuel and clad, always at the same temperature, are
heated, cooled back, reheated and heated further: 293 → 443 → 293 → 443 → 593 → 368 K, 10 time steps per phase
(the temperature rise of the first phase, 150 K, gives a stick value \( |S| = 922 \) N; 593 K gives twice that).
The case checks that the friction force remembers the earlier slip when the load is reversed. The code has no slip
state: the memory is the strain mismatch of fuel and clad kept from the last time step.

In the first time step the gap (1 µm) is open (no coolant pressure) and a spring of 1 kN between the tops of fuel
and clad compresses the fuel column alone (`springModulus 1e3`, `springPreCompression 1`: the force changes by
less than 0.05 N with the elongations; the reference includes the change). From the second step on the coolant
pressure closes the gap. The preload keeps the fuel column in compression (at least -321 N), so that the limit for
stacked pellets (no tension, `fuelColumnTension false`) never acts; [noTension](../noTension/README.md) is the same
case without the preload. 5, 10, 20 and 40 slices.

Two variants differ only in the coolant pressure:

- **pConstant**: the coolant pressure is changed with the temperature (18.1 MPa at 293 K to 2.8 MPa at 593 K) so
  that the contact pressure stays at 14.46 MPa (16 MPa for a rigid contact, `coolantForContact` in `makeCase.py`).
  The friction capacity per metre is then constant, \( q = \mu \, p \, 2 \pi R_f \) = 26.1 kN/m.
- **pThermal**: constant coolant pressure (15 MPa). The fuel expands more than the clad, so the contact pressure
  follows the temperature: 11.5 MPa at 293 K, 26.3 MPa at 593 K. It falls in every cooling phase.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

## Expected result

With a constant capacity \( q \), a change \( \Delta S \) of the stick value after an earlier state
\( T_{old}(z) \) gives a new slip zone from the top of the stack while the rest keeps its force plus
\( \Delta S \) (Masing rule of a frictional bar[^1]):

\[
    T(z) = \min\bigl(q\,(L - z),\; T_{old}(z) + \Delta S\bigr) \quad (\Delta S > 0), \qquad
    T(z) = \max\bigl(-q\,(L - z),\; T_{old}(z) + \Delta S\bigr) \quad (\Delta S < 0)
\]

- Heating to 443 K: slip over \( |S|/q \) = 35 mm at the top, \( T = S = -922 \) N below (stuck).
- Cooling back to 293 K: the slip reverses over the top 17.7 mm (half the length), where the friction now pulls
  the fuel up, up to \( |S|/2 = +461 \) N; below the reversal the old ramp stays, and the stuck part goes back to
  \( T = 0 \).
- Reheating to 443 K gives back the profile of the first heating; 593 K gives \( S = -1849 \) N with a slip zone
  of 71 mm; cooling to 368 K gives a reverse zone of 26.5 mm with \( T \) up to +691 N, and -462 N below.

The reference is the exact Coulomb solution step by step (`frictionReference.py`) with the contact pressure and
gap of the run; for constant \( q \) it is the formula above (self-test of `frictionReference.py`), and the run
agrees with the formula to 0.2 N at the slice centres.

## Result: contact pressure held constant

<div style="text-align: center;"><figure>
<img src="T_profile_pConstant.png" alt="run test to generate figure" width="100%">
<figcaption>Friction force along the stack after heating (step 12), cooling (22), heating to 593 K (42) and cooling to 368 K (52), 40 slices (left), and its difference to the reference (right)</figcaption>
</figure></div>

Largest differences over all slices and time steps (force in units of the largest stick value, 1844 N):

| slices | force T | axial strains | contact pressure |
|---|---|---|---|
| 5 | 1.6e-6 | 2.6e-7 | 0.07 % |
| 10 | 1.6e-6 | 2.6e-7 | 0.07 % |
| 20 | 2.8e-6 | 5.0e-7 | 0.07 % |
| 40 | 2.6e-6 | 4.3e-7 | 0.07 % |

The reversal of the slip, the residual force after cooling and the reloading follow the Masing rule to 0.005 N.

## Result: contact pressure following the temperature

<div style="text-align: center;"><figure>
<img src="T_profile_pThermal.png" alt="run test to generate figure" width="100%">
<figcaption>Same with constant coolant pressure: OFFBEAT (circles) against the exact Coulomb solution (lines)</figcaption>
</figure></div>

| slices | force T | axial strains | contact pressure | top-down sweep against the reference |
|---|---|---|---|---|
| 5 | 1.6e-6 | 2.6e-7 | 0.08 % | 6.3e-2 |
| 10 | 1.6e-6 | 2.6e-7 | 0.08 % | 1.25e-1 |
| 20 | 1.6e-6 | 2.6e-7 | 0.08 % | 1.37e-1 |
| 40 | 1.6e-6 | 2.6e-7 | 0.08 % | 1.56e-1 |

The run agrees with the Coulomb solution as closely as with constant contact pressure, also through the
cooling phases. This is the case where a simpler method fails, and the last column shows by how much: a
sweep down the stack that decides each face from the slices above it (`sweep_offbeat` in
`frictionReference.py`) is off by up to 287 N at the end (40 slices, 21 mm below the top: 580 N instead of
293 N), with the clad elongation off by 5.7 µm out of 318 µm (1.8 %).

Why: during heating the slip zone builds a ramp with the slope \( q \) of the hot state. On cooling the contact
pressure, and with it \( q \), falls (by 3.9 % in the first cooling step). The old ramp is now steeper than the new
capacity can hold, so the fuel below the new reverse slip zone keeps sliding a little, and it carries the fuel
above it along (the stack stands on the bottom plug). In Coulomb friction a face that moves has its friction at
the limit. The sweep sees only the slices above a face: it gives the face just below the reverse slip zone a
friction of 93 % of its capacity although the fuel there moves by 0.24 µm along the clad (40 slices, first
cooling step). The code solves the whole stack together and gives that face its full capacity. With constant
or rising contact pressure the sweep and the Coulomb solution are the same (pConstant above,
[slipZone](../slipZone/README.md)).

Run `./Allrun` (cases and comparison) or `./Alltest`.

[^1]: The Masing rule for unloading of a bar held by Coulomb friction: on reversal the slip starts again from the
     loaded end with twice the friction resistance per unit of load change, so the reverse slip zone is half as
     long as the forward one, e.g. the unloading of a fibre in a fibre pull-out test.
