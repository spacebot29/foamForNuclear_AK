# Tied friction: no tension in the pellet stack

Fifth case of the verification of the axial friction in the 1.5D `modifiedPlaneStrain` approach
(`frictionModel tied`, see [the overview](../README.md)). It is [loadUnload](../loadUnload/README.md) with the
contact pressure held at 14.46 MPa, but without the spring preload: the only axial load on the fuel column is the
gap gas on its top, 5.3 N (0.1 MPa on \( \pi R_f^2 \)). Heating, cooling, reheating and heating further,
293 → 443 → 293 → 443 → 593 → 368 K, 10 time steps per phase, \( \mu = 0.07 \), 5, 10, 20 and 40 slices.

On cooling the clad shrinks less than the fuel, and near the top of the stack friction pulls the fuel upwards: a
bar would be put in tension, up to +461 N after the first cooling. A stack of pellets cannot carry tension: the
pellets lift off each other instead. With `fuelColumnTension false` (the default) the friction force in a slice
is limited so that the fuel axial force stays at or below zero, \( T \le \) spring + gas load = 5.3 N; with
`fuelColumnTension true` the column is treated as one bar. The two variants are compared with the exact Coulomb
solution with and without that limit.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

## Expected result

- **tension** (`fuelColumnTension true`): the Masing profiles of [loadUnload](../loadUnload/README.md), with
  \( T \) up to +461 N after cooling to 293 K and +691 N after cooling from 593 to 368 K (the spring preload
  changes only the axial force in the fuel, not the friction).
- **noTension** (`fuelColumnTension false`): the same as long as \( T \le 5.3 \) N; where the Masing profile would
  be higher, \( T = 5.3 \) N and the fuel axial force is zero.

The reference is the exact Coulomb solution step by step (`frictionReference.py`), with the bound
\( T_j \le U_j \) added to the minimisation for the noTension variant (the self-test of `frictionReference.py`
checks this against a general optimiser). The contact pressure and the gap are taken from the run.

## Result

<div style="text-align: center;"><figure>
<img src="T_profile_noTension.png" alt="run test to generate figure" width="100%">
<figcaption>Friction force along the stack, no tension in the fuel column, 40 slices (left), and its difference to the reference (right)</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="T_profile_tension.png" alt="run test to generate figure" width="100%">
<figcaption>The same with fuelColumnTension true</figcaption>
</figure></div>

Largest differences over all slices and time steps (force in units of the largest stick value, 1844 N):

| variant | slices | force T | axial strains | contact pressure |
|---|---|---|---|---|
| noTension | 5, 10, 20, 40 | 1.6e-6 | 0.4e-7 to 1.8e-7 | 0.07 % |
| tension | 5, 10 | 1.6e-6 | 0.4e-7 to 2.9e-7 | 0.07 % |
| tension | 20, 40 | 2.6e-6 to 2.8e-6 | 7.8e-7 to 8.6e-7 | 0.07 % |

Without tension the friction force never exceeds 5.28 N and the fuel axial force never exceeds 0 N; with tension
the fuel column carries up to +679 N. The two variants differ by up to 679 N in the friction force and by 10 µm in
the clad elongation (out of 246 µm at 593 K). Both agree with the reference to 0.005 N.

Run `./Allrun` (cases and comparison) or `./Alltest`.
