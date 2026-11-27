# Tied friction: full stick and no friction

First case of the verification of the axial friction between fuel and clad in the 1.5D
`modifiedPlaneStrain` approach (`frictionModel tied`, see [the overview](../README.md)).
A stack of fuel pellets stands on a bottom plug inside its clad. Fuel and clad are heated together
from 293 K to 593 K. The fuel (E = 200 GPa, \( \alpha \) = 10e-6 1/K) expands more than the clad
(E = 100 GPa, \( \alpha \) = 6e-6 1/K), so friction has to move axial force between them.

The rod is 100 mm high, the fuel radius is 4.1 mm and the clad outer radius is 4.75 mm (clad inner
radius 4.101 mm, a gap of 1 µm that closes under the 15 MPa coolant pressure). The Poisson ratio is 0, so
the axial strain does not change the contact pressure. The gap gas is fixed at 0.1 MPa, there is no
spring and no coolant load on the clad ends. The rod is modelled with a wedge mesh (1.5D) with 5, 10
and 20 slices of equal height, one axial cell per slice. The first time step is flat (293 K), then 10
steps bring the temperature to 593 K.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

## Expected result

With \( \nu = 0 \) the axial strain of a slice follows from the force it carries,

\[
    \varepsilon_f = \alpha_f \Delta T + \frac{F_f + T}{EA_f}, \qquad
    \varepsilon_c = \alpha_c \Delta T + \frac{F_c - T}{EA_c}
\]

where \( T \) is the axial force that friction moves from the fuel to the clad above the slice centre
(\( T < 0 \): the fuel is compressed), \( F_f = -p_g \pi R_f^2 \) and \( F_c = p_g \pi R_{ci}^2 \) are the
gas loads, \( EA_f = 1.056 \cdot 10^7 \) N and \( EA_c = 1.805 \cdot 10^6 \) N.

- **Stuck** (\( \mu = 10 \)): both stay together, \( \varepsilon_f = \varepsilon_c \), which gives in every slice

\[
    T = -\frac{(\alpha_f - \alpha_c)\Delta T + F_f/EA_f - F_c/EA_c}{1/EA_f + 1/EA_c}
\]

  that is \( T = -1844.3 \) N at 593 K, a common strain of 2.825e-3 (0.2825 mm over 100 mm, between the
  free fuel 0.300 mm and the free clad 0.180 mm).
- **No friction** (\( \mu = 0 \)): \( T = 0 \), the fuel and the clad expand freely (3.000e-3 and 1.800e-3
  plus the small gas load strains).

The reference is computed by `frictionReference.py` and `postTools.py` from E, A, \( \alpha \), the
temperatures and the loads. The only input taken from the run is the contact pressure, which sets the
friction capacity; it is checked separately (see below).

## Result

<div style="text-align: center;"><figure>
<img src="T_profile_mu10.png" alt="run test to generate figure" width="100%">
<figcaption>Friction force along the stack (left) and its difference to the reference (right), full stick</figcaption>
</figure></div>

Largest differences over all slices and time steps (the force in units of the largest stick value,
1844 N):

| friction | slices | force T | axial strains | contact pressure |
|---|---|---|---|---|
| \( \mu = 10 \) | 5, 10, 20 | 1.6e-6 (0.003 N) | 2e-10 | 0.08 % |
| \( \mu = 0 \) | 5, 10, 20 | 2e-15 | 3e-9 | 0.08 % |

OFFBEAT reproduces the stick value to 0.003 N out of 1844 N in every slice and the friction force does
not depend on the number of slices. With \( \mu = 0 \) the friction force is exactly zero.

The contact pressure of the run plus the gap gas pressure (0.1 MPa, which also acts on the touching
surfaces) agrees within 0.08 % with the exact thick-tube (Lamé) solution for the overlap that the penalty
contact leaves (0.8 µm at 593 K): 26.30 + 0.10 MPa against 26.38 MPa. A rigid contact
would give 29.0 MPa; the soft contact lowers the pressure, and so the friction capacity, by 9 %.

Run `./Allrun` (cases and comparison) or `./Alltest`.
