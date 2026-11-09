# Mazars Damage: Multiaxial Path with UO2 Parameters

A single cubic cell follows a fully imposed, homogeneous strain history,
using the `mazars` damage model with its default UO2 parameters at
\( T \) = 1550 K, above the 1500 K threshold for compression damage. All six
faces have `fixedDisplacement` with
\( \mathbf{u} = \boldsymbol{\varepsilon}(t)\,\mathbf{x} \) at the face
centre, so the cell strain equals \( \boldsymbol{\varepsilon}(t) \). The
history has five stages: triaxial tension, a shear-dominated state, a
compression-dominated state, unloading and tension along \( y \).

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and imposed strain history</figcaption>
</figure></div>

The material is elastic with \( E \) = 200 GPa and \( \nu \) = 0.3. At
1550 K the UO2 parameters are \( A_t \) = 3.5, \( B_t \) = 1750,
\( A_c \) = 0.292, \( B_c \) = 158.4, \( \varepsilon_{t0} \) = 1e-5 and
\( \varepsilon_{c0} \) = 1e-3. The case checks that:

- the triaxial factor \( r \) and the damage follow the model in mixed
  states, where \( r \) takes values between 0 and 1;
- compression damage grows above the temperature threshold;
- the tension damage is recovered in the final tension stage;
- the stress on every boundary face equals the cell stress, since the
  model updates the damage of boundary faces separately.

The reference solution in `test.py` is an independent implementation of
the model equations (see `mazarsDamageModel.yaml`), evaluated at the same
time steps.

<div style="text-align: center;"><figure>
<img src="stress_damage.png" alt="run test to generate figure" width="100%">
<figcaption>Stresses (left), damage and triaxial factor (right) versus time</figcaption>
</figure></div>

## Same history with `excludeAxialCmpt true`

`Allrun` repeats the case in `excludeAxial/` with `excludeAxialCmpt true`.
The principal direction closest to \( z \) (here exactly \( z \), as there
is no \( xz \) or \( yz \) strain) is removed from the equivalent strains
and the triaxial factor, and \( \sigma_{zz} \) is not damaged. `test.py`
reads the switch from `constant/solverDict` and applies the same rules to
the reference. The switch changes the result: in the first tension stage
the axial strain is compressive (\( \varepsilon_{zz} \) = -1.5e-4), so
removing it raises the strain trace and the damage grows from 0.44 to 0.56
at \( t \) = 1 s, while \( \sigma_{zz} \) stays undamaged (52 MPa instead
of 29 MPa).

<div style="text-align: center;"><figure>
<img src="stress_damage_excludeAxial.png" alt="run test to generate figure" width="100%">
<figcaption>With excludeAxialCmpt true: stresses (left, sigma_zz undamaged), damage and triaxial factor (right)</figcaption>
</figure></div>

## Verification thresholds

The test passes if the largest difference of any stress component from the
reference is below 1e-6 of the largest stress, the largest damage
difference is below 1e-6, and the boundary face stresses equal the cell
stress to 1e-8 of the largest stress.

Both runs match the reference to about 1e-11 (stress) and 5e-12 (damage).
