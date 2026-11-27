# Tied friction of the 1.5D modified plane strain approach

Verification of the axial friction between fuel and clad in the 1.5D `modifiedPlaneStrain` approach
(`frictionModel tied` in `rheologyByMaterial`). The 1.5D rod is made of slices; each slice has one axial
strain, and the fuel and clad slices at the same height are coupled by the force that friction moves
between them. The cases test this force against references that do not use the OFFBEAT friction code.
The friction of the 2D/3D contact boundary condition is not tested here.

| case | what it tests | reference | status |
|---|---|---|---|
| [fullStick](fullStick/README.md) | fuel and clad stuck (\( \mu = 10 \)), and no friction (\( \mu = 0 \)) | closed form from E, A, \( \alpha \), \( \Delta T \) | passed |
| [slipZone](slipZone/README.md) | slip zone at the top of the stack, slice independence, relaxation | exact Coulomb solution, `frictionReference.py` | passed |
| [contactBottom](contactBottom/README.md) | contact over the lower half only: no friction where the gap is open | exact Coulomb solution | passed |
| [openBottom](openBottom/README.md) | gap open over the lower half: the open part below makes the contact zone slide from its bottom | exact Coulomb solution, closed form | passed |
| [loadUnload](loadUnload/README.md) | heating, cooling, reheating: reversal of the slip (Masing), spring preload | exact Coulomb solution (= Masing closed form at constant contact pressure) | passed, also when the contact pressure falls on cooling |
| [mismatchStep](mismatchStep/README.md) | mismatch in the lower half only: slip zone around the step | exact Coulomb solution, closed form | passed |
| [noTension](noTension/README.md) | same history without preload: no tension in the pellet stack (`fuelColumnTension`) | exact Coulomb solution with the no-tension limit | passed |

## Common set-up

A rod of 100 mm with a solid fuel of radius 4.1 mm in a clad of outer radius 4.75 mm, on a bottom plug;
wedge mesh with N slices of equal height, one axial cell each; constant fuel (UO2) and clad (Zircaloy)
properties with Poisson ratio 0, so that the axial strain does not change the contact pressure. The
temperatures of each slice and time step are prescribed (`thermalSolver readTemperature`, no
conduction). Unless a case says otherwise, the gap of 1 µm closes under the 15 MPa coolant pressure and
there is no spring (both can be changed: `pCoolTable`, `springModulus` in `makeCase.py`). The cases are written by
`makeCase.py`, run by `runCases.py` and compared with the references by `checkCases.py`
(`postTools.py` reads the friction debug output `DebugSwitches { byMaterial 1; }` of the log).

## Reference

`frictionReference.py` holds the closed forms and an exact solver of the Coulomb friction between fuel and
clad. In Coulomb friction a segment of the fuel sticks only if it does not move along the clad. The
stack stands on the bottom plug, so the movement at a height is the sum of the strain differences of
all the slices below it. The solver finds the friction forces for which this holds at all heights at once
(the force is at its limit only where the fuel moves, and opposes that movement). `python3
frictionReference.py` runs its self-test: the solver agrees with a general optimiser on 200 random
problems and with the closed forms of the load cases (slip zone, load-unload-reload, mismatch step,
open gap below the contact zone). The friction capacity of each slice is \( \mu \, p \, 2 \pi R_f h \); the
contact pressure \( p \) and the gap are taken from the run and the pressure is checked against the exact
thick-tube (Lamé) solution.

## Findings

- **Soft contact.** The contact is a penalty contact. It leaves an overlap (0.8 µm at 593 K) that lowers
  the contact pressure, and so the friction capacity, by 9 % compared with a rigid contact (26.3 and 29.0
  MPa). The pressure of the run plus the gap gas pressure (which acts also on the touching surfaces) agrees
  within 0.15 % with the exact solution of each slice for that overlap, also next to the edge of a contact
  zone and next to a temperature step.
- **Sliding decided from below (fixed).** A sweep down the stack that decides each face from the slices above
  it is the Coulomb solution when the mismatch is the same along the stack and the contact pressure stays the
  same or rises, also when the slip reverses and with the no-tension limit. Otherwise it is not, because the
  fuel at a height moves with everything that slides below it: with the gap open below the contact zone
  ([openBottom](openBottom/README.md): 66 N instead of 1137 N), with a mismatch only in part of the stack
  ([mismatchStep](mismatchStep/README.md): slip zone below the step only, 379 N off), and when the contact
  pressure falls, as on every cooling with a closed gap: sliding starts below a part that holds and carries it
  along, and a face that moves gets less than its full friction (loadUnload with constant coolant pressure:
  up to 16 % of the stick value, clad elongation 1.8 %). The code solves the whole stack at once, as the
  reference does (one pass down the stack keeping the cost as a function of the force, one pass back up), and
  agrees with the Coulomb solution to 5e-5 of the stick value or better in all cases; the column "T vs sweep"
  of `checkCases.py` shows how far the sweep would be.
- **Slices coupled radially on a fine mesh (fixed).** Without `multiMaterialCorrection`, the 1.5D mechanics
  dropped the axial part of the implicit operator (as intended: the slices are coupled only by the axial
  forces) but kept it in the explicit stress term. The radial displacement then had an axial stiffness of the
  wrong sign, linking every second slice: it came in identical pairs of neighbouring slices, zigzagged next to
  a temperature step or a contact edge (contact pressure up to 120 % off with 40 slices), and the iterations
  diverged once that term outweighed the hoop stiffness of the clad (40 slices of 2.5 mm, also with the gap
  open and no friction). The explicit gradient is now limited to the radial plane as well, as it already was
  with `multiMaterialCorrection` (used by most 1.5D cases, which do not change).
- **First time step (fixed).** If the temperature changed in the very first step of a run, or in the
  first step after a restart, the bottom slice got a friction force about 1 N off (0.06 % of the force
  at 593 K) and kept it for the whole run. The old-time axial strain was created only inside that step,
  and the first cell of the bottom slice (1/400 of its volume) already held the new strain when it was
  copied. The mechanics solver now creates the old-time strain at the start; a temperature change in the
  first step and a restart now give the same result as a flat first step and a continuous run. The cases
  still start with a flat step.
- **frictionRelax (removed).** The relaxation of the friction force between iterations made the result
  depend on it, by up to 20 % of the stick value; the option was removed (see [slipZone](slipZone/README.md)).

## Running

`./Allrun` (or `./Alltest`) in a case folder writes and runs the cases, compares them and draws the figures;
it needs the OpenFOAM and OFFBEAT environment. `./Allclean` removes the run folders.
