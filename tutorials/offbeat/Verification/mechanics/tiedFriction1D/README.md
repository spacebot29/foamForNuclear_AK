# Tied friction of the 1.5D modified plane strain approach

Verification of the axial friction between fuel and clad in the 1.5D `modifiedPlaneStrain` approach
(`frictionModel tied` in `rheologyByMaterial`). The 1.5D rod is made of slices; each slice has one axial
strain, and the fuel and clad slices at the same height are coupled by the force that friction moves
between them. The cases test this force against references that do not use the OFFBEAT friction code.
The friction of the 2D/3D contact boundary condition is not tested here.

| case | what it tests | reference | status |
|---|---|---|---|
| [1. fullStick](1_fullStick/README.md) | fuel and clad stuck ($\mu = 10$), and no friction ($\mu = 0$) | closed form from E, A, $\alpha$, $\Delta T$ | passed |
| [2. slipZone](2_slipZone/README.md) | slip zone at the top of the stack, slice independence, relaxation | exact Coulomb solution, `frictionReference.py` | passed |
| [3. contactBottom](3_contactBottom/README.md) | contact over the lower half only: no friction where the gap is open | exact Coulomb solution | passed |
| [4. openBottom](4_openBottom/README.md) | gap open over the lower half: the open part below makes the contact zone slide from its bottom | exact Coulomb solution, closed form | passed |
| [5. loadUnload](5_loadUnload/README.md) | heating, cooling, reheating: reversal of the slip (Masing), spring preload | exact Coulomb solution (= Masing closed form at constant contact pressure) | passed, also when the contact pressure falls on cooling |
| [6. mismatchStep](6_mismatchStep/README.md) | mismatch in the lower half only: slip zone around the step | exact Coulomb solution, closed form | passed |
| [7. noTension](7_noTension/README.md) | same history without preload: no tension in the pellet stack (`fuelColumnTension`) | exact Coulomb solution with the no-tension limit | passed |

## Common set-up

A rod of 100 mm with a solid fuel of radius 4.1 mm in a clad of outer radius 4.75 mm, on a bottom plug;
wedge mesh with N slices of equal height, one axial cell each; constant fuel (UO2) and clad (Zircaloy)
properties with Poisson ratio 0, so that the axial strain does not change the contact pressure. The
temperatures of each slice and time step are prescribed (`thermalSolver readTemperature`, no
conduction). Unless a case says otherwise, the gap of 1 µm closes under the 15 MPa coolant pressure and
there is no spring (both can be changed: `pCoolTable`, `springModulus` in `makeCase.py`).

Each case is run for several slice counts and variants (11 runs per case at most, a few seconds each), so the
OpenFOAM dictionaries are not stored in the case folders but written by a short Python script: `makeCase.py`
writes one run, `runCases.py` writes and runs all the runs of a case, and `checkCases.py` compares them with
the references and draws the figures (`postTools.py` reads the friction debug output
`DebugSwitches { byMaterial 1; }` of the log). The scripts use only numpy and matplotlib, not the
foamForNuclear Python API.

The contact is a penalty contact: it leaves a small overlap of fuel and clad (0.8 µm at 593 K), which lowers the
contact pressure, and so the friction capacity, by 9 % compared with a rigid contact (26.3 instead of 29.0 MPa).
The references take the contact pressure from the run, and the cases check it against the exact thick-tube
(Lamé) solution for that overlap.

## Reference

`frictionReference.py` holds the closed forms and an exact solver of the Coulomb friction between fuel and
clad. In Coulomb friction a segment of the fuel sticks only if it does not move along the clad. The
stack stands on the bottom plug, so the movement at a height is the sum of the strain differences of
all the slices below it. The solver finds the friction forces for which this holds at all heights at once
(the force is at its limit only where the fuel moves, and opposes that movement). The friction capacity of
each slice is $\mu \, p \, 2 \pi R_f h$; the contact pressure $p$ and the gap are taken from the run.

`python3 frictionReference.py` checks the solver itself, without OFFBEAT: on 200 small made-up problems
(3 to 11 slices, random strain mismatches, stiffnesses and friction capacities, a quarter of the slices with
the gap open, with and without the no-tension limit) it gives the same forces as a general minimiser (scipy)
to 1e-6, and it reproduces the closed forms of the slip zone, the load-unload-reload cycle, the mismatch step and
the open gap below the contact zone.

OFFBEAT solves the whole stack at once, as the reference does. A simpler sweep down the stack that decides each
face from the slices above it gives the same result only when the mismatch is the same along the stack and the
contact pressure stays the same or rises. Where this does not hold (cases 4, 5 and 6) the column
"T vs sweep" of `checkCases.py` shows how far such a sweep would be: up to 41 % of the stick value.

## Running

`./Allrun` (or `./Alltest`) in a case folder writes and runs the cases, compares them and draws the figures;
it needs the OpenFOAM and OFFBEAT environment. `./Allclean` removes the run folders.
