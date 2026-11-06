# 2D Hunt flow

Tags: [![badge](https://img.shields.io/badge/MHD-onePhaseMHD-blue.svg)]()


## Description

This tutorial shows the MHD solver `onePhaseMHD` on Hunt's flow: the fully
developed laminar flow of a liquid metal in a square duct, in a uniform
magnetic field normal to two of its walls (Hunt, 1965). The walls normal to
the field (Hartmann walls) are perfect electrical conductors; the walls
parallel to it (side walls) are insulating. The induced current returns
through the Hartmann walls, the flow in the core is strongly braked, and most
of the flow rate is carried by two jets along the side walls. The tutorial
reproduces the Hunt case of Morozov (2026), Table 4.1.

The solver uses the inductionless approximation: it solves the electric
potential `Pot` with a current-conservative scheme, and adds the Lorentz
force to the momentum equation (see the MHD user guide).

| Parameter | Value |
|---|---|
| Duct | square, half-width a = 12.5 mm; one cell (10 mm) along the flow (z), periodic |
| Mesh | 80 x 80 cells in the cross section, graded toward the walls (smallest cell 2 um): about 4 cells in the Hartmann layers (a/Ha = 12.5 um) and 20 in the side layers (a/sqrt(Ha) = 0.4 mm) |
| Magnetic field | B0 = 3.82 T along y |
| Fluid (PbLi-like, constant properties) | density 9402 kg/m3, viscosity 1.8e-3 Pa s, electrical conductivity 7.89e5 S/m |
| Hartmann number | Ha = B0 a sqrt(sigma/mu) = 999.7 |
| Mean velocity | u0 = 0.01 m/s, imposed by the `meanVelocityForce` fvOption |
| Reynolds number, interaction parameter | Re = rho u0 a/mu = 650; N = Ha^2/Re = 1500 |
| Electrical walls | `Pot` fixedValue 0 on the Hartmann walls (`horizontal_walls`), zeroGradient on the side walls (`vertical_walls`) |
| Time stepping | 600 steps of 0.05 s (30 s), PIMPLE with 4 outer and 4 pressure correctors; no energy equation |

The flow is driven by the `meanVelocityForce` fvOption
(`system/fluidRegion/fvOptions`), which adjusts a uniform pressure-gradient
source G = -dp/dz at every pressure correction so that the mean velocity is
u0. The log prints it after each correction, in Pa/m:

    Pressure gradient source: uncorrected Ubar = 0.01, pressure gradient = 11149

The result is the MHD pressure-drop coefficient K of Morozov (2026),
dp/dz = -(mu u0/a^2) K, that is K = G a^2/(mu u0) = 8.6806 G.


## How to run

    ./Allrun     # mesh (log.blockMesh) and GeN-Foam (log.GeN-Foam)
    ./Allclean   # back to the initial state

`./Alltest` cleans the case, runs it and compares K with the analytical value.
It writes `test.out` and returns a non-zero exit status if the run fails or
if K is out of tolerance.


## Expected result

| | K | against 95860 |
|---|---|---|
| Analytical, Ha = 1000 (Morozov 2026, Table 4.1; Mueller and Buehler 2001) | 95860 | |
| Analytical, Ha = 999.7 (series solution) | 95822 | -0.04 % |
| Morozov (2026), simulation | 96110 | +0.26 % |
| This tutorial, 80 x 80 cells, 30 s | 96780 | +0.96 % |
| Same, run to 50 s (converged) | 96763 | +0.94 % |
| Same, 60 x 60 cells, 50 s | 97526 | +1.74 % |
| Same, 120 x 120 cells, 50 s | 96234 | +0.39 % |

- **Convergence in time.** K approaches its final value from above: +8.9 % at
  5 s, +2.6 % at 10 s, +1.08 % at 20 s, +0.96 % at 30 s (the end of the run)
  and +0.94 % from 40 s on (against 95860). At 30 s it is 0.02 % above its
  converged value.
- **Discretisation.** The difference from the analytical value decreases at
  second order with the mesh (60 x 60, 80 x 80 and 120 x 120 cells above,
  observed order 2.0-2.1). Extrapolated to zero cell size, K is within 0.02 %
  of the analytical value at Ha = 999.7: the +0.94 % of this mesh is a
  discretisation error, mostly from the thin Hartmann and side layers.
- **The test** (`Alltest`) accepts K within 1.5 % of 95860. The expected
  difference is +0.96 % (discretisation +0.98 %, end time +0.02 %, Ha = 999.7
  instead of 1000 -0.04 %); the rest is a margin. The test fails for an error
  of the size of the inlet/outlet bias (-22 %, below) or of insulating
  Hartmann walls (-99 %).


## Notes

- **Why periodic.** With one cell along the flow, an inlet/outlet set-up
  (`flowRateInletVelocity` at the inlet, `fixedFluxPressure` for `p_rgh`, a
  fixed outlet pressure) biases the pressure drop: the same mesh and solver
  settings give K = 74551 (-22 %) when K is computed from the inlet and outlet
  pressures. The periodic set-up is the one of Morozov (2026, p. 25) and of
  the verification cases.
- **Pressure level.** The fluid is incompressible, so the level of `p_rgh` is
  arbitrary; it is 0 (`pRefValue 0`). In fully developed flow `p_rgh` is
  nearly uniform over the cross section, and at a level of 1e5 Pa its
  normalised residual is dominated by round-off: the GAMG solver then stops at
  its iteration limit at every solve.
- **Restart.** In OpenFOAM v2606, `meanVelocityForce` writes its pressure
  gradient to `<time>/fluidRegion/uniform/momentumSourceProperties` but reads
  it from `<time>/uniform/`, so a restart starts from a zero gradient
  (log: `Initial pressure gradient = 0`). With `relaxation 1` the first
  pressure correction restores it: restarted from 10 s, the gradient at the
  end of each of the next 10 time steps was the same as in the uninterrupted
  run, to all printed digits. Copying the file to `<time>/uniform/` makes the
  solver read it (`Reading pressure gradient from file`), which matters with
  a smaller relaxation.
- **Variants.** For insulating Hartmann walls (Shercliff's flow, K = 1029),
  set `Pot` to `zeroGradient` on `horizontal_walls`; the potential then takes
  its level from `PotRefCell`/`PotRefValue` in `system/fluidRegion/fvSolution`.
  Hartmann walls of finite conductivity can be modelled with
  `thinConductiveWall`, or as a solid region: see the tutorial
  `2D_HuntFlowExplicitWalls`.


## References

- J. C. R. Hunt, "Magnetohydrodynamic flow in rectangular ducts", Journal of
  Fluid Mechanics 21 (1965) 577-590, doi:10.1017/S0022112065000344.
- U. Mueller, L. Buehler, *Magnetofluiddynamics in Channels and Containers*,
  Springer, 2001, pp. 47-49.
- I. Morozov, *Magnetohydrodynamic Solver Development for Liquid Metal Fusion
  Blanket Simulation in foamForNuclear*, MSc thesis, ETH Zurich, 2026,
  section 4.1 and Table 4.1.
