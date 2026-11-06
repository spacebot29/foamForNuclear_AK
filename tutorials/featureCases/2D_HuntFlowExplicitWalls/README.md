# 2D Hunt flow with explicit conducting walls

Tags: [![badge](https://img.shields.io/badge/MHD-onePhaseMHD-blue.svg)]() [![badge](https://img.shields.io/badge/MHD-electricalConduction-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-picardLoopNoFluid-orange.svg)]()


## Description

This tutorial shows how to model electrically conducting duct walls as a
solid region coupled to the liquid metal. It is the duct of `2D_HuntFlow`
(fully developed flow at Ha = 1000, insulating side walls), with Hartmann
walls of finite conductivity: wall conductance ratio
c = sigma_w t_w/(sigma a) = 1e-3, as in Morozov (2026), Table 4.2. At this
c the wall and the Hartmann layers (conductance about sigma a/Ha) carry
similar parts of the return current, and K is about twice that of insulating
walls.

Two regions:

- `fluidRegion`, solved by `onePhaseMHD`: the fluid of `2D_HuntFlow` (same
  mesh, properties, field and periodic driving by `meanVelocityForce`). Its
  Hartmann walls form the patch `fluidRegion_to_wallRegion`.
- `wallRegion`, solved by `electricalConduction` (charge conservation in the
  wall, laplacian(sigma_w Pot) = 0): the two Hartmann walls, y = +-(a ... a +
  t_w) for |x| < a, with insulated outer surfaces (`outer`) and ends (`ends`).
  The wall is 2-D (`empty` front and back) and has the same face
  distribution along x as the fluid, so that the interface faces match.

The interface patches are `mappedWall` patches that sample each other
(`system/*/blockMeshDict`). On both sides `Pot` uses
`electricallyCoupledMixed`, which makes the potential and the normal current
continuous across the interface. The regions are solved in turn by
`picardLoopNoFluid` (`system/regionsDict`), several times per time step. On
the fluid side, the condition relaxes the wall potential that the fluid
receives between these sweeps (`relaxation IQN-ILS`), so that the coupled
potentials converge in a few sweeps.

| Parameter | Value |
|---|---|
| Fluid | as `2D_HuntFlow`: half-width a = 12.5 mm, 80 x 80 cells, B0 = 3.82 T (Ha = 999.7), mean velocity 0.01 m/s |
| Wall | thickness t_w = 0.25 mm (t_w/a = 0.02), 1 cell across, 80 cells along x |
| Wall conductivity | sigma_w = c sigma a/t_w = 39450 S/m (c = 1e-3) |
| Coupling | `picardLoopNoFluid`, 6 sweeps per time step (`maxIterations 6`, `maxResidual 0`), `tightPotentialCoupling` in both regions, `relaxation IQN-ILS` on the fluid side of the interface |
| Time stepping | 800 steps of 0.05 s (40 s), PIMPLE with 1 outer and 4 pressure correctors |

The result is K, defined as in `2D_HuntFlow`: dp/dz = -(mu u0/a^2) K, that
is K = G a^2/(mu u0) = 8.6806 G, with G the pressure gradient that the log
prints ("pressure gradient = ...", in Pa/m).


## How to run

    ./Allrun     # meshes of both regions and GeN-Foam (log.GeN-Foam)
    ./Allclean   # back to the initial state

`./Alltest` cleans the case, runs it and compares K with the analytical
value. It writes `test.out` and returns a non-zero exit status if the run
fails or if K is out of tolerance. The run takes about 2 minutes on one
core.


## Expected result

| | K | against 2021 |
|---|---|---|
| Analytical, thin wall, Ha = 1000 (Morozov 2026, Table 4.2) | 2021 | |
| Analytical, thin wall, Ha = 999.7 (series solution) | 2020.4 | -0.03 % |
| Morozov (2026), explicit wall (thickness not stated) | 1977 | -2.18 % |
| This tutorial, 40 s | 2010.8 | -0.50 % |
| Same, run to 150 s (converged) | 2009.0 | -0.59 % |
| Thin-wall condition (`thinConductiveWall`, c = 1e-3) on the same fluid mesh | 2012.2 | -0.44 % |

- **Convergence.** K approaches its final value from above: 2027.3 at 10 s,
  2015.7 at 20 s, 2012.3 at 30 s and 2010.8 at 40 s, the end of the run,
  where it is 0.09 % above its converged value. It is within 0.1 % of it
  from step 763.
- **Discretisation.** The thin-wall condition on the same fluid mesh, the
  model of the analytical solution, gives K 0.44 % below it: this is the
  discretisation error. The explicit wall gives 0.16 % less than the
  thin-wall condition: the effect of the wall thickness, which the thin-wall
  model neglects.
- **The test** (`Alltest`) accepts K within 1.5 % of 2021, as for
  `2D_HuntFlow`: the expected difference is -0.50 %. The test fails if the
  wall carries no current (insulating Hartmann walls: K = 1029, -49 %), or
  if the potentials are coupled only once per time step (below: +19 % at
  40 s).


## Notes on the coupling

The electric coupling between the regions is partitioned: each region sees
the potential of the other from its last solution. Without relaxation, the
coupled potentials converge slowly, by a factor of about 0.97 per sweep.
With `relaxation IQN-ILS` (a quasi-Newton update of the wall potential that
the fluid receives, built from the earlier sweeps of the same time step),
6 sweeps per time step bring K within 0.1 % of its steady value after about
760 time steps. On the mesh of this tutorial (1 cell across the wall),
800 steps:

| Coupling | Sweeps per step | K at 40 s | against the converged 2009.0 | CPU time |
|---|---|---|---|---|
| IQN-ILS (this tutorial) | 6 | 2010.8 | +0.09 % | 113 s |
| IQN-ILS | 5 | 2011.8 | +0.14 % | 103 s |
| IQN-ILS | 8 or 10 | 2010.8 | +0.09 % | 129-139 s |
| no relaxation | 5 | 2016.8 | +0.39 % | 98 s |
| no relaxation | 10 | 2011.9 | +0.14 % | 135 s |
| no relaxation | 20 | 2010.9 | +0.09 % | 181 s |

(CPU times on a shared machine.) More sweeps than 6 do not lower K at 40 s:
the remaining 0.09 % is the approach of the flow to its steady state (next
notes). Earlier measurements without relaxation, with 2 cells across the
wall and one change at a time:

| Change (2 cells across the wall, no relaxation) | K at 40 s | against 2021 |
|---|---|---|
| none (10 sweeps) | 2017.6 | -0.17 % |
| 20 sweeps per time step (1.6 times the cost) | 2012.7 | -0.41 % |
| 5 sweeps per time step | 2036.1 | +0.75 % |
| without `tightPotentialCoupling` (one exchange per time step) | 2400.4 | +18.8 % |
| 4 outer correctors instead of 1 (2.6 times the cost) | 2023.8 | +0.14 % |

- **`tightPotentialCoupling`** (in `onePhaseMHD` and `electricalConduction`)
  solves both potentials again in the further sweeps of the loop; without
  it, the potentials are exchanged once per time step. The relaxation needs
  it in both regions: without it in the fluid the relaxation has no effect,
  and without it in the wall the fluid sees no new wall potential (the
  solver warns in both cases).
- **`relaxation IQN-ILS`** is set on the fluid side of the interface only;
  relaxing both sides does not converge (the solver warns). The option has
  been tested on 2-D ducts and on a 3-D blanket cell, where it converged the
  coupling only with the entries `freeLevel` and `reuseSteps`, in 25 to 45
  sweeps per step from the fifth step on (class page of
  `electricallyCoupledMixed`).
- **`maxResidual 0`.** With the relaxation, the condition prints a coupling
  residual (the larger of the residual and the change of the relaxed
  interface potential, relative to its range), and the loop can stop when
  it and the potential residuals are below `maxResidual`. Here, stopping at
  1e-6 or 1e-8 gives the same K at 40 s (7 and 9 sweeps per step on
  average). Close to a steady state, however, a stop above about 1e-10 can
  end the sweeps too early and leave a slowly decaying error (tests of the
  condition on a 2-D duct), so the tutorial makes a fixed number of sweeps.
  The coupling residual cannot fall below the tolerances of the potential
  solvers (here 1e-10 for `PotFinal` in the fluid): a stop on it needs
  `maxResidual` about 10 times above them. Without relaxation the potential
  residuals do not measure the coupling error: with `maxResidual 1e-6`,
  single-sweep steps alternated with full ones after about 700 steps, and K
  oscillated by 0.6 %.
- **One outer corrector** per time step: with the explicit wall coupling it
  reaches the steady state in fewer steps than 4, and each step costs 2.6
  times less (table above). Without the wall (`2D_HuntFlow`), one outer
  corrector converges much more slowly per step (K +1.8 % from the
  analytical value after 1000 steps, against +0.94 % with 4), so
  `2D_HuntFlow` keeps 4.
- **Cells across the wall.** One cell is enough for this thin wall; with 2
  cells the coupling converges about twice as slowly (table above). The
  thin-wall model holds for t_w << a: with t_w/a = 0.05 (2 cells), K at 40 s
  is 2000.4, 0.6 % below the thin-wall condition on the same mesh.
- **Time step.** The coupled solution converges per time step, not per unit
  of time: with a 4 times larger time step, K after the same number of steps
  is the same, with or without the relaxation. The limit is the
  under-relaxation of the flow (`U` 0.7, `p_rgh` 0.3), not the coupling.
- **Start from an approximate solution** for larger cases: the thin-wall
  condition on the same fluid mesh converges in about 200 steps; its `U`,
  `p_rgh` and `Pot` are a good initial state for the coupled case (MHD user
  guide, section "Coupling with solid walls").


## References

- I. Morozov, *Magnetohydrodynamic Solver Development for Liquid Metal Fusion
  Blanket Simulation in foamForNuclear*, MSc thesis, ETH Zurich, 2026,
  section 4.1.1 and Table 4.2.
- J. C. R. Hunt, "Magnetohydrodynamic flow in rectangular ducts", Journal of
  Fluid Mechanics 21 (1965) 577-590, doi:10.1017/S0022112065000344.
