# 2D Hunt flow with heated walls

Tags: [![badge](https://img.shields.io/badge/MHD-onePhaseMHD-blue.svg)]() [![badge](https://img.shields.io/badge/MHD-electricalConduction-blue.svg)]() [![badge](https://img.shields.io/badge/ThermalMechanics-extendedThermoMechanics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-picardLoopNoFluid-orange.svg)]()


## Description

This tutorial shows how to model conducting duct walls whose temperature
sets their electrical conductivity: one wall mesh, solved by two region
solvers, one for the heat conduction and one for the electric potential. It
is the duct of `2D_HuntFlowExplicitWalls` (fully developed flow at Ha = 1000,
insulating side walls, Hartmann walls of conductance ratio about 1e-3). One
Hartmann wall is heated by a volumetric source, the other is cooled from
outside. The heat crosses the liquid metal, and the two walls end up about
216 K apart. The electrical conductivity of the hot wall is lower, and so is
the pressure drop.

The test checks the coupled chain end to end: heat source -> wall
temperature -> mapping to the electrical wall -> sigma_w(T) -> wall
potential -> pressure drop.

Three regions:

- `fluidRegion`, solved by `onePhaseMHD`: the fluid of
  `2D_HuntFlowExplicitWalls` (same mesh, properties, fields and periodic
  driving by `meanVelocityForce`), with its energy equation. Its Hartmann
  walls are two patches, `fluidRegion_to_heatedWall` (y = a) and
  `fluidRegion_to_cooledWall` (y = -a).
- `wallTM`, solved by `extendedThermoMechanics` (OFFBEAT, heat conduction
  only): the two Hartmann walls, y = +-(a ... a + t_w) for |x| < a, in the
  cell zones `heatedWall` and `cooledWall`. The conductivity k_w(T) is an
  OFFBEAT `polynomial`. The heat source q''' is in the zone `heatedWall`
  (`heatSource timeDependentVhgr`, constant in time).
- `wallE`, solved by `electricalConduction`: the electric potential in the
  same two walls, with sigma_w(T), a polynomial of the sigma model.

The two wall regions have the same mesh (`system/wallTM/blockMeshDict`;
`Allrun` builds `wallE` from it). Their interface patches are `mappedWall`
patches that sample the fluid:

- **Temperature.** The fluid's patches are mapped to `wallTM`. On both sides
  `T` uses `compressible::turbulentTemperatureCoupledBaffleMixed`:
  temperature and heat flux are continuous.
- **Potential.** The fluid's `Pot` names its neighbour in `wallE` itself
  (`sampleRegion`, `samplePatch` in `0/fluidRegion/Pot`).
  `electricallyCoupledMixed` on both sides makes the potential and the normal
  current continuous.
- **Mapping.** At the start of each sweep of the region loop, the
  temperature of `wallTM` is copied to `wallE` (`mappings` in
  `system/regionsDict`, `mapMethod mapNearest`). `wallE` then updates
  sigma_w(T) before each potential solution. The default method,
  `cellVolumeWeight`, gives the same values but is slower to set up. `direct`
  stops on these two separate walls (it maps only the first connected part
  of a mesh).

The regions are solved in turn by `picardLoopNoFluid`, 6 sweeps per time
step, as in `2D_HuntFlowExplicitWalls`. On the fluid side of both
interfaces, the condition relaxes the wall potential that the fluid receives
between these sweeps (`relaxation IQN-ILS` in `0/fluidRegion/Pot`), so that
the coupled potentials converge in a few sweeps. The thermal coupling of the
fluid and `wallTM` is not relaxed, and converges more slowly (see below).

| Parameter | Value |
|---|---|
| Fluid | as `2D_HuntFlowExplicitWalls`: half-width a = 12.5 mm, 80 x 80 cells, B0 = 3.82 T (Ha = 999.7), mean velocity 0.01 m/s; k_f = 14.5 W/m/K |
| Walls | thickness t_w = 0.25 mm (t_w/a = 0.02), 1 cell across, 80 cells along x |
| Heat source | q''' = 5e8 W/m3 in the heated wall (y > a), i.e. q'' = q''' t_w = 125 kW/m2 |
| Thermal boundaries | outer face of the cooled wall at T0 = 600 K; outer face of the heated wall, wall ends and side walls insulated; no buoyancy (g = 0) |
| Wall thermal conductivity | k_w(T) = 22 + 0.0105 T W/m/K (T in K) |
| Wall electrical conductivity | sigma_w(T) = 39450 (1 - 1e-3 (T - 600)) S/m: 39450 S/m at 600 K, as in `2D_HuntFlowExplicitWalls` (c = 1e-3) |
| Heat capacities | 1000 times smaller than the physical ones (see below) |
| Coupling | `picardLoopNoFluid`, 6 sweeps per time step (`maxIterations 6`, `maxResidual 0`), `tightPotentialCoupling` in the fluid and in `wallE`, `relaxation IQN-ILS` on the fluid side of the interfaces |
| Time stepping | 800 steps of 0.05 s (40 s), PIMPLE with 1 outer and 4 pressure correctors |
| Output | `wallTM` writes only `T` (`writeFields (T)`); function objects write the wall temperatures, the heat flux through the cooled face and the source power at every step (`postProcessing/wallTM/`) |

The material properties are **illustrative**, of the magnitude of a steel.
They are not the data of a real material. The wall conductivity is that of
`2D_HuntFlowExplicitWalls` at 600 K (c = sigma_w t_w/(sigma a) = 1e-3).
Its temperature coefficient, -0.1 % per K, is of the size of that of steels.

K is defined as in `2D_HuntFlow`: dp/dz = -(mu u0/a^2) K, that is
K = G a^2/(mu u0) = 8.6806 G, with G the pressure gradient that the log
prints ("pressure gradient = ...", in Pa/m).

**Shorter thermal transient.** With the physical heat capacities, heat
diffuses across the duct in about a minute ((2a)^2/alpha_f = 78 s in the
fluid). Here the temperature does not act on the flow: there is no
buoyancy, the fluid properties are constant, and the wall temperature acts
only through sigma_w. So the specific heats of the fluid (192.45 ->
0.19245 J/kg/K) and of the wall (650 -> 0.65 J/kg/K) are 1000 times smaller.
The steady state is unchanged. The thermal diffusion time across the duct
becomes 0.08 s, less than two time steps. The temperature then converges as fast
as the explicit coupling between the fluid and the wall allows (see below).


## How to run

    ./Allrun     # meshes of the three regions and GeN-Foam (log.GeN-Foam)
    ./Allclean   # back to the initial state

`./Alltest` cleans the case, runs it and checks the results against the
expected values below. It writes `test.out` and returns a non-zero exit
status if the run fails or if a result is out of tolerance. The run takes
about 2 minutes on one core: 132 s on an idle machine with 10 unrelaxed
sweeps per step, and the relaxed 6 sweeps take 0.86 times as long (the two
run side by side).


## Expected results

### Temperature: analytical solution

At steady state the flow is along z, the empty direction, so heat crosses
the fluid by conduction only. All the x-boundaries are insulated and the
source is uniform in x. So T depends on y only. The heat flux
q'' = q''' t_w crosses the fluid and the cooled wall. In the walls the
Kirchhoff variable

    Phi(T) = int k_w dT = k0 T + k1 T^2/2       (k_w = k0 + k1 T)

makes the problem linear:

- **cooled wall** (-a - t_w < y < -a), linear in Phi:
  Phi(T) = Phi(T0) + q'' (y + a + t_w), so Phi(T_ic) = Phi(T0) + q'' t_w;
- **fluid** (-a < y < a), linear: T = T_ic + q'' (y + a)/k_f, so
  T_ih = T_ic + q'' 2a/k_f;
- **heated wall** (a < y < a + t_w), with s = y - a:
  Phi(T) = Phi(T_ih) + q''' (t_w s - s^2/2); the peak, at the insulated
  outer face, is Phi(T_peak) = Phi(T_ih) + q''' t_w^2/2.

T = (-k0 + sqrt(k0^2 + 2 k1 Phi))/k1 inverts Phi. The `Alltest` evaluates
these formulas.

| | Analytical | This tutorial, 40 s | Difference at 40 s | Difference at 150 s |
|---|---|---|---|---|
| T_ic, fluid / cooled wall [K] | 601.104014 | 601.104003 | -1.1e-5 K | +3e-7 K |
| T_ih, heated wall / fluid [K] | 816.621256 | 816.619140 | -2.1e-3 K | +1.2e-5 K |
| T_peak, outer face of the heated wall [K] | 817.132257 | 817.130097 | -2.2e-3 K | -3.2e-5 K |
| Heat flux through the cooled face [W/m2] | 125000 | 124998.779 | -9.8e-6 | +1.1e-7 |
| Power out through the cooled face / source power | 1 | 1 - 9.8e-6 | | 1 + 1.1e-7 |

- **The walls are nearly isothermal**: 1.10 K across the cooled wall and
  0.51 K across the heated one, against 215.5 K across the fluid.
- **At 40 s the temperatures are still 2.1e-3 K below their steady values.**
  The thermal coupling of the fluid and the wall has not fully converged
  yet (see "Convergence and run length" below), and the cooled face lets
  out 9.8e-6 less heat than the source puts in.
- **At steady state (150 s)** what remains is the finite-volume error of
  the heated wall and the Joule heating. OFFBEAT evaluates the conductivity
  at a boundary face with the temperature of the cell (k_w(T_cell)), not
  with the mean temperature of the half cell: with one cell across the wall
  this gives -4.5e-5 K on the peak (computed from the formulas above), and
  -3.4e-5 K with the Joule heating below.
- **Joule heating.** `onePhaseMHD` adds |J|^2/sigma to the energy equation of
  the fluid. Here it is 3.6e-6 W per 10 mm of duct, against the 31.25 W that
  cross the fluid (1.2e-7). It raises the temperatures by at most 2.5e-5 K;
  it is the +1.2e-5 K of T_ih and the +1.1e-7 of the energy balance at
  steady state. It is not in the analytical solution, and it is far below
  the tolerances.

### Pressure drop

| Case | K at 40 s | K at 150 s |
|---|---|---|
| `2D_HuntFlowExplicitWalls`: both walls at 39450 S/m (600 K) | 2010.816 | 2008.98 |
| This tutorial (three regions) | 1904.50 | 1902.34 |
| Two-region reference: `2D_HuntFlowExplicitWalls` with sigma_w(T) at the converged wall temperature of this tutorial, frozen | 1904.57 | 1902.35 |
| This tutorial without the heat source (T = 600 K everywhere) | 2010.816 | |

With 10 unrelaxed sweeps per step (the settings before the relaxation),
the same runs gave 2011.875, 1905.36, 1905.28 and 2011.875 at 40 s.

- **The heated wall conducts less**, and K is 5.29 % lower than with
  uniform walls at 600 K. The thin-wall series solution (Hunt 1965,
  extended to two Hartmann walls of different conductance) predicts
  -5.293 % at Ha = 999.7. It uses c = t_w sigma_w/(sigma a), with sigma_w at
  the mean analytical temperature of each wall: c = 0.783e-3 (heated wall)
  and 0.999e-3 (cooled wall).
- **Frozen-conductivity reference.** It has the same wall conductivity, but
  not the thermal region, the mapping or the thermal transient. It gives the
  same K to 3.6e-5 at 40 s, and to 4.6e-6 at 150 s. The two runs approach
  the steady state along different paths: here the conductivity of the hot
  wall falls during the first 25 s, and the relaxation acts on each
  interface patch separately, while the reference has a single interface
  patch.
- **Without the heat source**, the three regions give the K of
  `2D_HuntFlowExplicitWalls`, 2010.816 at 40 s. The velocity fields agree to
  the last written digit, and the wall potential is identical.

### Convergence and run length

From a run to 150 s (3000 steps), the last step at which each quantity is
farther from its value at 150 s than:

| Quantity | 0.1 K or 1e-2 | 1e-3 K or 1e-3 | 1e-5 K or 1e-4 |
|---|---|---|---|
| Peak wall temperature | 531 | 852 | 1171 |
| Temperature, fluid / cooled wall | 163 | 484 | 806 |
| Heat flux through the cooled face (relative) | 317 | | 638 |
| K (relative) | 237 | 848 | 1986 |

- **The temperature converges in about 1200 steps.** The heat capacities
  are small, so the limit is the explicit coupling between the fluid and the
  wall: each sweep exchanges interface temperatures, and the error falls by
  e every 416 sweeps, i.e. every 69 time steps with 6 sweeps per step (42
  with 10). The rate is set by the conductance of the wall's half cell,
  2 k_w/t_w, against that of the fluid, k_f/2a: their ratio, 400, is close
  to the number of sweeps per e-fold. The relaxation of the potential does
  not act on this thermal coupling.
- **K converges more slowly**: the error falls by e every 440 steps, about
  as with 10 unrelaxed sweeps (470). The limit is the approach of the flow to
  its steady state (`2D_HuntFlowExplicitWalls`).
- **Run length: 800 steps (40 s)**, as `2D_HuntFlowExplicitWalls`. The
  temperatures are then within 2.2e-3 K of their steady values, and K is
  0.11 % above its value at 150 s. The K tests compare with references at
  the same 40 s, so that this offset cancels. With 1000 steps the
  temperatures would be within 1.2e-4 K.


## Tests and tolerances

The `Alltest` checks:

| Test | Expected | Tolerance | This tutorial |
|---|---|---|---|
| 1. T_peak, T_ih, T_ic | analytical | 1e-2 K | -2.2e-3, -2.1e-3, -1.1e-5 K |
| 1. Heat flux through the cooled face | q''' t_w = 125 kW/m2 | 1e-4 (relative) | -9.8e-6 |
| 2. Power out through the cooled face | source power, 31.25 W | 1e-4 (relative) | -9.8e-6 |
| 3. K | 1904.566 (frozen-conductivity reference, 40 s) | 2e-4 (relative) | -3.6e-5 |
| 4. K/K_uniform - 1, K_uniform = 2010.816 (`2D_HuntFlowExplicitWalls`, 40 s) | -5.293 % (thin-wall series) | 0.1 % (absolute) | -5.287 % |

The tolerances come from a mesh and time study: two other meshes, run to
150 s, each with its own uniform-wall and frozen-conductivity references
(with 10 unrelaxed sweeps per step), and the runs above with the relaxation.

| Mesh (fluid; cells across the wall), coupling | Largest temperature error, 40 s / 150 s | Heat flux, energy balance, 40 s / 150 s | K/K_uniform - 1, 40 s / 150 s | K/K_frozen - 1, 40 s |
|---|---|---|---|---|
| 60 x 60; 1, 10 sweeps | 3.3e-5 K / 3.3e-5 K | 1.1e-7 / 1.1e-7 | -5.308 % / -5.324 % | +6.4e-5 |
| 80 x 80; 1, 10 sweeps | 3.3e-5 K / 3.2e-5 K | 1.1e-7 / 1.1e-7 | -5.294 % / -5.308 % | +4.6e-5 |
| 120 x 120; 2, 10 sweeps | 0.014 K / 1.2e-5 K | 6.4e-5 / 1.1e-7 | -5.298 % / -5.296 % | +1.6e-4 |
| 80 x 80; 1, IQN-ILS 6 sweeps (this tutorial) | 2.2e-3 K / 3.2e-5 K | 9.8e-6 / 1.1e-7 | -5.287 % / -5.308 % | -3.6e-5 |

- **Temperatures.** The finite-volume solution of this 1-D problem does not
  depend on the mesh: the profiles are linear in the fluid and in the cooled
  wall, and the value on the insulated face of the heated wall equals the
  exact peak for any number of cells across the wall. At steady state what
  remains is the boundary conductivity of OFFBEAT (-3.3e-5 K with one cell,
  1e-6 K with two) and the Joule heating. At 40 s the error is that of the
  thermal coupling: 2.2e-3 K here; 0.014 K with two cells across the wall
  and 10 sweeps, where the coupling is twice as slow. The tolerance, 1e-2 K,
  is 4.6 times the error of this tutorial.
- **Heat flux and energy balance.** 9.8e-6 at 40 s, for the same reason;
  1.1e-7 at steady state, the Joule heating. The tolerance is 1e-4.
- **K against the frozen-conductivity reference.** -3.6e-5 here; with 10
  unrelaxed sweeps the offset was +4.6e-5, and +1.6e-4 with two cells
  across the wall. The tolerance, 2e-4, is 5.5 times the offset of this
  tutorial.
- **K against the uniform wall.** On all meshes, both couplings and at both
  times the relative difference is within 0.03 % (absolute) of the
  thin-wall series, -5.293 %. The tolerance is 0.1 %.

What the tests catch:

- **A broken T -> sigma chain** (no mapping, sigma_w not updated, wrong
  sigma_w(T)): K equals that of the uniform wall, 5.3 % off. That is 26
  times the tolerance of test 3 and 53 times that of test 4.
- **A wrong heat source, k_w(T) or fluid conductivity:** errors of tenths of
  a kelvin or more in test 1. With k_w = 22 W/m/K constant, for example,
  T_ic would be 0.32 K too high, 32 times the tolerance.
- **Heat lost or created** (energy balance), at 1e-4 of the source power.

**K references.** The K references of tests 3 and 4 are runs of the
two-region tutorial `2D_HuntFlowExplicitWalls` at 40 s, with the same fluid
and coupling settings (`relaxation IQN-ILS`, 6 sweeps). They must be
recomputed if those settings change.

To recompute the frozen-conductivity reference:

1. Copy `2D_HuntFlowExplicitWalls`.
2. Write the converged wall temperature of this tutorial (`T` of `wallTM`
   from a longer run, internal field) into `0/wallRegion/T`, with
   zeroGradient patches. The two wall meshes have the same cells in the same
   order.
3. Set `sigmaCoeffs (63120 -39.45 0 0 0 0 0 0)` in
   `constant/wallRegion/sigmaProperties`.
4. Run it to 40 s. `electricalConduction` reads `T` once, and sigma_w stays
   frozen.


## References

- I. Morozov, *Magnetohydrodynamic Solver Development for Liquid Metal Fusion
  Blanket Simulation in foamForNuclear*, MSc thesis, ETH Zurich, 2026,
  section 4.1.1 and Table 4.2.
- J. C. R. Hunt, "Magnetohydrodynamic flow in rectangular ducts", Journal of
  Fluid Mechanics 21 (1965) 577-590, doi:10.1017/S0022112065000344.
