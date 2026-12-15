# 1D thermal MSR Point-Kinetics

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-pointKinetics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]()


## Description

A 1D loop model of a thermal Molten Salt Reactor (MSR) with point-kinetics
neutronics. Unlike a fast MSR, the core contains a graphite moderator
structure, so heat is deposited in both the salt and the solid graphite.
The tutorial demonstrates:

- how to use the `lumpedParameterStructure` power model to distribute
  fission heat between the salt and the graphite
- how to set a power density in both fluid and structural regions
- liquid-fuel point-kinetics with delayed neutron precursor (DNP) transport:
  precursors are advected by the flowing salt around the full loop
- `initPrecursorsLiquidFuel`: automatic initialization of the precursor
  spatial distribution at the start of a transient
- pseudo-time-stepping precursor initialization (`pseudoTimeSteps`,
  `pseudoTimeStepSize`, `pseudoTimeRelaxation`): a backward-Euler pseudo-time
  loop that converges the precursor field to flow-equilibrium before physical
  time-stepping begins, giving a more accurate and robust starting point
- `fuelZones`: restriction of the DNP fission source to the fissile core
  zone only, preventing spurious precursor production in non-fissile loop
  sections (heat exchanger, pump, legs)

The reactor geometry consists of a 1D loop with five cell zones: `core`
(fissile), `HotLeg`, `ColdLeg`, `hx` (heat exchanger), and `pump`.


## Cases

The tutorial runs five sequential cases.

### steadyState

Eigenvalue calculation to establish the initial neutron flux and temperature
distribution. Runs from t = 0 to t = 100 s.

### transient

Point-kinetics transient with liquid-fuel delayed neutron precursor (DNP)
transport. Precursors are advected by the salt flow around the loop. At the
start of the transient (t = 100 s), `initPrecursorsLiquidFuel true` triggers
a steady-state solve to distribute the precursors consistently with the flow
field before time-stepping begins. Runs from t = 100 s to t = 400 s.

### transientEnd

One-second continuation of `transient` (t = 400 s to t = 401 s), as in
`1D_MSR_pointKinetics`. `initPrecursorsLiquidFuel` is set to `false` in
`neutronicsProperties`, so the precursor fields and the restart state of
`transient` (`precEquilibriumReactivity`, the feedback references, the
point-kinetics state in `reactorState`) are read back rather than
re-initialized, and the run continues the transient.

The reduced-flow row of the table below is the equilibrium at the flow of
t = 400 s. To compute it, run this stage with `initPrecursorsLiquidFuel true`:
the precursors are then re-initialized at that flow, and GeN-Foam prints the
equilibrium `liquidFuelBeta` and `precEquilibriumReactivity` at the first
time step. Re-initializing also resets the reference precursor reactivity
while the feedback reference temperatures are kept from t = 100 s, so the
power then drops from the first time step on: only the values printed at the
first time step are the equilibrium values, the rest of that run is not a
physical transient.

### transient_substepping

Repeat of `transient` demonstrating the pseudo-time-stepping precursor
initialization feature. Two additions are made to `nuclearData`:

- `fuelZones ( core )` — restricts the DNP fission source to the fissile
  core zone only, preventing spurious precursor production in the loop
  sections.
- `pseudoTimeSteps 100; pseudoTimeStepSize 10.0; pseudoTimeRelaxation 1.0`
  — at the start of the transient, a backward-Euler pseudo-time loop runs
  100 steps of 10 s each (1000 s total pseudo-time >> 1/λ_min ≈ 80 s),
  driving the precursor spatial distribution to a well-converged
  flow-equilibrium state before the physical transient begins.

### transientEnd_substepping

One-second continuation of `transient_substepping` (t = 400 s to t = 401 s).
Cloned from `transient_substepping`, so `fuelZones` and pseudo-time-stepping
parameters are inherited. `initPrecursorsLiquidFuel` is set to `false` in
`neutronicsProperties`, so the precursor fields and `precEquilibriumReactivity`
are read from the restart folder rather than re-initialized. This verifies
that a restart without re-initialization continues the transient smoothly
(the power stays at its end-of-transient value).


## Key neutronics entries

| Entry | Dictionary | Default (`transient`) | Substepping cases |
|---|---|---|---|
| `initPrecursorsLiquidFuel` | `neutronicsProperties` | `true` | `true` (`transient_substepping`), `false` (`transientEnd_substepping`) |
| `fuelZones` | `nuclearData` | absent (all cells) | `( core )` |
| `pseudoTimeSteps` | `nuclearData` | absent (steady-state fallback) | `100` |
| `pseudoTimeStepSize` | `nuclearData` | — | `10.0` |
| `pseudoTimeRelaxation` | `nuclearData` | — | `1.0` |


## Analytic verification of the circulating delayed neutron fraction

Because the loop is 1-D, the circulating delayed neutron fraction can be
computed by hand and compared with the `liquidFuelBeta[pcm]` value printed in
`log.GeN-Foam` after the precursor initialization.

In this tutorial the one-group flux (used as source shape and weighting
function) is 1 in the `core` zone and 0 elsewhere. The fluid is laminar, so
`regionsDict` maps no turbulent viscosity `nut` and the precursor diffusion
coefficient, `nut/ScNoTurbulent + mu/(rho*ScNo)`, is its molecular part,
`mu/rho` with `ScNo` 1, about 2.4e-6 m2/s. This gives a core Peclet number
above 1e5, so diffusion changes the result by less than 0.01 pcm. The salt therefore behaves as plug flow with a uniform precursor
source and a uniform importance in the core.

Following a fuel parcel around the loop until it reaches a periodic steady
state, the fraction of group-i precursors that decay inside the core is

```
beta_i,circ / beta_i = 1 - (1 - exp(-lambda_i*tau_c)) * (1 - exp(-lambda_i*tau_l))
                           / ( lambda_i*tau_c * (1 - exp(-lambda_i*(tau_c + tau_l))) )
```

where `tau_c` is the transit time through the core and `tau_l` the transit time
through the rest of the loop. The circulating fraction is
`beta_circ = sum_i beta_i * (beta_i,circ / beta_i)`. This tends to `sum(beta)`
when the salt is stationary and to `sum(beta)*tau_c/(tau_c + tau_l)` for very
fast flow.

The transit times follow from the fuel volume fraction `alpha` of each zone and
the fuel volumetric flux `alphaPhi` of the fluid solution (cross-section 1 m2):
`tau = sum(alpha*L)/alphaPhi`. Here `alpha` is 0.2 in the graphite-moderated
`core`, 0.4 in `hx` and 1 elsewhere, so `sum(alpha*L)` is 0.60 m for the core and
7.80 m for the rest of the 12 m loop. The `Beta` and `lambda` values are the 8
groups in `nuclearData` (`sum(beta)` = 285.28 pcm).

| | `alphaPhi` [m3/s] | `tau_c` [s] | `tau_l` [s] | Analytic `beta_circ` [pcm] | GeN-Foam `liquidFuelBeta` [pcm] | Difference |
|---|---|---|---|---|---|---|
| Nominal flow (start of `transient` and `transient_substepping`, t = 100 s) | 0.2877 | 2.085 | 27.097 | 61.30 | 61.31 | +0.02 % |
| Reduced flow (t = 400 s, `transientEnd` with `initPrecursorsLiquidFuel true`) | 0.0930 | 6.449 | 83.798 | 110.98 | 111.03 | +0.04 % |

The GeN-Foam values are the equilibrium distributions computed by
`initPrecursorsLiquidFuel` at the start of `transient` and, for the reduced
flow, of `transientEnd` run with `initPrecursorsLiquidFuel true` (see above).
The direct steady-state solve (`transient`) and the pseudo-time-stepping solve
(`transient_substepping`) give the same value.

The remaining difference, at most 0.05 pcm, is of the order of the
discretization error at this mesh resolution (below 0.05 pcm). The
initialization runs in the first time step after the restart, with the
conservative fluid flux `alphaPhi` that the run being continued wrote (the
onePhase restart fields). Before these were written, the flux was rebuilt from
the velocity at the restart and was not uniform at the faces where `alpha`
changes (0.24 to 0.40 m3/s at the core inlet and outlet instead of 0.288 m3/s),
and GeN-Foam gave 61.62 and 111.33 pcm (+0.5 and +0.3 %); the effect was larger
than in `1D_MSR_pointKinetics` because `alpha` jumps from 1 to 0.2 at the core
boundaries.
