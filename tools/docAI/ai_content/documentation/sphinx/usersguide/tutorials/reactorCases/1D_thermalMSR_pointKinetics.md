# 1D Thermal MSR Point Kinetics

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-pointKinetics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]()


## Description

This tutorial presents a 1D loop model of a thermal Molten Salt Reactor (MSR)
with point-kinetics neutronics. Unlike a fast MSR, the core contains a
graphite moderator structure. Therefore, heat is deposited in both the salt
and the solid graphite.

The tutorial demonstrates:

- how to use the `lumpedParameterStructure` power model to distribute
  fission heat between the salt and graphite;
- how to specify a power density in both fluid and structural regions;
- liquid-fuel point kinetics with delayed neutron precursor (DNP) transport:
  precursors are advected by the flowing salt around the full loop;
- `initPrecursorsLiquidFuel`: automatic initialization of the precursor
  spatial distribution at the start of a transient;
- pseudo-time-stepping precursor initialization
  (`pseudoTimeSteps`, `pseudoTimeStepSize`, `pseudoTimeRelaxation`): a
  backward-Euler pseudo-time loop that converges the precursor field to flow
  equilibrium before physical time-stepping begins, providing a more accurate
  and robust initial state;
- `fuelZones`: restriction of the DNP fission source to the fissile core
  zone, preventing spurious precursor production in non-fissile loop sections
  such as the heat exchanger, pump, and legs.

The reactor geometry consists of a 1D loop with five cell zones: `core`
(fissile), `HotLeg`, `ColdLeg`, `hx` (heat exchanger), and `pump`.


## Cases

The tutorial runs five sequential cases.

### steadyState

An eigenvalue calculation establishes the initial neutron flux and temperature
distributions. The case runs from t = 0 to t = 100 s.

### transient

This case models a point-kinetics transient with liquid-fuel delayed neutron
precursor (DNP) transport. Precursors are advected by the salt flow around the
loop. At the start of the transient (t = 100 s),
`initPrecursorsLiquidFuel true` triggers a steady-state solve that distributes
the precursors consistently with the flow field before time-stepping begins.
The case runs from t = 100 s to t = 400 s.

### transientEnd

This is a one-second continuation of `transient` (t = 400 s to t = 401 s).
It verifies that the solution remains stable at the end of the transient.

### transient_substepping

This case repeats `transient` and demonstrates the pseudo-time-stepping
precursor initialization feature. Two additions are made to `nuclearData`:

- `fuelZones ( core )` — restricts the DNP fission source to the fissile
  core zone, preventing spurious precursor production in the loop sections;
- `pseudoTimeSteps 100; pseudoTimeStepSize 10.0; pseudoTimeRelaxation 1.0`
  — at the start of the transient, a backward-Euler pseudo-time loop runs for
  100 steps of 10 s each (1000 s total pseudo-time >> 1/λ_min ≈ 80 s).
  This drives the precursor spatial distribution to a well-converged
  flow-equilibrium state before the physical transient begins.

### transientEnd_substepping

This is a one-second continuation of `transient_substepping`
(t = 400 s to t = 401 s). It is cloned from `transient_substepping`, so
`fuelZones` and the pseudo-time-stepping parameters are inherited.
`initPrecursorsLiquidFuel` is set to `false`, preserving the converged
precursor state at t = 400 s rather than re-initializing it.


## Key nuclearData entries

| Entry | Default (`transient`) | Substepping cases |
|---|---|---|
| `initPrecursorsLiquidFuel` | `true` | `true` (`transient_substepping`), `false` (`transientEnd_substepping`) |
| `fuelZones` | absent (all cells) | `( core )` |
| `pseudoTimeSteps` | absent (steady-state fallback) | `100` |
| `pseudoTimeStepSize` | — | `10.0` |
| `pseudoTimeRelaxation` | — | `1.0` |