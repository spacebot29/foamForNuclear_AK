# Testing for physics coupling

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-diffusion-blue.svg)]() [![badge](https://img.shields.io/badge/ThermalMechanics-legacyThermoMechanics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]()


## Description

This is a simple 2-D case that can be used to test and explore physics coupling. It consists of a steady-state calculation based on diffusion and a transient calculation based on point kinetics.

Each physics domain is simulated on a 2-D rectangular domain in the x-z plane:

- The N (neutronics) domain has one cellZone and extends from x=0 to x=0.75.
- The TH (thermal-hydraulics) domain has one cellZone and extends from x=0.25 to x=0.5.
- The TM (thermal-mechanics) domain has three cellZones: one from x=0.25 to x=0.5, one from x=0.5 to x=0.75, and one from x=0.75 to x=1.

```
|---|---|---|---|
| N   N   N |
    | TH|
    | TM  TM  TM|
```

This combination provides the TM domain with:

- A zone overlapping both N and TH, where it can obtain the temperature from TH.
- A region overlapping only with N, where it can obtain the powerDensity from N and calculate its own temperature.
- A region that does not overlap with any other domain, where it calculates the temperature without sources.

Similarly, the N domain has:

- A region that does not overlap with any other domain, where it uses the default cross-section values.
- A region overlapping both TM and TH, where it obtains fields from both.
- A region overlapping only with TM.

In TH, a coolant with properties similar to sodium flows from the bottom of the domain to the top, along z.

In N, the cross-sections have been chosen arbitrarily to obtain a critical system with two groups. They are used in an initial steady-state diffusion calculation to obtain the power shape for the point-kinetics transient calculations.

The TM domain features a fixed boundary on the right side.

If an initial diffusion calculation is not performed, the point-kinetics solver assumes a spatially uniform power.