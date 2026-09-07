# 1D PSBT SC

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-twoPhase-blue.svg)]()

The OECD/NRC PWR PSBT benchmark was developed using the NUPEC database. It is a well-known benchmark for code validation.


## Phase I, Exercise 1: 12223

This tutorial presents a simple one-dimensional water-boiling case based on the *OECD/NRC Benchmark Based on NUPEC Pressurised Water Reactor (PWR) Subchannel and Bundle Tests (PSBT)*, case 12223 (Exercise 1).


## Phase II

This section presents three exercises from *Pressurised Water Reactor (PWR) Subchannel and Bundle Tests (PSBT) – Phase II*.


### Exercise 1: 01-5215

Phase II Exercise 1 considers a water-boiling condition. The objective is to calculate the liquid temperature at a specified location.

In this exercise, we use similar boundary conditions, defined in the `0/fluidRegion` folder; the same model, defined in the `constant/fluidRegion` folder; and the same solution strategy, defined in the `system` folder.

This exercise uses a challenging radial power gradient. The objective is to calculate the liquid temperature at an axial height of 4.775 m and compare it with experimental values.


### Exercise 2: 04-6770

Phase II Exercise 2 considers a steady-state DNB condition. In these cases, the power level gradually increases until the critical heat flux condition is reached.

In this exercise, we use similar boundary conditions, defined in the `0/fluidRegion` folder; the same model, defined in the `constant/fluidRegion` folder; and the same solution strategy, defined in the `system` folder.

This exercise uses power distributions in both the axial and radial directions. Therefore, we added a powerDensity.fixedPower file in the `0/fluidRegion` folder to represent the initial axial power distribution. We then defined the power increase ratio relative to the initial value at each time step. See the `powerTimeProfile` block in `constant/fluidRegion/phaseProperties`.

In this exercise, we calculate the transition from single-phase liquid to two-phase flow and then to the critical heat flux condition. Therefore, we implemented a CHF lookup-table model to predict the CHF value.

For each case, we can obtain the DNB power and axial DNB position and compare them with experimental values.


### Exercise 3: 11-0312

Phase II Exercise 3 considers a transient DNB condition. In these cases, the boundary condition changes over time. Each case gradually reaches the CHF condition as the boundary condition changes.

In this exercise, we use different boundary conditions, defined in the `0/fluidRegion` folder; the same model, defined in the `constant/fluidRegion` folder; and the same solution strategy, defined in the `system` folder.

This exercise uses power distributions in both the axial and radial directions. Therefore, we added a powerDensity.fixedPower file in the `0/fluidRegion` folder to represent the initial axial power distribution. We then defined the power increase ratio relative to the initial value at each time step. See the `powerTimeProfile` block in `constant/fluidRegion/phaseProperties`.

This exercise considers transient DNB cases in which the boundary condition changes over time.

We also calculate the transition from single-phase liquid to two-phase flow and then to the critical heat flux condition. Therefore, this exercise also uses the CHF lookup table.

For each case, we can obtain the DNB power and the time at which DNB occurs and compare them with experimental values.


## Run simulation

All cases use the same run script. Execute the following commands in the terminal.

```bash
./Allclean
./Allrun
# or
./Alltest
```