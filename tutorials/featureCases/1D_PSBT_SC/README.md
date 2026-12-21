# 1D PSBT SC

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-twoPhase-blue.svg)]()

The OECD/NRC PWR PSBT benchmark was organized based on the NUPEC database. It is a well-known benchmark for code validation.


## Phase I Exercise 1 12223

This tutorial presents a simple 1-D case for water boiling based on the *OECD/NRC Benchmark based on NUPEC Pressurised Water Reactor (PWR) Subchannel and Bundle Tests (PSBT)*, case 12223 (exercise 1).


## Phase II

This section presents 3 exercises of *Pressurised Water Reactor (PWR) Subchannel and Bundle Tests (PSBT) - Phase II*.


### Exercise 1 01-5215

Phase II Exercise 1 is in the water boiling condition, which aims at calculating the liquid temperature at the specific position.

In this exercise, we use similar boundary conditions (defined in `0/fluidRegion` folder), the same model (defined in `constant/fluidRegion` folder), and the same solution strategy (defined in `system` folder).

This exercise used a challenging power gradient in the radial direction. The model aimed at calculating the liquid temperature at the axial height of 4.775 m to compare with experimental values.


### Exercise 2 04-6770

Phase II Exercise 2 is in the steady-state DNB condition. In these cases, the power level increases gradually to the critical heat flux condition.

In this exercise, we use similar boundary conditions (defined in `0/fluidRegion` folder), the same model (defined in `constant/fluidRegion` folder), and the same solution strategy (defined in `system` folder).

This exercise used the distribution both in axial and radial directions. So we added a powerDensity.fixedPower file in `0/fluidRegion` folder to represent the initial axial power distribution. Then we defined the power increase ratio against the initial value in each time position (See the file in constant/fluidRegion/phaseProperties - powerTimeProfile block).

In this exercise, we need to calculate the process of single-phase liquid to two-phase water, and then to critical heat flux condition. So we implemented a CHF look-up table model to predict the CHF value.

We can get the results of DNB power and DNB axial position in each case and compare them with experimental values.


### Exercise 3 11-0312

Phase II Exercise 3 is in transient DNB condition. In these cases, the boundary condition is changing over time. Each case also gradually reaches the CHF condition through the change of boundary condition.

In this exercise, we use the different boundary conditions (defined in `0/fluidRegion` folder), the same model (defined in `constant/fluidRegion` folder), and the same solution strategy (defined in `system` folder).

This exercise used the distribution both in axial and radial directions. So we added a powerDensity.fixedPower file in `0/fluidRegion` folder to represent the initial axial power distribution. Then we defined the power increase ratio against the initial value in each time position (See the file in `constant/fluidRegion/phaseProperties` - powerTimeProfile block).

This exercise is transition DNB cases. The boundary condition is changing over time.

In this exercise, we also need to calculate the process of single-phase liquid to two-phase water, and then the critical heat flux condition. So the CHF look-up table is also implemented in this exercise.

We can get the results of DNB power and the time of occurring DNB in each case and compare them with experimental values.

The measured time of DNB is given only in a figure of the benchmark results (NEA/NSC/R(2015)7, Fig. AIII-1). For this power increase it is about 107 s (read from the figure to about 2 s; the boundary conditions of the specification end at 108 s, at 3.83 MW). The tutorial reaches DNB (wall temperature rising by more than 11 K, the criterion of the experiment) between 101 and 102 s, at 3.64 to 3.67 MW; the codes of the benchmark gave about 92 to 110 s.


## Run simulation

All cases are provided with the same running script. Simply execute the following commands in the terminal.

```bash
./Allclean
./Allrun
# or
./Alltest
```

## References

- OECD/NEA, *OECD/NRC Benchmark Based on NUPEC PWR Sub-channel and Bundle Test (PSBT), Volume I: Experimental Database and Final Problem Specifications*, NEA/NSC/DOC(2012)1 (2012): conditions of all the exercises.
- OECD/NEA, *International Benchmark on Pressurised Water Reactor Sub-channel and Bundle Tests, Volume II: Benchmark Results of Phase I: Void Distribution*, NEA/NSC/R(2015)4 (2016): results of Phase I (void fraction).
- OECD/NEA, *International Benchmark on Pressurised Water Reactor Sub-channel and Bundle Tests, Volume III: Departure from Nucleate Boiling*, NEA/NSC/R(2015)7 (2016): results of Phase II (DNB); the measured values are given in figures only.
