# 2D MSFR ULOF - Diffusion and Point Kinetics

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-diffusion-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-pointKinetics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-picardLoop-orange.svg)]()


## Description

2D_MSFR_ULOF_diffusion_and_pk is a 2-D r-z model of a Molten Salt Fast Reactor. It runs an unprotected loss-of-flow (ULOF) transient twice, once with diffusion neutronics and once with point kinetics, from the same coupled steady state.

The inputs are those of `reactorCases/2D_MSFR`, with two additions in `rootCase`:
- the point-kinetics data in `rootCase/constant/neutroRegion/nuclearData`: prompt generation time, delayed-neutron fractions and decay constants of 8 groups, and the reactivity coefficients (Doppler and fuel-salt density);
- a pump coast-down in `rootCase/constant/fluidRegion/phaseProperties`: the pump momentum source starts to decrease at 200 s as exp(-t/5 s) and stays at 13.5 % of its nominal value after 10 s.

The `Allrun` script runs five cases in sequence:

| Case | Time (s) | Equations solved |
|:-----|:--------:|:-----------------|
| steadyStateTH | 0 - 15 | fluid dynamics |
| steadyStateEN | 15 - 165 | energy and eigenvalue diffusion, flow frozen |
| steadyStateCoupled | 165 - 200 | fluid dynamics, energy and eigenvalue diffusion |
| transient_diff | 200 - 240 | fluid dynamics, energy and time-dependent diffusion |
| transient_PK | 200 - 240 | fluid dynamics, energy and point kinetics (liquid fuel) |

The third case, not present in 2D_MSFR, makes the velocity and temperature fields consistent before the transient, since the flow depends on the temperature through buoyancy. In the point-kinetics case, `initPrecursorsLiquidFuel` initializes the precursors in equilibrium with the steady-state flow, and the feedback reference temperatures and densities are taken from the fields at the first time step.

One or more cases can be run by passing their names to `Allrun`, for example `./Allrun transient_PK`, once the cases they start from have been run. `Allclean` removes all cases.

The tutorial was prepared by Arnaldo Mattioli (Politecnico di Milano) and revised by C. Fiorina (EPFL). In December 2026 it was rebuilt on the inputs of 2D_MSFR, since the earlier inputs no longer ran with the current version of the code.


## Run

```bash
./Allclean

./Allrun

python3 plotTransients.py ULOF.png   # the figure below is images/ULOF.png
```

The five cases take about 5.3 h in serial, one after the other (about 5 min for the two steady states without coupling, 1.1 h for the coupled one, 2.2 h for the diffusion transient and 1.9 h for the point-kinetics one). `plotTransients.py` reads the logs of the two transients and plots the power, the maximum fuel-salt temperature and the point-kinetics reactivity. `residuals` is a gnuplot script that follows the residuals of a running case.

`Alltest` runs the tutorial and compares keff at the end of the coupled steady state and the power at 240 s of the two transients with stored values.


## Results

The coupled steady state gives keff = 0.96142731 at 20 MW. From 200 s the momentum source of the pump falls to 13.5 % of its nominal value in 10 s, and the flow to about 34 % (in the pump zone, a mean speed of 0.46 m/s at 240 s against 1.35 m/s at 200 s). In both transients the power first falls, as the fuel salt heats up in the core, then rises when the flow settles, and reaches a new level within about 30 s.

![ULOF transients](images/ULOF.png)

| | Diffusion | Point kinetics |
|:--|--:|--:|
| Power at 200 s (MW) | 20.00 | 20.00 |
| Minimum power (MW, s after the start of the coast-down) | 17.60 (10.4) | 17.13 (10.1) |
| Maximum power after the minimum (MW, s) | 20.81 (14.7) | 20.37 (14.6) |
| Power at 240 s (MW) | 19.106 | 18.834 |
| Maximum fuel-salt temperature (K, s) | 1228.5 (15.6) | 1225.6 (15.7) |
| Maximum fuel-salt temperature at 240 s (K) | 1222.0 | 1219.6 |

Point kinetics gives 1.4 % less power than diffusion at 240 s. Its reactivity starts at 181.5 pcm, the initial reactivity loss due to the movement of the delayed-neutron precursors that the code prints, and follows the flow.
