# 1D MSR Point Kinetics

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-pointKinetics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]()


## Description

This tutorial demonstrates how to use the point-kinetics module of GeN-Foam for
MSRs. It considers a simple one-dimensional case consisting of a core, hot leg,
pump, heat exchanger, and cold leg. Salt recirculation is simulated using a
cyclic boundary condition between the top and bottom boundaries.

Three simulations are performed:

- The first simulation couples energy and fluid dynamics to obtain a steady
  state at the desired power level.
- The second simulation couples energy, fluid dynamics, and point kinetics to
  simulate a loss-of-flow event.
- The third simulation allows GeN-Foam to recalculate the reactivity loss caused
  by the recirculation of delayed neutron precursors. The results can then be
  compared with analytical results.

Please note that the power for the steady state is imposed through the
`powerDensity` field specified in the `fluidProperties` sub-dictionary of the
`constant/fluidRegion/phaseProperties` dictionary. This field represents a
constant power density in the core and zero power density in the other regions.
The power is then automatically updated by the point-kinetics solver during the
transient.

Please also note that correctly evaluating the reactivity worth of delayed
neutron precursors in MSRs requires knowledge of the adjoint flux. In GeN-Foam,
the adjoint flux is approximated using the oneGroupFlux. When fluxes are not
calculated through a diffusion calculation, the oneGroupFlux must be provided
manually in `0/neutroRegion`. In this tutorial, the oneGroupFlux is set to 1 in
the core and to zero elsewhere. This is done using the
`initialOneGroupFluxByZone` keyword in `nuclearData`.

Several Python files are provided to plot essential results. For example:

`python plotPKPower_Temp.py ./transient/log.GeN-Foam`

In addition, an `.m` file is provided that can be run using Octave to calculate
the expected results at the end of the transient.

The tutorial was prepared by Arnaldo Mattioli (Politecnico di Milano) and
revised by Carlo Fiorina (EPFL) and Stefan Radman (EPFL).