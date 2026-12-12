# 1D MSR Point-Kinetics

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-pointKinetics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]()


## Description

This tutorial displays how to use the point kinetics module of GeN-Foam for
MSRs. It is a simple 1-D case with core, hot leg, pump, heat exchanger and
cold leg. The geometry is one dimensional and salt recirculation is simulated
by making use of a cyclic boundary condition between top and bottom boundaries.

Three simulations are performed:
- a first simulation couples energy and fluid dynamics to obtain a steady state
  at the desired power level.
- a second simulation couples energy, fluid dynamics and point kinetics to
  simulate a loss-of-flow.
- a third simulation is run to allow GeN-Foam to recalculate the reactivity
  loss due to recirculation of the delayed neutron precursors (which can be
  used to verify the results vs analytical results).

Please notice that the power for the steady state has been imposed via the
`powerDensity` field specified in the `fluidProperties` sub-dictionary in the
`constant/fluidRegion/phaseProperties` dictionary and models a constant power
density in the core and null in the other regions. This power is then
automatically updated by the point kinetics solver during the transient.

Please notice also that a correct evaluation of the reactivity worth of
delayed neutron precursors in MSRs would require knowledge of the adjoint
flux. In GeN-Foam, the adjoint flux is approximated by the oneGroupFlux.
When fluxes are not calculated via a diffusion calculation, one has to
manually provide the oneGroupFlux in `0/neutroRegion`. In this tutorial,
the oneGroupFlux has been set to 1 in the core and zero elsewhere. This
is done via the `initialOneGroupFluxByZone` keyword in `nuclearData`.

A few python files are provided to plot essential results (for instance:
`python plotPKPower_Temp.py ./transient/log.GeN-Foam`). In addition, a
`.m` file (that can be run using Octave) is provided that calculates expected
results at the end of the transient.

The tutorial has been prepared by Arnaldo Mattioli (Politecnico di Milano) and
revised by Carlo Fiorina (EPFL), Stefan Radman (EPFL), Brenton Holladay (TAMU).


## Analytic verification of the circulating delayed neutron fraction

Because the loop is 1-D, the circulating delayed neutron fraction can be
computed by hand and compared with the `liquidFuelBeta[pcm]` value printed in
`log.GeN-Foam` after the precursor initialization.

In this tutorial the one-group flux (used as source shape and weighting
function) is 1 in the `core` zone and 0 elsewhere. The precursor diffusion
coefficient, `nut/ScNoTurbulent + mu/(rho*ScNo)`, is set by the turbulent
viscosity `nut` of the porous k-epsilon model of the fluid region, which
`regionsDict` maps into the neutronics region: 6.1e-3 to 9.7e-3 m2/s at
nominal flow and 2.4e-3 to 3.9e-3 m2/s at reduced flow (the molecular part,
`mu/rho` with `ScNo` 1, is 2.4e-6 m2/s). The core Peclet number is about 300
at nominal flow. The formula below is for plug flow (no diffusion), with a
uniform precursor source and a uniform importance in the core.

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
`tau = sum(alpha*L)/alphaPhi`. Here `alpha` is 1 everywhere except in `hx`
(0.4), so `sum(alpha*L)` is 3.0 m for the core and 7.80 m for the rest of the
12 m loop. The `Beta` and `lambda` values are the 8 groups in `nuclearData`
(`sum(beta)` = 285.28 pcm).

| | `alphaPhi` [m3/s] | `tau_c` [s] | `tau_l` [s] | Analytic `beta_circ` [pcm] | GeN-Foam `liquidFuelBeta` [pcm] | Difference |
|---|---|---|---|---|---|---|
| Nominal flow (start of `transient`, t = 100 s) | 0.8317 | 3.607 | 9.374 | 111.05 | 111.26 | +0.18 % |
| Reduced flow (t = 400 s, `transientEnd` with `initPrecursorsLiquidFuel true`) | 0.2974 | 10.088 | 26.215 | 150.85 | 151.05 | +0.13 % |

The GeN-Foam values are the equilibrium distributions computed by
`initPrecursorsLiquidFuel` at the start of `transient` and, for the reduced
flow, of `transientEnd` run with `initPrecursorsLiquidFuel true`. The Allrun
sets it `false` in `transientEnd`, which then continues `transient` (see
`1D_thermalMSR_pointKinetics`). The difference, 0.21 and 0.20 pcm, is the
effect of the axial diffusion of the precursors. A 1-D finite-volume solution
of the same precursor equation on the same mesh gives the analytic values
within 0.014 pcm without diffusion (the spatial discretization error at this
mesh resolution) and the GeN-Foam values within 0.001 pcm with the diffusion
coefficient of the run. Earlier versions used the laminar thermal diffusivity
of the fluid in place of `nut` (a diffusion coefficient of about 2.7e-6 m2/s),
which changed the result by less than 0.01 pcm: GeN-Foam then gave 111.05 and
150.86 pcm. (Before the onePhase restart fields were written, the
initialization used a flux rebuilt from the velocity, and the values were
111.08 and 150.88 pcm; see `1D_thermalMSR_pointKinetics`.)

The corresponding reactivity losses, `sum(beta) - beta_circ`, are 174.02 pcm
and 134.23 pcm. These are the quantities `prec_ini` and `prec_fin` in
`checkSteadyStateAnalysticalResults.m`, which uses 174.01 pcm and 134.22 pcm.
