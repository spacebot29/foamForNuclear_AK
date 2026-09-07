# 2D external source diffusion

Tags: [![badge](https://img.shields.io/badge/Neutronics-diffusion-blue.svg)]()


## Description

This tutorial tests the implementation of an external neutron source in the GeN-Foam neutronics diffusion subsolver.

New features:

- `neutronicsProperties: externalSourceNeutronics` is set to true to include the external source in the diffusion calculation.
- New files define the external source: `defaultExternalSourceFlux` or `externalSourceFlux[i]`.


## How to run

```bash
./Allclean

./Allmesh

./Allrun
# or
./Alltest
```


## Analysis

The final power converges to an asymptotic value only if the system is subcritical and has an external neutron source. To observe this convergence, execute the following script:

```bash
python3 plot.py steadyState/GeN-Foam.dat
```

In addition, the final number of neutrons generated must satisfy the following equation:

$$ N_{tot} = S + \sum_i \nu \Sigma_{f,i} \phi_i = \frac{S}{1-k_{eff}}  \quad [neutrons/s] $$

You can test this using the following script:

```bash
python3 analysis.py steadyState/100
```


## Gallery

![](images/2D_externalSourceDiffusion_flux0.png)
*Figure 1: Flux 0 RZ distribution.*