# Godiva sphere using discrete-ordinate SN

Tags: [![badge](https://img.shields.io/badge/Neutronics-SN-blue.svg)]()


## Description

This is a purely neutronics eigenvalue case that demonstrates how to use the discrete-ordinate (SN) solver in GeN-Foam. It simulates the Godiva experiment, which consists of a small, super-prompt-critical sphere of enriched uranium.

The file [`constant/neutroRegion/quadratureSet`](constant/neutroRegion/quadratureSet) contains a simple quadrature set with four directions per octant. A more complex and computationally demanding quadrature set, with 16 directions per octant, is available in [`constant/neutroRegion/extraQuadratureSets/quadratureSet16`](constant/neutroRegion/extraQuadratureSets/quadratureSet16). A simpler quadrature set, with one direction per octant, is available in [`constant/neutroRegion/extraQuadratureSets/quadratureSet1`](constant/neutroRegion/extraQuadratureSets/quadratureSet1).

To change the scattering anisotropy, modify the `legendreMoments` flag in [`constant/neutroRegion/neutronicsProperties`](constant/neutroRegion/neutronicsProperties). Ensure that the corresponding scattering matrices are also provided in the same file. In this tutorial, scattering matrices are provided up to the fifth moment. This makes the tutorial computationally intensive.

It is recommended to run the case using the [`Allrun_parallel`](./Allrun_parallel) bash script on a powerful computer. In principle, the SN solver can also be used for time-dependent calculations. However, no acceleration techniques are currently implemented, which makes the solver particularly slow. The [`Allclean`](./Allclean) script can be used to clean up the case.