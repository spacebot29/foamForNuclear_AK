# 3D gFHR Pebble Bed Reactor

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]()


This tutorial was primarily prepared based on the work of Yves Robert and Ludovic Jantzen at UC Berkeley. For further details, see Robert, Y., et al., 2023, “IMPACT OF THERMAL COUPLING ON A PEBBLE BED REACTOR EQUILIBRIUM FROM HYPER-FIDELITY DEPLETION,” *Proceedings of the 2023 30th International Conference on Nuclear Engineering*, ICONE30, May 21–26, 2023, Kyoto, Japan.


## Description

This is a simple 3D model of the Kairos gFHR. It demonstrates how to use the *nuclearSteadyStatePebble* and *lumpedNuclearStructure* power models to describe pebbles and TRISO particles. The *nuclearSteadyStatePebble* model is a steady-state model specifically designed for pebble bed reactors. It allows users to include several details of the pebble and TRISO geometry and composition in an intuitive way.

The *lumpedNuclearStructure* model is a general model that allows users to set up an electrical equivalent consisting of resistances and capacitances arranged in series. It can be used for transient calculations, but users must translate their problem into an electrical equivalent. For this tutorial, that derivation is provided in the *derivations* document, with the calculations performed in the *lumped_structure* Python script.

The `Allrun` file runs two different steady states using the two models. The equivalence of the models can be verified, for example, by plotting the maximum TRISO temperatures in ParaView.


## How to run

To remove any previous results, run:

```bash
./Allclean
```

To run the two steady states automatically, run:

```bash
./Allrun
```