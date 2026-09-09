# 1D Heat Exchanger

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/ThermalHydraulics-twoPhase-blue.svg)]()


## Description

These test cases demonstrate the use of the novel `heatExchanger` feature.
This feature enables thermal coupling between two mesh domains within the same
mesh region whose cells are not otherwise connected to each other.

In particular, each test case consists of two parallel 1-D channels, each with
an inlet and an outlet. In the axial direction, a heated cellZone is present
in only one channel. Two cellZones, acting as the heat exchanger primary and
secondary sides, are present in the respective channels. These cellZones allow
the heated fluid in the heated channel to exchange heat with the cooler fluid
flowing through the unheated channel.

The `onePhase` case demonstrates the feature for single-phase flow. The
`twoPhase` case demonstrates the feature for two-phase flow, in which the
vapour condenses in the heatExchanger cellZone and heats the fluid on the other
side of the heat exchanger.

FunctionObjects, defined at the end of the `controlDict` for both cases, track
quantities of interest at the end of each time step. These quantities include
the liquid inlet and outlet temperatures and mass flow rates in both channels,
allowing energy conservation to be checked.

The specific `heatExchanger` feature options related to its use are commented
out in the `constant/fluidRegion/phaseProperties` dictionary for each case.