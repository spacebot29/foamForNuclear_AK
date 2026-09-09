# 1D Boiling

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-twoPhase-blue.svg)]()

## Description

This test case demonstrates the two-phase capabilities of GeN-Foam. It consists of a one-dimensional channel with pressure-driven flow of liquid sodium. A power source is switched on at time zero, eventually causing boiling and a flow excursion because the flow is pressure-driven. After a certain period (see `constant/phaseProperties.structureProperties.powerOffCriterionModel`), the power is switched off.

For further information, see the comments in [`constant/fluidRegion/phaseProperties`](constant/fluidRegion/phaseProperties), [`system/controlDict`](system/controlDict), and [`system/fluidRegion/fvSolution`](system/fluidRegion/fvSolution).