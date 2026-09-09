# 2D Void Motion Without Phase Change

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-twoPhase-blue.svg)]()

## Description

This is a simple tutorial demonstrating a two-phase case without mass transfer
between phases. This is achieved by omitting the `phaseChangeModel`
subdictionary from the `phaseProperties` dictionary.

For details on using the two-phase flow solver, refer to the `1D_boiling`
tutorial. Compared with `1D_boiling`, this tutorial additionally uses the
`initialAlphas` subdictionary in the `vapourProperties` subdictionary of the
`phaseProperties` dictionary. This subdictionary allows different initial
phase fractions to be specified for different `cellZones`, providing an
alternative to using `setFields`.