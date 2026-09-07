# 2D Cavity Boussinesq

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]()

## Description

This test case demonstrates the use of the Boussinesq feature. The Boussinesq
approximation is used in buoyancy-driven flows and assumes that the effects of
temperature-induced density changes are relevant only to the buoyancy momentum
source terms. In all other terms of the momentum equation, the density is
assumed to remain constant.

By selecting the Boussinesq equationOfState type in the thermophysical
properties and providing the parameters rho0, beta, and T0, the code applies
the Boussinesq approximation as originally intended. That is, rho = rho0
everywhere except in the buoyancy term, which is computed from the density
gradient using rho = rho0*(1-beta*(T-T0)). Although the Boussinesq
equationOfState is a standard OpenFOAM model, the implementation that is
consistent with the approximation—that is, the implementation that uses rho0
in place of rho where needed—is specific to this solver.

In this case, the domain is a square with sides measuring 10 cm. Two opposing
walls are maintained at 500 K and 1000 K, respectively, while the fluid
initially remains at rest at 500 K. The normals of the cooled and heated wall
patches are perpendicular to gravity, which acts in the positive X direction.
The fluid has thermophysical properties comparable to those of liquid sodium
at 500 K. A steady state is reached in which a circular flow develops: the
fluid rises against gravity along the heated wall and descends along the cooled
wall.