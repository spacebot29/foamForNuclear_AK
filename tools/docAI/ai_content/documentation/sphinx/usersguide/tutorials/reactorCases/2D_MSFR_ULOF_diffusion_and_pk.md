# 2D MSFR ULOF - Diffusion and Point Kinetics

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-diffusion-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-picardLoop-orange.svg)]()


## Description

2D_MSFR_ULOF_diffusion_and_pk is a 2D r-z model of a Molten Salt Fast Reactor. It solves the neutronics and thermal-hydraulics equations.

The case is the same as 2D_MSFR, except that:

- A coupled fluid and energy simulation is performed to improve the coupling between energy and velocity.
- A loss-of-flow transient is simulated using both diffusion and point kinetics.

The tutorial was prepared by Arnaldo Mattioli (Politecnico di Milano) and revised by C. Fiorina (EPFL).