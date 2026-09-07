# 3D Small ESFR

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-diffusion-blue.svg)]() [![badge](https://img.shields.io/badge/ThermalMechanics-extendedThermoMechanics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]()


## Description

3D_SmallESFR is a slightly simplified three-dimensional model of the European Sodium Fast Reactor (ESFR) core. It is a complete steady-state multiphysics case that includes thermal-hydraulics, eigenvalue neutronics, and thermal-mechanics. The meshes are expanded based on the displacement field calculated by the thermal-mechanics solver.

This tutorial also includes example Gmsh scripts for generating the reactor geometries. The scripts can be found in the `3dESFRMesh` folder. In particular, four folders are provided, each containing a Gmsh script for one of the following physics or configurations: neutronics, thermal-mechanics, thermal-hydraulics, and thermal-hydraulics with a separate boundary condition for one of the assemblies, allowing the simulation of a blocked assembly.

Meshes can be created by running the command line `gmsh esfr.main`. This opens Gmsh, which must first be installed on your computer. After some time, Gmsh displays the geometry. The geometry must then be meshed, and the resulting mesh must be saved as a `.msh` file. These `.msh` files can be converted to an OpenFOAM-readable format (the `polyMesh` folder) using the `gmshToFoam` tool distributed with OpenFOAM. This conversion should be performed at the root of the case folder. It creates a `polyMesh` folder in the "constant" folder. Depending on the mesh being created, this folder must then be copied to the "constant" folder of the corresponding physics. Mesh generation is not required to run the tutorials because the `polyMesh` folders are already included.

Two cases are provided to demonstrate the use of two different thermo-mechanical solvers: the legacy linear-elastic solver and the newly implemented advanced thermomechanics solver.

The steady-state solutions obtained with the legacy and new approaches are compared. The `./Allrun_parallel` script runs both cases sequentially on four cores.

The same geometry is used in a guided tutorial with partially filled dictionaries in [ESFRWorkshop](./../../guidedCases/ESFRWorkshop/).