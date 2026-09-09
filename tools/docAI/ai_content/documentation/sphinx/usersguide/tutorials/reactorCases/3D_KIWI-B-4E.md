# KIWI-B-4E NTP Full Core

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-SP3-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]()


## Description

This GeN-Foam case is a full-core model of the KIWI-B-4E NTP reactor used in this [journal paper](https://doi.org/10.1016/j.nucengdes.2024.113639). It uses the **SP3** neutronics sub-solver in eigenvalue mode and the **porous k-epsilon** thermal-hydraulics sub-solver.

The nuclear data were generated using an OpenMC model; see the [journal paper](https://doi.org/10.1016/j.nucengdes.2024.113639).

The steady state corresponds to the KIWI-B-4E state at 20,800 s, a few seconds before the shutdown transient [3]. The shutdown transient then follows and uses the point-kinetics neutronics sub-solver.

<img src="images/3D_KIWI-B-4E_Reactor1965SurveyDesignKiwiB4E.png" alt="Reactor" width="450px"/>

*Fig 1. KIWI-B-4E reactor scheme from Ref. [2]. Dimensions are in inches.*


### Neutronics region

There are currently 10 fuel element types, placed according to the same fuel loading pattern as in the OpenMC model. This model also includes unloaded central elements, both with and without Tantalum, as well as upper and lower support plates.

<img src="./images/3D_KIWI-B-4E_fig_KIWI-B-4E_lattice.png" width="400px">

*Fig 2. KIWI-B-4E loading pattern generated using [Honeycomb](https://foam-for-nuclear.gitlab.io/honeycomb/).*


### Thermal-hydraulics region

The fuel elements are merged into one cellZone, as are the unloaded central elements. The mesh also includes clear-fluid plena at the inlet and outlet. This model uses a specially developed hydrogen thermophysical-properties model that accounts for hydrogen dissociation at high temperatures.

<img src="./images/3D_KIWI-B-4E_fig_KIWI-B-4E_fuelAssemblyDim.png" width="300px">

*Fig 3. KIWI-B-4E fuel assembly scheme. Dimensions are in mm.*


## Mesh generation

The script for generating the full-core mesh is available in [coreMeshGenerator.py](mesh/coreMeshGenerator.py). This Python script is based on the Salome Python API and reads a `.txt` file containing the core lattice map. In this case, the file is [coreMap.txt](mesh/coreMap.txt).

Before loading the script, make sure that the **absolute** path to the `coreMap.txt` file is correctly specified in the Python script.

Run the script to generate the mesh and export `neutroMesh` and `fluidMesh` in **UNV** format to the `mesh` folder.

To generate the `polyMesh` folders from the previously generated `.unv` files, run the following command:

```bash
./Allmesh
```

<img src="./images/3D_KIWI-B-4E_fig_mesh_THneutroXY.png" height="300px">
<img src="./images/3D_KIWI-B-4E_fig_mesh_THneutro3D.png" height="300px">
<img src="./images/3D_KIWI-B-4E_fig_mesh_THneutroXZ.png" height="300px">

*Fig 4. Side-by-side comparison of the KIWI-B-4E neutronics and thermal-hydraulics meshes, visualized in ParaView.*


## Boundary conditions

In the fluid region, fixed-value boundary conditions are applied to U and p at the inlet and outlet, respectively. The fixed values of k and epsilon at the inlet are computed using the [`AllcomputeInitialBCValues.py`](./AllcomputeInitialBCValues.py) script:

```bash
python3 AllcomputeInitialBCValues.py
```


## Case simulation

To clean the case, run:

```bash
./Allclean
```

Running the case in parallel is recommended to reduce the simulation time. The current parallelization setup uses 8 physical cores, but it can be increased in [`Allrun_parallel`](./Allrun_parallel).

```bash
./Allrun_parallel
```


## Post-processing

The following commands are grouped in the [`Allpostprocess_parallel`](./Allpostprocess_parallel) script.

```bash
./Allpostprocess_parallel steadyStateTH 20
# and
./Allpostprocess_parallel transientShutdown 20900
```


<img src="./images/3D_KIWI-B-4E_fig_results_axialDistributionSummary_R4.png" height="300px">

*Fig 6. Axial distributions of temperature, velocity, pressure, power density, and hydrogen density in the GeN-Foam KIWI-B-4E core model, compared with experimental values from Ref. [3] at a radius of 19.6 cm.*


<img src="./images/3D_KIWI-B-4E_fig_results_2dMapFuelTemperatureRZ.png" height="300px">

*Fig 7. Fuel temperature field in an RZ projection, compared with experimental data from Ref. [3].*


<img src="./images/3D_KIWI-B-4E_fig_results_transientSummary.png" width="350px">

*Fig 8. Evolution of power, reactivity, temperature, and mass flow rate during the shutdown of the KIWI-B-4E GeN-Foam core model.*


![](./images/3D_KIWI-B-4E_fig_results_transientShutdown.gif)

*Fig 9. Evolution of hydrogen temperature and power density during the shutdown transient. The slices show the fast and thermal flux distributions.*


## Publication

This tutorial and the presented results are the subject of the following journal paper, which is recommended for citation:

T. Guilbaud, E. Simonnot, A. Scolaro, C. Fiorina, "Full core study of the KIWI-B-4E Nuclear Thermal Propulsion system using OpenMC and GeN-Foam", In: Nuclear Engineering and Design, 429, (2024), [doi.org/10.1016/j.nucengdes.2024.113639](https://doi.org/10.1016/j.nucengdes.2024.113639).


## References

[1] Finseth, J., 1991. *Overview of Rover Engine Tests*. Technical Report 313-002-91-059, National Aeronautics and Space Administration.

[2] Zeigner, V., 1965. *Survey Description of the Design and Testing of Kiwi-B-4E-301 Propulsion Reactor*. Technical Report LA-3311-MS, Los Alamos Scientific Laboratory, http://dx.doi.org/10.2172/1569042, URL https://www.osti.gov/biblio/1569042.

[3] Elder, M., 1964. *Preliminary Report KIWI-B-4E-301*. Technical Report LA-3185-MS, Los Alamos Scientific Laboratory.

[4] Eugene A. Plassmann, Herbert H. Helmick, and John D. Orndoff, 1965. *Some Neutronic Results of the Kiwi-B-4E Nevada Test*. Technical Report LA-3327-MS, Los Alamos Scientific Laboratory.