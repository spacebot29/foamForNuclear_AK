# 2D Molten Salt Fast Reactor

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-diffusion-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-picardLoop-orange.svg)]()


## Description

2D_MSFR is a 2-D r–z model of a molten salt fast reactor. It solves the neutronics and thermal-hydraulics equations.

The `Allrun` bash script can be used to run the tutorial, while the `Allclean` bash script can be used to clean it up. The script first runs a steady-state case with fluid dynamics only. Using the results from that simulation, it then runs a second steady-state case that solves the neutronics and energy equations. Finally, it runs a simple transient calculation. No reactivity is inserted during the transient, so the power remains constant for 10 seconds.

It is also possible to run one or more cases explicitly by passing their names as arguments to the script. This can be useful for hands-on sessions and learning. For example, the script can be used to run only the first case, after which students can prepare and launch the coupled and transient simulations themselves.

```bash
./Allrun steadyStateTH
./Allrun steadyStateEN transient
```

The valid case names are steadyStateTH, steadyStateEN, and transient. If no arguments are provided, all three cases are executed in sequence. Invalid arguments result in an error message.

Modifying the initial conditions of the transient case triggers an actual transient. For example, modifying `keff` in the [`reactorState`](./rootCase/0/uniform/reactorState) dictionary triggers a reactivity-initiated transient. A more realistic transient can be initiated by modifying the heat transfer in the heat exchanger in the `phaseProperties` dictionary. This case is similar to the one presented in Ref. [1].

To reduce computing time, the fluid dynamics equations are not solved during the second steady-state case or the transient simulation. In addition, an upwind scheme is used for the divergence term in the diffusion equations in [`system/neutroRegion/fvSchemes`](./rootCase/system/neutroRegion/fvSchemes). This scheme is necessary to achieve convergence.

Finally, a considerably finer mesh is provided in the `constant/*/polyMeshFiner` directories.


## Run

```bash
./Allclean

./Allrun
```


## Gallery

<img src="images/2D_MSFR_Q.png" alt="Power density" width="450"/>

*Figure 1. Power density distribution.*


<img src="images/2D_MSFR_T.png" alt="Fluid temperature" width="450"/>

*Figure 2. Fluid temperature distribution.*


<img src="images/2D_MSFR_Prec6.png" alt="6th precursor group concentration" width="450"/>

*Figure 3. Sixth precursor group distribution.*