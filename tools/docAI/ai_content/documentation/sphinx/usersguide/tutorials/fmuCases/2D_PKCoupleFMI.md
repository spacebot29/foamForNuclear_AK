# 2D Point-Kinetics Coupling with FMU

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-pointKinetics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]() [![badge](https://img.shields.io/badge/Multicode-FMI-red.svg)]()


## Description

This case is derived from `2D_onePhaseAndPointKineticsCoupling`. It reuses the
same mesh and physical parameters.

This case demonstrates external reactivity control using an FMU. It uses the
point-kinetics subsolver with an additional reactivity contribution from an
FMU.

To link an FMU to the reactivity control, add the following line to
[nuclearData](PIDcontrol/rootCase/constant/neutroRegion/nuclearData):

```
externalReactivityNameFromFMU   gfExtReact;
```

The current PID controller measures the power over the core. A command is
provided to target a specific power. The FMU was built using OpenModelica.

![](images/2D_PKCoupleFMI_ExternalReactivityController.png)

*Fig. 1: Power/reactivity PID controller viewed in OpenModelica.*


## How to Run

### Comparison With and Without the FMU

In the [comparisonFMU](comparisonFMU) folder, first clean the folder:

```bash
./Allclean
```

Then run the following command to simulate the case with and without the FMU:

```bash
./Allrun
```

Use the following script to compare the results:

```bash
python3 plot.py transientFMU/log.GeN-Foam transientUncoupled/log.GeN-Foam
```

The results should look like the following:

![](images/2D_PKCoupleFMI_comparison.png)

*Fig. 2: Core parameters following a ramp insertion of 57.67131 pcm over 1 s.*


### PID Controller

In the [PIDcontrol](PIDcontrol) folder, first clean the folder:

```bash
./Allclean
```

Then run the following command to simulate the case with the FMU PID
controller:

```bash
./Allrun
```

Use the following script to compare the results:

```bash
python3 plot.py transient/log.GeN-Foam
```

The results should look like the following:

![](images/2D_PKCoupleFMI_pidResponse.png)

*Fig. 3: Core parameters for a controlled PID response to a 10% power-increase request.*