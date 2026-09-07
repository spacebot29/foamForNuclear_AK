# 2D-wedge ALFRED model with an FMU balance of plant

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-pointKinetics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]() [![badge](https://img.shields.io/badge/Multicode-FMI-red.svg)]()

Author: Thomas Guilbaud, EPFL/Transmutex SA, 26/01/2023

---

This case simulates the coupling of GeN-Foam and an FMU for the entire power plant, from the reactor core to the turbine. The reactor is the 300 MWth Advanced Lead-cooled Fast Reactor European Demonstrator (ALFRED).

![](./images/2D_LFRpowerPlant_LFRfull.png)

*Fig. 1. Full-plant model of the ALFRED Lead Fast Reactor using the FMI interface and Modelica.*


## GeN-Foam

Each case requires an FMU representing the balance of plant, which is modelled using Modelica. A steady-state simulation is performed before each transient. The transient simulation uses the point-kinetics subsolver.

Before running the simulation, make sure that your system meets the following requirements:

- OpenFOAM-v2412
- A GeN-Foam/develop build with FMU4FOAM (`./Allwmake --fmi`)
- OpenModelica 1.21.0 (`omc --Version`)
- Python 3.8 with PyFMI (2.10.0), Pandas (1.4.3), and NumPy (1.23.1)


### FMU generation and coupling architecture

Recommendation: Save the provided FMUs if the `omc` command does not work.

Prerequisites:

- OpenModelica and the ThermoPower package must be installed.

Several architectures have been tested with this model:

- GeN-Foam coupled with OpenModelica exported as an FMU
- GeN-Foam coupled with OpenModelica and Simulink, both exported as FMUs

Generate the FMU using the OpenModelica compiler:

```bash
omc FMUGenSecCir.mos # generate all FMUs
# or
omc FMUGenSecCirWithCtrl.mos # generate SecondaryCircuitWithControl.fmu from SecondaryCircuitWithControl.mo
# or
omc FMUGenSecCirWithoutCtrl.mos # generate SecondaryCircuitWithoutControl.fmu from SecondaryCircuitWithoutControl.mo
```

You can change the architecture in the [rootCase/system/controlDict](rootCase/system/controlDict) file by changing the `pyFileName` variable:

- `pyFileName secondaryCircuitModelica;` for GeN-Foam + OpenModelica
- `pyFileName secondaryCircuit2FMUs;` for GeN-Foam + OpenModelica + Simulink


### Load follow transient

The system uses two PID controllers. One regulates the grid frequency by controlling the turbine valve admission to balance the mechanical and electrical power. The second controls the reactivity insertion or beam modulation to improve the core power response.

![](images/2D_LFRpowerPlant_SecondaryCircuitWithControlLegendSource.png)

*Fig. 2. Balance-of-plant model used by GeN-Foam and implemented in Modelica.*


### Run a simulation

Two scenarios are proposed in this tutorial: one for load following with external reactivity and one with an external source. For both scenarios, an initial standalone GeN-Foam simulation is performed to converge the neutronics and thermal-hydraulics meshes. This improves the stability of the subsequent coupled GeN-Foam/Modelica simulation (see [`./Allrun_GeN-FoamStandalone`](./Allrun_GeN-FoamStandalone)).

For each scenario, a coupled GeN-Foam/Modelica steady-state simulation is then performed without feedback from the external reactivity or external neutron source. Once both codes have converged to a steady state, a final transient simulation is performed with a variation in the electrical power demand (load).

Run the load-follow transient:

```bash
./Allclean

# Optional, run in Allrun_loadFollowReactivity and Allrun_loadFollowSource
# ./Allrun_GeN-FoamStandalone

# In critical mode
./Allrun_loadFollowReactivity
# or in ADS mode
./Allrun_loadFollowSource
```

Analyse the data, for example:

```bash
python3 Allplot_loadFollowReactivity.py transientLoadFollowReactivity/secondaryCircuit.csv
# or
python3 Allplot_loadFollowSource.py transientLoadFollowSource/secondaryCircuit.csv
# or
python3 Allplot_loadFollowReactivity.py transientLoadFollowSource/secondaryCircuit.csv transientLoadFollowReactivity/secondaryCircuit.csv
# or
python3 Allplot_FMU.py transientULOF/secondaryCircuit.csv
# or
python3 Allplot_FMUanimate.py transientULOF/secondaryCircuit.csv
# or
python3 Allplot_loadFollowReactivity.py transientBeamTrip/secondaryCircuit.csv
```

Users are encouraged to experiment with the different architectures by changing `pyFileName`.


### Results

![](./GeN-FoamAndModelica/results_allplot_loadFollowReactivity.png)

*Fig. 3. Evolution of power plant parameters during a load-follow transient in the critical configuration.*


## All FMUs!

Two special cases, `GeN-FoamAs2FMU` and `GeN-FoamAs3FMU`, embed GeN-Foam in an FMU. This results in a more homogeneous architecture.

Go to [GeN-FoamAs2FMU](GeN-FoamAs2FMU) or [GeN-FoamAs3FMU](GeN-FoamAs3FMU) and execute:

```bash
./Allrun
```

The results can be extracted as follows:

```bash
python3 Allplot.py
```

Ultimately, the results are the same as those obtained with GeN-Foam + OpenModelica (FMU) and GeN-Foam + OpenModelica (FMU) + Simulink (FMU).