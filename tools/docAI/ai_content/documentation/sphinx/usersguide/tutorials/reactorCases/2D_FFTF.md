# Fast Flux Test Facility — LOFWOS-13 Test

Tags:  
[![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]()  
[![badge](https://img.shields.io/badge/Neutronics-pointKinetics-blue.svg)]()  
[![badge](https://img.shields.io/badge/Multiphysics-picardLoop-orange.svg)]()

Authors: Stefan Radman  
Review and Editing: Carlo Fiorina

---

## Introduction

This case models the **Fast Flux Test Facility (FFTF)**, a decommissioned sodium-cooled fast reactor located at the Hanford Site (WA, USA) and operated during the 1980s. FFTF used a **hybrid pool–loop configuration**, with the primary pumps and intermediate heat exchangers (IHXs) located in an external loop surrounding the reactor vessel.

<img src="images/2D_FFTF_circuit.png" alt="FFTF_circuit" width="600"/>

*Fig. 1 – Overview of the FFTF primary and secondary loops [1, 2].*

This setup reproduces the **LOFWOS-13 experiment**, which was designed to evaluate the performance of the **Gas Expansion Modules (GEMs)**, a passive safety feature located at the core periphery.

GEMs are closed-top, open-bottom assemblies that are partially filled with argon. During normal operation, the hydrostatic head compresses the gas, causing the sodium free surface to rise above the active core. During a ULOF transient, the pressure drop allows the gas to expand, lowering the sodium level **below** the core. This radially “unshields” part of the core, replacing sodium with argon and producing strong negative reactivity by increasing neutron leakage.

Given the small diameter of the FFTF core (approximately 1 m), this feedback is highly effective.

<img src="images/2D_FFTF_GEM.png" alt="FFTF_GEM" width="600"/>

*Fig. 2 – Operating principles of the GEMs [1, 2].*

The LOFWOS-13 sequence consists of:

- steady state at **full flow** and **half of nominal power**;
- **pump trip**; and
- observation of the GEM-driven reactivity response.

---

## Calculation Details

The model uses a **hybrid mesh**: a **2° wedge** for the vessel and parallelepipeds for the external loops. Absolute volumes are scaled by **360/2** to represent the complete FFTF primary circuit.

<img src="images/2D_FFTF_mesh.png" alt="FFTF_Mesh" width="400"/>

*Fig. 3 – Thermal-hydraulics computational domain.*

The simulation consists of:

1. **Steady state**: 900 s of model time.
2. **Transient**: governed by the `pointKinetics` model.

The steady-state power is set using `powerDensityStructure` in `0/fluidRegion`.  
Alternatively, `Allrun_powerFromDiffusion` performs an initial diffusion solve and uses the resulting power distribution.

### Performance

Approximate runtimes on five cores (Intel i5-8600K @ 3.60 GHz) are:

- ~820 s for the steady state;
- ~3700 s for the transient.

The transient begins at **t = 910 s** and ends at **t = 1200 s**.  
You can extend the simulation by editing `endTimeT` in `Allrun`.

---

## Porous Regions (cellZones)

| No. | Name |
|----:|--------------------------|
| 1  | Lower fuel shield |
| 2  | Inner fuel |
| 3  | Upper fuel shield |
| 4  | Lower CR shield |
| 5  | Control rod (CR) |
| 6  | Outer fuel |
| 7  | GEM |
| 8  | Lower reflector shield |
| 9  | Reflector |
| 10 | Upper reflector shield |
| 11 | Radial shield |
| 12 | Diagrid |
| 13 | Bypass |
| 14 | Lower plenum |
| 15 | Upper plenum |
| 16 | Primary hot leg |
| 17 | Primary pump |
| 18 | Primary junction |
| 19 | IHX (primary side) |
| 20 | Primary cold leg |
| 21 | Secondary cold leg |
| 22 | Secondary pump |
| 23 | Secondary junction |
| 24 | IHX (secondary side) |
| 25 | Secondary hot leg |

---

## GeN-Foam Features Demonstrated

This case illustrates several advanced capabilities:

### **1. `gapHPowerDensityTable`**

Defines gap conductance as a function of linear power.

### **2. Time-dependent `momentumSource`**

Configured in `constant/fluidRegion/phaseProperties`.

### **3. GEM Model (partial implementation)**

- The reactivity map is specified in the `nuclearData` sub-dictionary within `constant/neutroRegion/nuclearPropeties/`.
- Flow is measured over a specified `faceZone`.
- The height–flow correlation is currently hard-coded based on FFTF data.

### **4. Point Kinetics with Decay Heat**

Decay power is specified using either a table or an OpenFOAM `Function1` in  
`0/uniform/reactorState`.

### **5. Heat Exchanger Coupling**

Handles heat transfer between two separate mesh regions: the primary and secondary sides.

### **6. `cellCenteredFaceReconstruction` Momentum Mode**

Uses a hybrid method that reduces diffusion while preserving stability at porous interfaces.  
The method is controlled by:

- `porousInterfaceSharpness ∈ [0,1]`

This case uses **0.5**.

---


## Notes on the Plots

The plotted results show the evolution of total power, mass flow rates through various faceZones, bulk temperatures associated with various faceZones, and the reactivity contributions of different components in dollars. Experimental results are identified by `exp`.

---

## Limitation of the Model

The FFTF core was largely heterogeneous in the radial thermal-hydraulic direction. As a result, neighboring assemblies could have significantly different power-to-flow ratios and outlet temperatures. Representing the core using only two averaged regions—`innerCore` and `outerCore`—eliminates this heterogeneity. This can be observed by comparing the experimental PIOTA2 temperature with the `innerCore` temperature. The PIOTA2 assembly, which belongs to the inner-core region of FFTF, had a higher power-to-flow ratio than the regional average. Therefore, the results do not match the experimental magnitude perfectly.

Accurate temperature predictions late in the transient are complicated by the fact that both power and flow are fractions of their steady-state values. Even slight deviations from the experimental power-to-flow ratio can lead to substantial temperature differences in various regions of the model.

The model is preliminary. Many parameters that strongly influence the transient evolution, such as the gap-conductance-versus-linear-power map, have not yet been fully optimized. Nevertheless, the overall trends are reproduced reasonably well, especially during the first minute of the transient. During this period, power evolution is dominated by Doppler, fuel axial expansion, and GEM reactivity contributions.

---

## Results

<img src="images/2D_FFTF_steadyState.png" alt="FFTF_steadyState" width="600"/>

*Fig. 4 – Temperature field at steady state.*


<img src="images/2D_FFTF_steadyState_oneGroupFlux.png" alt="FFTF_steadyState_oneGroupFlux" width="600"/>

*Fig. 5 – One-group neutron flux in the core at steady state.*


<img src="images/2D_FFTF_transient.png" alt="FFTF_transient" width="900"/>

*Fig. 6 – Evolution of temperature, power, mass flow rate, and reactivity during the LOFWOS-13 test.*


<img src="images/2D_FFTF_transient.gif" alt="FFTF transient animation" width="900"/>

*Fig. 7 – Evolution of the temperature field during the LOFWOS-13 test.*

---

## References

[1] Radman, S., Fiorina, C., Song, P., Pautz, A. (2022).  
*Development of a point-kinetics model in OpenFOAM, integration in GeN-Foam, and validation against FFTF experimental data.*  
Annals of Nuclear Energy, 168(2022), 108891. https://doi.org/10.1016/j.anucene.2021.108891

[2] Cabell, C. (1980).  
*Summary description of the Fast Flux Test Facility.*  
Hanford Engineering Development Laboratory, Richland, WA.  
http://www.osti.gov/servlets/purl/6032523/


---

## How to Run

```bash
./Allrun
# or
./Allrun_parallel
```