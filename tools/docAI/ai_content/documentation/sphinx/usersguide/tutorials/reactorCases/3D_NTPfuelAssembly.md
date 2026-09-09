# KIWI-B-4E NTP Fuel Assembly

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-diffusion-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]()


Author: Thomas Guilbaud, EPFL ([thomas.guilbaud@epfl.ch](mailto:thomas.guilbaud@epfl.ch))

This tutorial simulates the coupled neutronics and thermal-hydraulics behavior of a hydrogen-cooled fuel assembly from the KIWI-B-4E NTP reactor.


## Introduction

A Nuclear Thermal Propulsion (NTP) reactor is a space propulsion engine that uses the energy from a nuclear reactor to heat and expand a lightweight propellant gas. During the 1960s, the USA established an extensive research program called NERVA (Nuclear Engine for Rocket Vehicle Application) to develop NTP systems for interplanetary missions following the Apollo program. Several prototypes were ground-tested, including the KIWI-B-4E reactor. It was the first prototype to successfully restart at full power, in 1964 ([Finseth, 1991](#3-j-l-finseth-overview-of-rover-engine-tests-final-report-national-aeronautics-and-space-administration-nasa-cr-184270-february-1991)).

<img src="images/3D_NTPfuelAssembly_Reactor1965SurveyDesignKiwiB4E.png" alt="Reactor" width="450"/>

*Fig. 1: KIWI-B-4E reactor scheme from Ref. ([Zeigner, 1965](#2-v-l-zeigner-survey-description-of-the-design-and-testing-of-kiwi-b-4e-301-propulsion-reactor-los-alamos-scientific-laboratory-report-la-3311-ms-may-1965)). Dimensions are in inches.*


In rocketry, it is important to maximize engine thrust and efficiency to move a payload with a given mass of propellant. This performance can be quantified using the specific impulse, $I_{sp}$. The thrust, $F$, and $I_{sp}$ are related to the nozzle exhaust velocity, $v_2$, which depends on the nozzle chamber temperature and the molar mass of the propellant ([Sutton et al., 2010](#5-g-sutton-o-biblarz-rocket-propulsion-elements-eighth-edition-hoboken-new-jersey-john-wiley--sons-inc-2010-isbn-978-0-470-08024-5)).

$$
    v_2 \approx \sqrt{
        \frac{2 \gamma}{\gamma-1} \frac{RT}{M_{mol}}
    }
$$

$$ F = \dot{m} v_2 $$

$$ I_{sp} = \frac{v_2}{g} $$

Thus, higher temperatures and lower molar masses result in greater thrust and engine efficiency. Hydrogen, the lightest gas, was used as both the propellant and coolant for the core.

For comparison, the [RS-25 rocket engine](https://en.wikipedia.org/wiki/RS-25) used by the space shuttle, which burns liquid oxygen and hydrogen, has the following performance in a vacuum:

| Parameters                | KIWI-B-4E | RS-25    |
|:--------------------------|:---------:|:--------:|
| Exhaust velocity $v_2$    | 7549 m/s  | 4436 m/s |
| Thrust $F$                |  234 kN   | 2279 kN  |
| Specific impulse $I_{sp}$ |  770 s    |  452 s   |


## Model

### Geometry description

A KIWI-B-4E fuel assembly consists of a central hexagonal unloaded fuel element surrounded by six hexagonal fuel elements (see Fig. 2).

<img src="images/3D_NTPfuelAssembly_FuelAssembly1965SurveyDesignKiwiB4E.png" alt="FuelAssembly" width="450"/>
<img src="images/3D_NTPfuelAssembly_FuelAssemblyMesh.png" alt="FuelAssemblyMesh" height="300"/>

*Fig. 2: Fuel assembly scheme from the 1965 design survey of KIWI-B-4E ([Zeigner, 1965](#2-v-l-zeigner-survey-description-of-the-design-and-testing-of-kiwi-b-4e-301-propulsion-reactor-los-alamos-scientific-laboratory-report-la-3311-ms-may-1965)) and the mesh used in GeN-Foam.*

Each fuel element has 19 propellant channels (see Fig. 3). The fuel consists of highly enriched uranium $UC_2$ in a graphite matrix ([Zeigner, 1965](#2-v-l-zeigner-survey-description-of-the-design-and-testing-of-kiwi-b-4e-301-propulsion-reactor-los-alamos-scientific-laboratory-report-la-3311-ms-may-1965), [Finseth, 1991](#3-j-l-finseth-overview-of-rover-engine-tests-final-report-national-aeronautics-and-space-administration-nasa-cr-184270-february-1991)).

<img src="images/3D_NTPfuelAssembly_FuelElement1965SurveyDesignKiwiB4E.png" alt="FuelElement" width="450"/>

*Fig. 3: Fuel element scheme from the 1965 design survey of KIWI-B-4E ([Zeigner, 1965](#2-v-l-zeigner-survey-description-of-the-design-and-testing-of-kiwi-b-4e-301-propulsion-reactor-los-alamos-scientific-laboratory-report-la-3311-ms-may-1965)).*

In the present model, a thermal baffle separates the central unloaded element from the fuel elements. All elements are modeled as porous media.

The fuel assembly power is assumed to be 1/250 of the total full power of the KIWI-B-4E reactor. The factor 250 is the total number of fuel elements (1500) divided by the number of fuel elements per assembly (6) ([Finseth, 1991](#3-j-l-finseth-overview-of-rover-engine-tests-final-report-national-aeronautics-and-space-administration-nasa-cr-184270-february-1991)).


### Numerical models

This model uses the coupled neutronics **diffusion** sub-solver and the thermal-hydraulics **porous k-epsilon** sub-solver.

The thermophysical properties model for $H_2$, implemented in OpenFOAM format, is used to model the coolant. During operation, the hydrogen is in a supercritical state. It is also possible to use the `PengRobinsonGas` or `PerfectGas` equations of state from OpenFOAM; these produce comparable results.

The multi-group XSs (MGXS) were generated using a core model of KIWI-B-4E in OpenMC ([Romano, 2015](#6-paul-k-romano-et-al-openmc-a-state-of-the-art-monte-carlo-code-for-research-and-development-in-ann-nucl-energy-82-2015-pp-90–97)). An average XS set was calculated for the entire core and assigned to the `fuelElement` zone. A filter was applied to the XS set for `centralUnloadedFuelElement`. Perturbed MGXS are provided for the fuel temperature and coolant density.

### Correlations

The friction factor and heat-transfer coefficient for the fuel element are computed using the following equations:

- From Ref. ([Taler, 2016](#7-dawid-taler-determining-velocity-and-friction-factor-for-turbulent-flow-in-smooth-tubes-international-journal-of-sciences-105-2016-pp-109-122)), for $Re \in [3e3; 1e7]$:
    $f = (1.2776 log(Re)-0.406)^{-2.246}$

- From Ref. ([Walton, 1992](#4-james-t-w-walton-program-elm-a-tool-for-rapid-thermal-hydraulic-analysis-of-solid-core-nuclear-rocket-fuel-elements-lewis-research-center-nasa-tm-105867-november-1992)), N°10 Wolf-McCarthy II, for $T_w/T_b \in [1.5; 2.8]$ and $Re \in [7800; 1.55e6]$:
    $Nu = 0.023 Re^{0.8} Pr^{0.4} (T_w/T_b)^{-0.3}$


## How to run

If no `polyMesh` folders are provided, compute the mesh from the `.unv` files using:

```shell
# If mesh/*.unv are available
./Allmesh
```

Then clean and run:

```shell
./Allclean
./Allrun
# or
./Allrun_parallel # Currently 2 cores
# or
./Alltest
```

The results can be extracted using the following script:

```shell
./Allpostprocess steadyState 20
```

To plot the results:

```shell
python3 AllplotAxialDistribution.py steadyState/postProcessing/sampleNeutroDict/neutroRegion/20/NeutroAxial_TCool_TFuel_flux0_flux1_oneGroupFlux_powerDensity_rhoCool.xy

python3 AllplotAxialDistribution.py steadyState/postProcessing/sampleFluidDict/neutroRegion/20/FluidAxial_T_Tmatrix.lumpedNuclearStructure_Tmax.lumpedNuclearStructure_Tsurface.lumpedNuclearStructure_magU_p_powerDensityNeutronics.xy
```

To print the main system parameters:

```shell
python3 analysis.py steadyState/log.GeN-Foam
```


## Results

### Main parameters in steady-state

This table was generated using the [`analysis.py`](./analysis.py) script. The reference values are taken from Refs. ([Elder, 1964](#1-m-elder-preliminary-report-kiwi-b-4e-301-los-alamos-scientific-laboratory-report-la-3185-ms-october-1964)), ([Zeigner, 1965](#2-v-l-zeigner-survey-description-of-the-design-and-testing-of-kiwi-b-4e-301-propulsion-reactor-los-alamos-scientific-laboratory-report-la-3311-ms-may-1965)), and ([Finseth, 1991](#3-j-l-finseth-overview-of-rover-engine-tests-final-report-national-aeronautics-and-space-administration-nasa-cr-184270-february-1991)).

|                             | Unit | Ref.  | GeN-Foam | Error [%] |
|:----------------------------|:----:|:-----:|:--------:|:---------:|
| Core power                  | MW   |   937 |      937 |      0.00 |
| Core inlet mass flowrate    | kg/s |    31 |     30.6 |      1.14 |
| Core plenum inlet pressure  | MPa  | 3.861 |    3.877 |      0.42 |
| Core plenum outlet pressure | MPa  | 3.427 |    3.427 |      0.00 |
| Core plenum inlet temperature | K  |  83.3 |     83.3 |      0.00 |
| Core plenum outlet temperature | K  |  1972 |   1925.0 |      2.38 |
| Exhaust velocity            | m/s  |  7549 |     7458 |      1.20 |
| Thrust                      | kN   | 234.0 |    228.6 |      2.32 |
| Isp (outlet plenum)         | s    |   770 |    761.0 |      1.16 |


### Axial distributions in steady-state

The following graphs were generated using the [`AllplotAxialDistribution.py`](./AllplotAxialDistribution.py) script.


<img src="images/3D_NTPfuelAssembly_fuelElementAxialDistribution.png" alt="powerDistribution" width="450"/>

*Fig. 4: Axial distribution summary in a KIWI-B-4E fuel element, including temperatures, velocity, pressure, power density, and experimental data from Ref. ([Elder, 1964](#1-m-elder-preliminary-report-kiwi-b-4e-301-los-alamos-scientific-laboratory-report-la-3185-ms-october-1964)) at t=20400s.*


<img src="images/3D_NTPfuelAssembly_axialPowerDistribution.png" alt="powerDistribution" width="450"/>

*Fig. 5: Axial distribution of the power density in a KIWI-B-4E fuel element.*


<img src="images/3D_NTPfuelAssembly_axialFluxDistribution.png" alt="powerDistribution" width="450"/>

*Fig. 6: Axial distribution of the neutron fluxes in a KIWI-B-4E fuel element.*


<img src="images/3D_NTPfuelAssembly_axialTemperatureDistribution.png" alt="temperatureDistribution" width="450"/>

*Fig. 7: Axial distribution of the temperatures in a KIWI-B-4E fuel element.*


<img src="images/3D_NTPfuelAssembly_axialDensityDistribution.png" alt="hydrogenDensityDistribution" width="450"/>

*Fig. 8: Axial distribution of the hydrogen density in a KIWI-B-4E fuel element.*


<img src="images/3D_NTPfuelAssembly_axialVelocityDistribution.png" alt="hydrogenVelocityDistribution" width="450"/>

*Fig. 9: Axial distribution of the hydrogen velocity in a KIWI-B-4E fuel element.*


<img src="images/3D_NTPfuelAssembly_axialPressureDistribution.png" alt="hydrogenPressureDistribution" width="450"/>

*Fig. 10: Axial distribution of the pressure in a KIWI-B-4E fuel element.*


### Observations

- The model is sensitive to the equation of state, friction model, and heat-transfer model.
- The $I_{sp}$ and thrust are within the range of standard NTP performance values from the NERVA program (approximately 800 s and 230 kN, respectively ([Finseth, 1991](#3-j-l-finseth-overview-of-rover-engine-tests-final-report-national-aeronautics-and-space-administration-nasa-cr-184270-february-1991))).
- The core power density peaks below the core mid-plane, close to the upper core inlet plenum.
- When the Courant number is increased above 1, the outlet mass flow rate differs significantly from the inlet mass flow rate.


## References

#### [1] M. Elder. "Preliminary Report KIWI-B-4E-301," Los Alamos Scientific Laboratory report LA-3185-MS, October 1964.

#### [2] V. L. Zeigner. "Survey Description of the Design and Testing of KIWI-B-4E-301 Propulsion Reactor," Los Alamos Scientific Laboratory report LA-3311-MS, May 1965.


#### [3] J. L. Finseth. "Overview of ROVER engine tests final report," National Aeronautics and Space Administration, NASA-CR-184270, February 1991.

#### [4] James T. Walton. "Program ELM: A Tool for Rapid Thermal-Hydraulic Analysis of Solid-Core Nuclear Rocket Fuel Elements," Lewis Research Center, NASA-TM-105867, November 1992.

#### [5] G. Sutton, O. Biblarz. "Rocket Propulsion Elements," Eighth Edition. Hoboken, New Jersey: John Wiley & Sons, Inc, 2010. isbn: 978-0-470-08024-5.

#### [6] Paul K. Romano et al. "OpenMC: A State-of-the-Art Monte Carlo Code for Research and Development". In: Ann. Nucl. Energy 82 (2015), pp. 90–97.

#### [7] Dawid Taler. "Determining velocity and friction factor for turbulent flow in smooth tubes," International Journal of Sciences, 105, (2016), pp. 109-122.