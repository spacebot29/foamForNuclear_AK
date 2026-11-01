# GeN-Foam regression test suite

Regression test of 20-Oct-2026 - 08:43:25  
OpenFOAM Version: v2606  
Tutorials successfully completed: 79/82  [![regressionTest](https://img.shields.io/badge/Alltest-failed-red.svg?style=flat-square)]()  

## Summary

| Tutorial | Status | Time | GeN-Foam memory usage [Gb] |
|:---------|:------:|:-:|:-:|
| ../tests | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| guidedCases/1_reactorSlab_1D_1Gr_neutronicDiffusion | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| guidedCases/2_reactorSlabReflected_1D_1Gr_neutronicDiffusion | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| featureCases/1D_boiling | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:15:40 | .151 < 0.2 |
| featureCases/1D_CHF/imposedPower | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:24:24 | .151 < 0.2 |
| featureCases/1D_CHF/imposedTemperature | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:05:39 | .151 < 0.2 |
| featureCases/1D_HX/onePhase | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:10 | .165 < 0.2 |
| featureCases/1D_HX/twoPhase | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:02:36 | .167 < 0.2 |
| featureCases/1D_PSBT_SC/Phase_Ex1_12223 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:15 | .148 < 0.2 |
| featureCases/1D_PSBT_SC/PhaseII_Ex1_01_5215 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:03:56 | .162 < 0.2 |
| featureCases/1D_PSBT_SC/PhaseII_Ex2_04_6770 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 01:22:18 | .157 < 0.2 |
| featureCases/2D_cavityBoussinesq | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:01:25 | .154 < 0.2 |
| featureCases/2D_externalSourceDiffusion | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:04 | .165 < 0.2 |
| featureCases/2D_flowOverHeatedPlate | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:09:53 | .198 < 0.2 |
| featureCases/2D_fullCoupling | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:15 | .158 < 0.2 |
| featureCases/2D_KNS37-L22 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 03:58:21 | .173 < 0.3 |
| featureCases/2D_onePhaseAndPointKineticsCoupling | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:01:05 | .157 < 0.2 |
| featureCases/2D_onePhaseAndSubcriticalPointKineticsCoupling | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:01:52 | .156 < 0.2 |
| featureCases/2D_voidMotionNoPhaseChange | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:01:11 | .157 < 0.2 |
| reactorCases/1D_MSR_pointKinetics | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:04:09 | .160 < 0.2 |
| reactorCases/1D_thermalMSR_pointKinetics | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:04:21 | .159 < 0.2 |
| reactorCases/2D_FFTF | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 03:58:22 | .208 < 0.3 |
| reactorCases/2D_MSFR | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:23:50 | .269 < 0.3 |
| reactorCases/3D_genericParticleBedNTP | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 01:56:09 | .246 < 1.5 |
| reactorCases/3D_gFHR | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:26:32 | 1.016 < 1.5 |
| reactorCases/3D_HTR-10 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 01:40:41 | 1.089 < 1.5 |
| reactorCases/3D_KIWI-B-4E | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 03:06:46 | .932 < 1.5 |
| reactorCases/3D_NTPfuelAssembly | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 01:37:10 | .199 < 0.2 |
| reactorCases/3D_SmallESFR | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:13:43 | .231 < 1.0 |
| reactorCases/Godiva_SN | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 01:30:56 | 1.322 < 1.5 |
| offbeat/Verification/mechanics/beamBending | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:01:07 | 0 < 0.2 |
| offbeat/Verification/mechanics/contact/forceConservation | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:04 | 0 < 0.2 |
| offbeat/Verification/mechanics/contact/hertzContact | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:08 | 0 < 0.2 |
| offbeat/Verification/mechanics/multiMaterial/biMaterialBlock1 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:03 | 0 < 0.2 |
| offbeat/Verification/mechanics/multiMaterial/biMaterialBlock2 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:02 | 0 < 0.2 |
| offbeat/Verification/mechanics/multiMaterial/biMaterialCylinder1 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:23 | 0 < 0.2 |
| offbeat/Verification/mechanics/multiMaterial/biMaterialCylinder2 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:12 | 0 < 0.2 |
| offbeat/Verification/mechanics/multiMaterial/biMaterialSkewBlock1 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:03 | 0 < 0.2 |
| offbeat/Verification/mechanics/multiMaterial/biMaterialSkewBlock2 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:03 | 0 < 0.2 |
| offbeat/Verification/mechanics/plateHole | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:09 | 0 < 0.2 |
| offbeat/Verification/burnupFBR | [![Alltest](https://img.shields.io/badge/Alltest-failed-red.svg?style=flat-square)]() | 00:00:07 | 0 < 0.2 |
| offbeat/Verification/laserHeating | [![Alltest](https://img.shields.io/badge/Alltest-failed-red.svg?style=flat-square)]() | 00:00:03 | 0 < 0.2 |
| offbeat/Verification/testBetaFraction | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:11 | 0 < 0.2 |
| offbeat/Verification/testUserParameters | [![Alltest](https://img.shields.io/badge/Alltest-failed-red.svg?style=flat-square)]() | 00:00:12 | 0 < 0.2 |
| offbeat/Verification/gapVolume | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| offbeat/Verification/gapVolume1D | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:02 | 0 < 0.2 |
| offbeat/Verification/gapVolumeHeatedFuel | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:13 | 0 < 0.2 |
| offbeat/Verification/gapVolumeHeatedFuel1D | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| offbeat/Verification/heatConservation | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:37 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/gapVolume1Dsphere | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:03 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/hollowsphere_1D | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:03 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/sphere_1D | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/sphere_vhgr | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testBuffer_E_nu | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testBuffer_alpha | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:15 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testBuffer_creep | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:03:15 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testBuffer_k | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testBuffer_swelling | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:04 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testPyC_E_nu | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testPyC_alpha | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:05 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testPyC_alpha_spherical | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testPyC_creep | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:04 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testPyC_swelling | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:14 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testSiC_creep | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:04 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testSiC_k_Cp_E_alpha | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:02 | 0 < 0.2 |
| offbeat/Verification/trisoModulesTest/testSwellingMatpro | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:02 | 0 < 0.2 |
| offbeat/Verification/NaCoolantChannelModel/vsAnalytical | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:26 | 0 < 0.2 |
| offbeat/Verification/NaCoolantChannelModel/vsTRACE | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:04 | 0 < 0.2 |
| offbeat/Verification/actinidesRedistribution | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:22 | 0 < 0.2 |
| offbeat/Verification/waterCoolantChannel/Case_ABWR | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:05:18 | 0 < 0.2 |
| offbeat/Verification/waterCoolantChannel/Case_AP1000 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:16 | 0 < 0.2 |
| offbeat/Verification/waterCoolantChannel/Case_BWR4 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:01:53 | 0 < 0.2 |
| offbeat/Verification/waterCoolantChannel/Case_VVER440 | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:12 | 0 < 0.2 |
| offbeat/Verification/mechanics/thickCylinderExpansion | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:02:30 | 0 < 0.2 |
| offbeat/Verification/mechanics/volumeConservationLargeStrain | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:51 | 0 < 0.2 |
| offbeat/Verification/neutronics/cylindricalPellet/testDifferentEnrichments | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:06 | 0 < 0.2 |
| offbeat/Verification/neutronics/cylindricalPellet/testDifferentRadii | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:16 | 0 < 0.2 |
| offbeat/Verification/neutronics/hollowPellet/testDifferentEnrichments | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:08 | 0 < 0.2 |
| offbeat/Verification/neutronics/hollowPellet/testDifferentRadii | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:14 | 0 < 0.2 |
| offbeat/Verification/porosity | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:01:19 | 0 < 0.2 |
| offbeat/Verification/porosityDynamicMesh | [![Alltest](https://img.shields.io/badge/Alltest-passed-color.svg?style=flat-square)]() | 00:00:01 | 0 < 0.2 |

--------------------------------------------------------------------------------

## ../tests

Test mole fraction x_H with 5% threshold ... passed with 5 points

Test rho (density) with 15% threshold ... passed with 112 points

Test cp (isobaric specific heat capacity) with 10% threshold ... passed with 40 points

Test cv (isochoric specific heat capacity) with 15% threshold ... passed with 28 points

Test mu (dynamic viscosity) with 25% threshold ... 
     WARNING: mu(1.03421e+07 Pa, 83.3333 K) = 6.65438e-06 Pa.s (exp: 5.1228e-06) -> rel error = 0.260092
     WARNING: mu(3.10264e+07 Pa, 83.3333 K) = 1.17613e-05 Pa.s (exp: 8.70808e-06) -> rel error = 0.298321
passed with 112 points

Test Ha (specific enthalpy) with 50% threshold ... passed with 112 points

Test D (diffusion) with 5% threshold ... passed with 6 points

Test S (specific entropy) with 15% threshold ... passed with 112 points

Test 1D polyharmonic spline RBF with 0.01% threshold ... passed with 4 points

Test 2D polyharmonic spline RBF with 0.01% threshold ... passed with 5 points

Test 2D polyharmonic spline RBF for small values with 0.02% threshold ... passed with 2 points


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## guidedCases/1_reactorSlab_1D_1Gr_neutronicDiffusion

Run tutorial 1_reactorSlab_1D_1Gr_neutronicDiffusion ...

Done running tutorial 1_reactorSlab_1D_1Gr_neutronicDiffusion ...

1_reactorSlab_1D_1Gr_neutronicDiffusion has converged 

All tests passed

Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## guidedCases/2_reactorSlabReflected_1D_1Gr_neutronicDiffusion

Run tutorial 2_reactorSlabReflected_1D_1Gr_neutronicDiffusion ...

Done running tutorial 2_reactorSlabReflected_1D_1Gr_neutronicDiffusion ...

2_reactorSlabReflected_1D_1Gr_neutronicDiffusion has converged 

All tests passed

Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/1D_boiling

Run tutorial 1D_boiling ...

Done running tutorial 1D_boiling ...

1D_boiling has converged 


Time = 00:15:40

Memory = .151 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/1D_CHF/imposedPower

Run tutorial 1D_CHF imposedPower ...

Done running tutorial 1D_CHF imposedPower ...

1D_CHF imposedPower has converged 

Structure temperature at the top of the channel at 90 seconds with 0.01 relative error
Perfect match:
|          | Simulated | Expected |
|:---------|:---------:|:--------:|
| TwallTop | 2625.15 | 2617.31 |

Time = 00:24:24

Memory = .151 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/1D_CHF/imposedTemperature

Run tutorial 1D_CHF imposedTemperature ...

Done running tutorial 1D_CHF imposedTemperature ...

1D_CHF imposedTemperature has converged 

Heat flux of the structure at the top of the channel at 40 seconds with 0.01 relative error
Perfect match:
|           | Simulated | Expected |
|:----------|:---------:|:--------:|
| Qwall Top | 33424.3 | 33424.3 |

Time = 00:05:39

Memory = .151 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/1D_HX/onePhase

Run tutorial 1D_HX onePhase ...

Done running tutorial 1D_HX onePhase ...

1D_HX onePhase has converged 


Time = 00:00:10

Memory = .165 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/1D_HX/twoPhase

Run tutorial 1D_HX twoPhase ...

Done running tutorial 1D_HX twoPhase ...

1D_HX twoPhase has converged 


Time = 00:02:36

Memory = .167 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/1D_PSBT_SC/Phase_Ex1_12223

Run tutorial 1D_PSBT_SC ...

Done running tutorial 1D_PSBT_SC ...

1D_PSBT_SC has converged 

alpha.vapour at the end of the channel with 0.05 relative error
Perfect match:
|              | Simulated | Expected |
|:-------------|:---------:|:--------:|
| alpha vapour | 0.133727 | 0.131886 |

Time = 00:00:15

Memory = .148 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/1D_PSBT_SC/PhaseII_Ex1_01_5215

Run tutorial PSBT_Rod_Bundle_CHF PhaseII_Ex1_01_5215 ...

Done running tutorial PSBT_Rod_Bundle_CHF PhaseII_Ex1_01_5215 

PSBT_Rod_Bundle_CHF PhaseII_Ex1_01_5215 has converged 

alpha.vapour at the end of the channel with 0.01 relative error
Perfect match:
|                       | Simulated | Expected |
|:----------------------|:---------:|:--------:|
| Max alpha vapour      | 0.123834 | 0.123835 |
| T at max alpha vapour | 620.178 | 620.178 |

Time = 00:03:56

Memory = .162 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/1D_PSBT_SC/PhaseII_Ex2_04_6770

Run tutorial PSBT_Rod_Bundle_CHF PhaseII_Ex2_04_6770 ...

Done running tutorial PSBT_Rod_Bundle_CHF PhaseII_Ex2_04_6770 

PSBT_Rod_Bundle_CHF PhaseII_Ex2_04_6770 has converged 

alpha.vapour at the end of the channel with 0.05 relative error
Perfect match:
|                       | Simulated | Expected |
|:----------------------|:---------:|:--------:|
| Max alpha vapour      | 0.322955 | 0.319074 |
| T at max alpha vapour | 625.839 | 625.826 |

Time = 01:22:18

Memory = .157 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/2D_cavityBoussinesq

Run tutorial 2D_cavityBoussinesq ...

Done running tutorial 2D_cavityBoussinesq ...

2D_cavityBoussinesq has converged 


Time = 00:01:25

Memory = .154 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/2D_externalSourceDiffusion

Run tutorial 2D_externalSourceDiffusion ...

Done running tutorial 2D_externalSourceDiffusion ...

Steady-state has converged 

The relation S/(1-keff) = S + nuSigmaF*phi has been verified

Test power and fluxes  
Perfect match:
|             | Simulated | Expected |
|:------------|:---------:|:--------:|
| Total power | 53214.3 | 53214.3 |
| Flux 0      | 23260.9 | 23260.9 |
| Flux 1      | 29953.4 | 29953.4 |
| Source 0    | 3346.28 | 3346.28 |
| Source 1    | 3346.28 | 3346.28 |

Time = 00:00:04

Memory = .165 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/2D_flowOverHeatedPlate

Running tutorials...
Done running tutorials.

Results comparison:
| Case              | Tmax (sim) | Tmax (exp) | Converged | Status |
|:------------------|:----------:|:----------:|:---------:|:------:|
| CHTLoop           | 309.278000 | 309.287000 |       YES |     OK |
| boundaryCoupling  | 309.278000 | 309.287000 |       YES |     OK |

Time = 00:09:53

Memory = .198 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/2D_fullCoupling

Run tutorial 2D_fullCoupling ...

Done running tutorial 2D_fullCoupling ...

Steady State has converged 

Transient (no driveline) has converged 


Time = 00:00:15

Memory = .158 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/2D_KNS37-L22

Run tutorial 2D_KNS37-L22 ...

Done running tutorial 2D_KNS37-L22 ...

2D_KNS37-L22 has converged 

Test with 0.2 relative error
Perfect match:
|                   | Simulated | Expected |
|:------------------|:---------:|:--------:|
| Time              | 12.46930890837373 | 12.514 |
| alpha.vapour      | 0.165912 | 0.178709 |
| T.activeStructure | 827.441500 | 830.2673 |

Time = 03:58:21

Memory = .173 Gb (Passed, expected: 0.3 Gb)

--------------------------------------------------------------------------------

## featureCases/2D_onePhaseAndPointKineticsCoupling

Run tutorial 2D_onePhaseAndPointKineticsCoupling ...

Done running tutorial 2D_onePhaseAndPointKineticsCoupling ...

Steady State has converged 

Transient (no driveline) has converged 

Transient (with driveline) has converged 

Transient (with boron) has converged 


Time = 00:01:05

Memory = .157 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/2D_onePhaseAndSubcriticalPointKineticsCoupling

Run tutorial 2D_onePhaseAndSubcriticalPointKineticsCoupling rampSource ...

Run tutorial 2D_onePhaseAndSubcriticalPointKineticsCoupling rampReactivity ...

Done running tutorial 2D_onePhaseAndSubcriticalPointKineticsCoupling ...

Steady-State has converged 

Transient ramp source has converged 

Transient ramp reactivity has converged 

Final powers with 0.001 relative error

Perfect match:
|                             | Simulated | Expected | Theory |
|:----------------------------|:---------:|:--------:|:------:|
| Total power ramp Source     | 19963400.000000 | 19963400 | 20000000 |
| Total power ramp Reactivity | 19927100.000000 | 19927100 | 20000000 |

Time = 00:01:52

Memory = .156 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## featureCases/2D_voidMotionNoPhaseChange

Run tutorial 2D_voidMotionNoPhaseChange ...

Done running tutorial 2D_voidMotionNoPhaseChange ...

2D_voidMotionNoPhaseChange has converged 


Time = 00:01:11

Memory = .157 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## reactorCases/1D_MSR_pointKinetics

Run tutorial 1D_MSR_pointKinetics ...

Done running tutorial 1D_MSR_pointKinetics ...

Steady state has converged 

Transient has converged 

Transient end has converged 

Power at the end of transient with 0.01 relative error
Perfect match:
|       | Simulated | Expected |
|:------|:---------:|:--------:|
| Power | 613784000 | 613794000 |

Time = 00:04:09

Memory = .160 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## reactorCases/1D_thermalMSR_pointKinetics

Run tutorial 1D_MSR_pointKinetics ...

Done running tutorial 1D_MSR_pointKinetics ...

Steady state has converged 

Transient has converged 

Transient end has converged 

Transient substepping has converged 

Transient end substepping has converged 

Power at the end of transient with 0.01 relative error
Perfect match:
|       | Simulated | Expected |
|:------|:---------:|:--------:|
| Power | 414546000 | 415258000 |
Power at the end of transient_substepping with 0.01 relative error
Perfect match:
|       | Simulated | Expected |
|:------|:---------:|:--------:|
| Power | 414546000 | 415258000 |

Time = 00:04:21

Memory = .159 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## reactorCases/2D_FFTF

Run tutorial 2D_FFTF ...

Done running tutorial 2D_FFTF ...

Energy steady state has converged 

Transient has converged 

Reactivity contributions with 0.01 relative error
Perfect match:
|             | Simulated | Expected |
|:------------|:---------:|:--------:|
| Doppler     | 238.4387 | 238.4388 |
| Cladding    | 0.9126991 | 0.912395 |
| Density     | -2.372054 | -2.372096 |
| Structures  | -5.527848 | -5.52882 |
| Driveline   | -7.459634 | -7.459141 |
| GEM         | -464.8499 | -464.8499 |
| Total power | 28793.89 | 28793.78 |

Time = 03:58:22

Memory = .208 Gb (Passed, expected: 0.3 Gb)

--------------------------------------------------------------------------------

## reactorCases/2D_MSFR

Run tutorial 2D_MSFR ...

Done running tutorial 2D_MSFR ...

Thermal-hydraulic steady state has converged 

Energy steady state has converged 

Transient has converged 

Test keff and power with 0.001 relative error  
Perfect match:
|             | Simulated | Expected |
|:------------|:---------:|:--------:|
| keff        | 0.959876 | 0.960283 |
| Total power | 20000000 | 20000000 |

Time = 00:23:50

Memory = .269 Gb (Passed, expected: 0.3 Gb)

--------------------------------------------------------------------------------

## reactorCases/3D_genericParticleBedNTP

Run tutorial 3D_genericParticleBedNTP ...

Done running tutorial 3D_genericParticleBedNTP ...

3D_genericParticleBedNTP has converged 

|                 Quantity                |   Simulated  | Expected  |
|:----------------------------------------|:------------:|:---------:|
| innerPropellantOutlet15                 | 805.29712    | 804.86569 |
| innerPropellantOutlet16                 | 1362.5251    | 1361.7657 |
| innerPropellantOutlet17                 | 1580.1392    | 1579.3129 |
| innerPropellantOutlet18                 | 1577.9273    | 1577.1483 |
| innerPropellantOutlet22                 | 1151.9201    | 1151.2722 |
| innerPropellantOutlet23                 | 1435.9134    | 1435.1303 |

Perfect match

Time = 01:56:09

Memory = .246 Gb (Passed, expected: 1.5 Gb)

--------------------------------------------------------------------------------

## reactorCases/3D_gFHR

Run tutorial 3D_gFHR ...

Done running tutorial 3D_gFHR ...

Steady state NSSP has converged 

Steady state LPS has converged 

Max temperatures (avg min max) in trisos  
Perfect match:
|           | Simulated | Expected |
|:----------|:---------:|:--------:|
| Tfmax avg | 981.812 | 981.808 |
| Tfmax min | 900.664 | 900.664 |
| Tfmax max | 1062.96 | 1062.87 |

Time = 00:26:32

Memory = 1.016 Gb (Passed, expected: 1.5 Gb)

--------------------------------------------------------------------------------

## reactorCases/3D_HTR-10

Run tutorial 3D_HTR-10 ...

Done running tutorial 3D_HTR-10 ...

Steady state has converged 

Max temperatures (avg min max) in trisos
Perfect match:
|           | Simulated | Expected |
|:----------|:---------:|:--------:|
| Tfmax avg | 774.383 | 774.446 |
| Tfmax min | 523.15 | 523.15 |
| Tfmax max | 1441.4 | 1441.35 |

Time = 01:40:41

Memory = 1.089 Gb (Passed, expected: 1.5 Gb)

--------------------------------------------------------------------------------

## reactorCases/3D_KIWI-B-4E

Run tutorial 3D_KIWI-B-4E ...

Done running tutorial 3D_KIWI-B-4E ...

Neutronics steady state has converged 

Fluid-Mechanics steady state has converged 

Thermal-hydraulic steady state has converged 

Simulation & reference comparison
  -> 0.001 % maximum relative error for (keff, power neutro & fluid)
  -> 0.05 % maximum relative error for (Tout)

|                         | Simulated | Expected  | Error [%] |
|:------------------------|:---------:|:---------:|:---------:|
| keff                    | 1.0940776 | 1.0940776 |         0 | # Passed
| Total power neutro [MW] |     905.0 |       905 |         0 | # Passed
| Total power fluid  [MW] | 905.00011 |       905 |   -.00001 | # Passed
| Outlet temperature  [K] |  1762.667 |  1762.667 |         0 | # Passed

All test passed


Time = 03:06:46

Memory = .932 Gb (Passed, expected: 1.5 Gb)

--------------------------------------------------------------------------------

## reactorCases/3D_NTPfuelAssembly

Run tutorial 3D_NTPfuelAssembly ...

Done running tutorial 3D_NTPfuelAssembly ...

Steady state neutronics & thermal-hydraulics has converged 

Simulation & reference comparison
  -> 0.1 % maximum relative error for (keff, power neutro & fluid)
  -> 5 % maximum relative error for (mass flow, Tout)

|                         | Simulated | Expected  | Error [%] |
|:------------------------|:---------:|:---------:|:---------:|
| keff                    | 1.3194348 | 1.3194342 |   -.00004 | # Passed
| Total power neutro [MW] |   937.000 |       937 |         0 | # Passed
| Total power fluid  [MW] |   937.003 |       937 |   -.00032 | # Passed
| Total mass flow  [kg/s] | 30.54934250 |      31.0 |      1.45 | # Passed
| Outlet temperature  [K] | 1929.9829 |      1972 |      2.13 | # Passed

All test passed


Time = 01:37:10

Memory = .199 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## reactorCases/3D_SmallESFR

Run tutorial 3D_SmallESFR ...

Done running tutorial 3D_SmallESFR ...

Steady state has converged 

keff test with 0.001 relative error
Perfect match:
|       | Simulated | Expected |
|:------|:---------:|:--------:|
| keff  | 0.936873  | 0.936827 |

Time = 00:13:43

Memory = .231 Gb (Passed, expected: 1.0 Gb)

--------------------------------------------------------------------------------

## reactorCases/Godiva_SN

Run tutorial Godiva_SN ...

Done running tutorial Godiva_SN ...

Godiva_SN has converged 

keff with 0.001 relative error
Perfect match:
|      | Simulated | Expected |
|:-----|:---------:|:--------:|
| keff | 0.980106 | 0.980106 |

Time = 01:30:56

Memory = 1.322 Gb (Passed, expected: 1.5 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/beamBending

```
Run verification case beamBending ...

x = 0.8, bending stress error norm = 0.14%, shear stress error norm = 0.072%
x = 2.4, bending stress error norm = 0.13%, shear stress error norm = 0.058%
x = 3.8, bending stress error norm = 0.04%, shear stress error norm = 0.21%
Test passed...

beamBending solver run completed

```
beamBending PASSED


Time = 00:01:07

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/contact/forceConservation

```
Run verification case forceConservation ...

top:	[    0.   -1118.03     0.  ]
bottom:	[ 5.52711e-05  1.11802e+03 -1.65321e-26]
contact1:	[-1.83285e-03 -1.11802e+03 -1.53997e-26]
contact2:	[-1.44255e-04  1.11802e+03  6.00474e-22]
Test Successful

forceConservation solver run completed

```
forceConservation PASSED


Time = 00:00:04

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/contact/hertzContact

```
Run verification case hertzContact ...

Test Succeeded

hertzContact solver run completed

```
hertzContact PASSED


Time = 00:00:08

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/flangeTorsion

```
Run verification case flangeTorsion ...

Axial line, r = 4.625 cm

| z (cm) | u_r (um) | u_r exact (um) | u_theta (um) | u_theta exact (um) |
|:-:|:-:|:-:|:-:|:-:|
| 1.0 | 46.255 | 46.250 | 2.079 | 2.075 |
| 3.0 | 46.256 | 46.250 | 6.236 | 6.224 |
| 5.0 | 46.256 | 46.250 | 10.393 | 10.373 |
| 7.0 | 46.257 | 46.250 | 14.550 | 14.522 |
| 9.0 | 46.259 | 46.250 | 18.707 | 18.672 |
| 11.0 | 46.260 | 46.250 | 22.864 | 22.821 |
| 13.0 | 46.262 | 46.250 | 27.021 | 26.970 |
| 15.0 | 46.264 | 46.250 | 31.178 | 31.119 |

| Line | Quantity | Max error / scale | Status |
|:--|:--|:-:|:-:|
| radial | u_r | 1.04e-04 | Passed |
| radial | u_theta | 8.77e-04 | Passed |
| radial | u_z | 2.00e-05 | Passed |
| radial | sigma_thetaz | 2.04e-03 | Passed |
| radial | other stresses | 5.09e-04 | Passed |
| axial | u_r | 2.85e-04 | Passed |
| axial | u_theta | 1.18e-03 | Passed |
| axial | u_z | 2.00e-05 | Passed |
| axial | sigma_thetaz | 2.18e-03 | Passed |
| axial | other stresses | 3.35e-04 | Passed |

flangeTorsion solver run completed

```
flangeTorsion PASSED


Time = 00:00:07

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/multiMaterial/biMaterialBlock1

```
Run verification case biMaterialBlock1 ...

sigma_xx, maximum relative error: 0 %
sigma_yy, maximum relative error: 0.0001 %
Test passed

biMaterialBlock1 solver run completed

```
biMaterialBlock1 PASSED


Time = 00:00:03

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/multiMaterial/biMaterialBlock2

```
Run verification case biMaterialBlock2 ...

sigma_xx, maximum relative error: -5.45462e-08 %
sigma_xy, maximum relative error: -0 %
sigma_yy, maximum relative error: -2.90492e-08 %
Test passed

biMaterialBlock2 solver run completed

```
biMaterialBlock2 PASSED


Time = 00:00:02

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/multiMaterial/biMaterialCylinder1

```
Run verification case biMaterialCylinder1 ...

Radial stress, maximum relative error: 0.0434598 %
Hoop stress, maximum relative error: 0.0659214 %
Test passed

biMaterialCylinder1 solver run completed

```
biMaterialCylinder1 PASSED


Time = 00:00:23

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/multiMaterial/biMaterialCylinder2

```
Run verification case biMaterialCylinder2 ...

Shear stress, maximum relative error: 0.161681 %
Displacement, maximum relative error: 0.0649244 %
Test passed

biMaterialCylinder2 solver run completed

```
biMaterialCylinder2 PASSED


Time = 00:00:12

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/multiMaterial/biMaterialSkewBlock1

```
Run verification case biMaterialSkewBlock1 ...

sigma_xx, maximum relative error: 0.0002 %
sigma_yy, maximum relative error: 0.0003 %
Test passed

biMaterialSkewBlock1 solver run completed

```
biMaterialSkewBlock1 PASSED


Time = 00:00:03

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/multiMaterial/biMaterialSkewBlock2

```
Run verification case biMaterialSkewBlock2 ...

sigma_xx, maximum relative error: -5.90572e-07 %
sigma_xy, maximum relative error: -0 %
sigma_yy, maximum relative error: -6.45964e-07 %
Test passed

biMaterialSkewBlock2 solver run completed

```
biMaterialSkewBlock2 PASSED


Time = 00:00:03

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/plateHole

```
Run verification case plateHole ...

Testing smallStrain with rhieChow
Analytical Kc, 2.662
Kc predicted by OFFBEAT, 2.684
Maximum relative error: 0.816757 %
Test passed

Testing largeStrainTotLag with rhieChow
Analytical Kc, 2.662
Kc predicted by OFFBEAT, 2.684
Maximum relative error: 0.816428 %
Test passed

Testing smallStrain with multiMaterial
Analytical Kc, 2.662
Kc predicted by OFFBEAT, 2.660
Maximum relative error: 0.0737543 %
Test passed

Testing largeStrainTotLag with multiMaterial
Analytical Kc, 2.662
Kc predicted by OFFBEAT, 2.660
Maximum relative error: 0.0744118 %
Test passed

plateHole solver run completed

```
plateHole PASSED


Time = 00:00:09

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/burnupFBR

```
Run verification case burnupFBR ...

burnupFBR solver run completed

```
burnupFBR FAILED


Time = 00:00:07

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/laserHeating

```
Run verification case laserHeating ...

laserHeating solver run completed

```
laserHeating FAILED


Time = 00:00:03

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/testBetaFraction

```
Run verification case testBetaFraction ...

Eq. beta fraction at 1150 K (computed): 0.401681
Eq. beta fraction at 1150 K (expected): 0.401681
Relative error: 0.000000
Test passed
testBetaFraction solver run completed

```
testBetaFraction PASSED


Time = 00:00:11

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/testUserParameters

```
Run verification case testUserParameters ...

Perturb. behav. models 1.25 : 1064.89 K
Expected result perturb. 1.25: 1040.01 K
Relative error: 0.02392284689570303
Test failed
testUserParameters solver run completed

```
testUserParameters FAILED


Time = 00:00:12

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/gapVolume

```
Run verification case gapVolume ...

Gap volume: 3.44425e-08
Top plenum volume: 7.30468e-08
Bottom plenum volume: 3.65234e-08
Total volume: 1.44013e-07
Expected volume: 1.44042E-07
Relative error: -0.020133%
Snapshot vs last known-good: computed=1.44013e-07 reference=1.44013E-07 relError=0%
vs analytical: computed=1.44013e-07 reference=1.44042E-07 relError=-0.020133%
gapVolume solver run completed

```
gapVolume PASSED


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/gapVolume1D

--------------------------------------------------------------------------------

## offbeat/Verification/gapVolumeHeatedFuel

```
Run verification case gapVolumeHeatedFuel ...

Gap volume: 3.03234e-08
Top plenum volume: 7.19627e-08
Bottom plenum volume: 3.54392e-08
Total volume: 1.37725e-07
Expected volume: 1.37734E-07
Relative error: -0.00653433%
Snapshot vs last known-good: computed=1.37725e-07 reference=1.37725E-07 relError=0%
vs analytical: computed=1.37725e-07 reference=1.37734E-07 relError=-0.00653433%
gapVolumeHeatedFuel solver run completed

```
gapVolumeHeatedFuel PASSED


Time = 00:00:13

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/gapVolumeHeatedFuel

```
Run verification case gapVolumeHeatedFuel ...

Gap volume: 3.03234e-08
Top plenum volume: 7.19627e-08
Bottom plenum volume: 3.54392e-08
Total volume: 1.37725e-07
Expected volume: 1.37734E-07
Relative error: -0.00653433%
Snapshot vs last known-good: computed=1.37725e-07 reference=1.37725E-07 relError=0%
vs analytical: computed=1.37725e-07 reference=1.37734E-07 relError=-0.00653433%
gapVolumeHeatedFuel solver run completed

```
gapVolumeHeatedFuel PASSED


Time = 00:00:13

Memory = 0 Gb (Passed, expected: 0.2 Gb)1D

```
Run verification case gapVolumeHeatedFuel1D ...

Gap volume: 3.02694e-08
Top plenum volume: 7.31254e-08
Bottom plenum volume: 3.45553e-08
Total volume: 1.3795e-07
Expected volume: 1.37734E-07
Relative error: 0.156824%
Snapshot vs last known-good: computed=1.3795e-07 reference=1.3795E-07 relError=0%
vs analytical: computed=1.3795e-07 reference=1.37734E-07 relError=0.156824%
gapVolumeHeatedFuel1D solver run completed

```
gapVolumeHeatedFuel1D PASSED


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/heatConservation

```
Run verification case heatConservation ...

Heat going out from fuelOuter patch: 300.008 W
Heat arriving at cladInner patch: 300.002 W
Expected total heat produced: 300.0 W
Relative error for fuelOuter: 0.00266667%
Relative error for cladInner: 0.000666667%
fuelOuter snapshot vs last known-good: computed=300.008 reference=300.008 relError=0%
cladInner snapshot vs last known-good: computed=300.002 reference=300.002 relError=0%
fuelOuter vs expected: computed=300.008 reference=300.0 relError=0.00266667%
cladInner vs expected: computed=300.002 reference=300.0 relError=0.000666667%
heatConservation solver run completed

```
heatConservation PASSED


Time = 00:00:37

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/gapVolume1Dsphere

```
Run verification case gapVolume1Dsphere ...

Gap volume: 1.53459e-15
Expected value: 1.53567795228473e-15
Buffer gas volume: 4.48368e-15
Expected value: 4.48687243866232e-15
CO production in kg: 5.1225e-16
Expected value: 5.12614572876632e-16
Gap pressure: 32997
Expected value: 32993.799923485
Relative error for gap volume: -0.0708451%
Relative error for Buffer gas volume: -0.0711506%
Relative error for CO production: -0.0711203%
Relative error for gap pressure: 0.00969902%
Gap volume snapshot: computed=1.53459e-15 reference=1.53459E-15 relError=0%
Buffer gas volume snapshot: computed=4.48368e-15 reference=4.48368E-15 relError=0%
CO production snapshot: computed=5.1225e-16 reference=5.1225E-16 relError=0%
Gap pressure snapshot: computed=32997 reference=32997 relError=0%
Gap volume vs analytical: computed=1.53459e-15 reference=1.53567795228473e-15 relError=-0.0708451%
Buffer gas volume vs analytical: computed=4.48368e-15 reference=4.48687243866232e-15 relError=-0.0711506%
CO production vs analytical: computed=5.1225e-16 reference=5.12614572876632e-16 relError=-0.0711203%
Gap pressure vs analytical: computed=32997 reference=32993.799923485 relError=0.00969902%
gapVolume1Dsphere solver run completed

```
gapVolume1Dsphere PASSED


Time = 00:00:03

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/hollowsphere_1D

```
Run verification case hollowsphere_1D ...

Inner hoop stress: -3.0836e+08
Expected value: -313.157895e6
Inner radial stress: -1e+08
Expected value: -100e6
Inner hoop strain: -0.0185852
Expected value: -0.018921
Inner radial strain: 0.00850157
Expected value: 0.008789
Inner displacement: -3.7852e-06
Expected value: -3.784211e-6
outer hoop stress: -2.64175e+08
Expected value: -263.157895e6
outer radial stress: -2e+08
Expected value: -200.000000e6
outer hoop strain: -0.0124922
Expected value: -0.012421
outer radial strain: -0.00414951
Expected value: -0.004211
outer displacement: -3.72682e-06
Expected value: -3.726316e-6
Relative error for inner hoop stress: -1.5321%
Relative error for inner radial stress: 0%
Relative error for inner hoop strain: -1.77475%
Relative error for inner radial strain: -3.27034%
Relative error for inner displacement: 0.0261349%
Relative error for outer hoop stress: 0.3865%
Relative error for outer radial stress: 0%
Relative error for outer hoop strain: 0.573223%
Relative error for outer radial strain: -1.46022%
Relative error for outer displacement: 0.0135254%
Inner hoop stress snapshot: computed=-3.0836e+08 reference=-3.0836e+08 relError=0%
Inner radial stress snapshot: computed=-1e+08 reference=-1e+08 relError=0%
Inner hoop strain snapshot: computed=-0.0185852 reference=-0.0185852 relError=0%
Inner radial strain snapshot: computed=0.00850157 reference=0.00850157 relError=0%
Inner displacement snapshot: computed=-3.7852e-06 reference=-3.7852e-06 relError=0%
Outer hoop stress snapshot: computed=-2.64175e+08 reference=-2.64175e+08 relError=0%
Outer radial stress snapshot: computed=-2e+08 reference=-2e+08 relError=0%
Outer hoop strain snapshot: computed=-0.0124922 reference=-0.0124922 relError=0%
Outer radial strain snapshot: computed=-0.00414951 reference=-0.00414951 relError=0%
Outer displacement snapshot: computed=-3.72682e-06 reference=-3.72682e-06 relError=0%
Inner hoop stress vs analytical: computed=-3.0836e+08 reference=-313.157895e6 relError=-1.5321%
Inner radial stress vs analytical: computed=-1e+08 reference=-100e6 relError=0%
Inner hoop strain vs analytical: computed=-0.0185852 reference=-0.018921 relError=-1.77475%
Inner radial strain vs analytical: computed=0.00850157 reference=0.008789 relError=-3.27034%
Inner displacement vs analytical: computed=-3.7852e-06 reference=-3.784211e-6 relError=0.0261349%
Outer hoop stress vs analytical: computed=-2.64175e+08 reference=-263.157895e6 relError=0.3865%
Outer radial stress vs analytical: computed=-2e+08 reference=-200.000000e6 relError=0%
Outer hoop strain vs analytical: computed=-0.0124922 reference=-0.012421 relError=0.573223%
Outer radial strain vs analytical: computed=-0.00414951 reference=-0.004211 relError=-1.46022%
Outer displacement vs analytical: computed=-3.72682e-06 reference=-3.726316e-6 relError=0.0135254%
hollowsphere_1D solver run completed

```
hollowsphere_1D PASSED


Time = 00:00:03

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/sphere_1D

```
Run verification case sphere_1D ...

outer radial stress: -1e+08
Expected value: -100e6
outer displacement: -7.99985e-07
Expected value: -0.8e-6
center temperature: 458.835
Expected value: 459.66666667
Relative error for outer radial stress: 0%
Relative error for outer displacement: -0.001875%
Relative error for center temperature: -0.180928%
Outer radial stress snapshot: computed=-1e+08 reference=-1e+08 relError=0%
Outer displacement snapshot: computed=-7.99985e-07 reference=-7.99985e-07 relError=0%
Center temperature snapshot: computed=458.835 reference=458.835 relError=0%
Outer radial stress vs analytical: computed=-1e+08 reference=-100e6 relError=0%
Outer displacement vs analytical: computed=-7.99985e-07 reference=-0.8e-6 relError=-0.001875%
Center temperature vs analytical: computed=458.835 reference=459.66666667 relError=-0.180928%
sphere_1D solver run completed

```
sphere_1D PASSED


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/sphere_vhgr

```
Run verification case sphere_vhgr ...

center temperature: 458.835
Expected value: 459.66666667
Relative error for center temperature: -0.180928%
Center temperature snapshot: computed=458.835 reference=458.835 relError=0%
Center temperature vs analytical: computed=458.835 reference=459.66666667 relError=-0.180928%
sphere_vhgr solver run completed

```
sphere_vhgr PASSED


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testBuffer_E_nu

```
Run verification case testBuffer_E_nu ...

Young's modulus under 673.15K: 2.79008e+10
Expected value: 2.786129388e+10
Young's modulus under 1673.15K: 3.17756e+10
Expected value: 3.181511988e+10
Relative error for Young's modulus under 673.15K: 0.141796%
Relative error for Young's modulus under 1673.15K: -0.124217%
E@673.15K snapshot: computed=2.79008e+10 reference=2.79008e+10 relError=0%
E@1673.15K snapshot: computed=3.17756e+10 reference=3.17756e+10 relError=0%
E@673.15K vs analytical: computed=2.79008e+10 reference=2.786129388e+10 relError=0.141796%
E@1673.15K vs analytical: computed=3.17756e+10 reference=3.181511988e+10 relError=-0.124217%
testBuffer_E_nu solver run completed

```
testBuffer_E_nu PASSED


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testBuffer_alpha

```
Run verification case testBuffer_alpha ...

Displacement: 7.9557e-06
Expected value: 7.95535714285714E-06
Relative error for Displacement: 0.00430976%
Displacement snapshot: computed=7.9557e-06 reference=7.9557e-06 relError=0%
Displacement vs analytical: computed=7.9557e-06 reference=7.95535714285714E-06 relError=0.00430976%
testBuffer_alpha solver run completed

```
testBuffer_alpha PASSED


Time = 00:00:15

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testBuffer_creep

```
Run verification case testBuffer_creep ...

Creep strain: 0.203875
Expected value: 0.2039630281875
Relative error for creep strain: -0.0431589%
Creep strain snapshot: computed=0.203875 reference=0.203875 relError=0%
Creep strain vs analytical: computed=0.203875 reference=0.2039630281875 relError=-0.0431589%
testBuffer_creep solver run completed

```
testBuffer_creep PASSED


Time = 00:03:15

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testBuffer_k

```
Run verification case testBuffer_k ...

Thermal conductivity of density 900 kg/m³: 0.464684
Expected value: 0.464684014869888
Relative error for thermal conductivity of density 900 kg/m³: -3.2e-06%
k snapshot: computed=0.464684 reference=0.464684 relError=0%
k vs analytical: computed=0.464684 reference=0.464684014869888 relError=-3.2e-06%
testBuffer_k solver run completed

```
testBuffer_k PASSED


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testBuffer_swelling

```
Run verification case testBuffer_swelling ...

Swelling strain at 623.15K: -0.154466
Expected value: -0.155198206124898
Swelling strain at 1623.15K: -0.191749
Expected value: -0.193952890624666
Relative error for swelling strain at  623.15K: -0.471788%
Relative error for swelling strain at  1623.15K: -1.1363%
epsilon@623.15K snapshot: computed=-0.154466 reference=-0.154466 relError=0%
epsilon@1623.15K snapshot: computed=-0.191749 reference=-0.191749 relError=0%
epsilon@623.15K vs analytical: computed=-0.154466 reference=-0.155198206124898 relError=-0.471788%
epsilon@1623.15K vs analytical: computed=-0.191749 reference=-0.193952890624666 relError=-1.1363%
testBuffer_swelling solver run completed

```
testBuffer_swelling PASSED


Time = 00:00:04

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testPyC_E_nu

```
Run verification case testPyC_E_nu ...

Young's modulus under 673.15K: 3.31534e+10
Expected value: 33.106404334122e9
Young's modulus under 1673.15K: 3.77576e+10
Expected value: 37.804569566022e9
Relative error for Young's modulus under 673.15K: 0.141953%
Relative error for Young's modulus under 1673.15K: -0.124243%
E@673.15K snapshot: computed=3.31534e+10 reference=3.31534e+10 relError=0%
E@1673.15K snapshot: computed=3.77576e+10 reference=3.77576e+10 relError=0%
E@673.15K vs analytical: computed=3.31534e+10 reference=33.106404334122e9 relError=0.141953%
E@1673.15K vs analytical: computed=3.77576e+10 reference=37.804569566022e9 relError=-0.124243%
testPyC_E_nu solver run completed

```
testPyC_E_nu PASSED


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testPyC_alpha

```
Run verification case testPyC_alpha ...

Displacement x: 9.24034e-06
Expected value: 9.2403E-06
Displacement y: 7.55321e-06
Expected value: 7.5532E-06
Relative error for Displacement x: 0.000432886%
Relative error for Displacement y: 0.000132394%
Dx snapshot: computed=9.24034e-06 reference=9.24034e-06 relError=0%
Dy snapshot: computed=7.55321e-06 reference=7.55321e-06 relError=0%
Dx vs analytical: computed=9.24034e-06 reference=9.2403E-06 relError=0.000432886%
Dy vs analytical: computed=7.55321e-06 reference=7.5532E-06 relError=0.000132394%
testPyC_alpha solver run completed

```
testPyC_alpha PASSED


Time = 00:00:05

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testPyC_alpha

```
Run verification case testPyC_alpha ...

Displacement x: 9.24034e-06
Expected value: 9.2403E-06
Displacement y: 7.55321e-06
Expected value: 7.5532E-06
Relative error for Displacement x: 0.000432886%
Relative error for Displacement y: 0.000132394%
Dx snapshot: computed=9.24034e-06 reference=9.24034e-06 relError=0%
Dy snapshot: computed=7.55321e-06 reference=7.55321e-06 relError=0%
Dx vs analytical: computed=9.24034e-06 reference=9.2403E-06 relError=0.000432886%
Dy vs analytical: computed=7.55321e-06 reference=7.5532E-06 relError=0.000132394%
testPyC_alpha solver run completed

```
testPyC_alpha PASSED


Time = 00:00:05

Memory = 0 Gb (Passed, expected: 0.2 Gb)_spherical

```
Run verification case testPyC_alpha_spherical ...

Displacement x: 6.50366e-07
Expected value: 6.50359458925978E-07
Relative error for Displacement x: 0.00100576%
Dx snapshot: computed=6.50366e-07 reference=6.50366e-07 relError=0%
Dx vs analytical: computed=6.50366e-07 reference=6.50359458925978E-07 relError=0.00100576%
testPyC_alpha_spherical solver run completed

```
testPyC_alpha_spherical PASSED


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testPyC_creep

```
Run verification case testPyC_creep ...

Creep strain: -5.96801e-05
Expected value: -5.9683304085564E-05
Relative error for creep strain: -0.00536848%
Creep strain snapshot: computed=-5.96801e-05 reference=-5.96801e-05 relError=0%
Creep strain vs analytical: computed=-5.96801e-05 reference=-5.9683304085564E-05 relError=-0.00536848%
testPyC_creep solver run completed

```
testPyC_creep PASSED


Time = 00:00:04

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testPyC_swelling

```
Run verification case testPyC_swelling ...

Radial swelling strain at 0.1e25 n/m2: -0.0011411
Expected value: -0.00109624
Hoop swelling strain at 0.1e25 n/m2: -0.00271224
Expected value: -0.00258954
Radial swelling strain at 3.9e25 n/m2: 0.032943
Expected value: 0.0328573
Hoop swelling strain at 3.9e25 n/m2: -0.0642501
Expected value: -0.0642869
Relative error for radial swelling strain at 0.1e25 n/m2: 4.09217%
Relative error for hoop swelling strain at 0.1e25 n/m2: 4.73829%
Relative error for radial swelling strain at 3.9e25 n/m2: 0.260825%
Relative error for hoop swelling strain at 3.9e25 n/m2: -0.0572434%
epsilon_r@0.1e25 snapshot: computed=-0.0011411 reference=-0.0011411 relError=0%
epsilon_t@0.1e25 snapshot: computed=-0.00271224 reference=-0.00271224 relError=0%
epsilon_r@3.9e25 snapshot: computed=0.032943 reference=0.032943 relError=0%
epsilon_t@3.9e25 snapshot: computed=-0.0642501 reference=-0.0642501 relError=0%
epsilon_r@0.1e25 vs analytical: computed=-0.0011411 reference=-0.00109624 relError=4.09217%
epsilon_t@0.1e25 vs analytical: computed=-0.00271224 reference=-0.00258954 relError=4.73829%
epsilon_r@3.9e25 vs analytical: computed=0.032943 reference=0.0328573 relError=0.260825%
epsilon_t@3.9e25 vs analytical: computed=-0.0642501 reference=-0.0642869 relError=-0.0572434%
testPyC_swelling solver run completed

```
testPyC_swelling PASSED


Time = 00:00:14

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testSiC_creep

```
Run verification case testSiC_creep ...

Creep strain: 0.000999997
Expected value: 0.001
Relative error for creep strain: -0.0003%
Creep strain snapshot: computed=0.000999997 reference=0.000999997 relError=0%
Creep strain vs analytical: computed=0.000999997 reference=0.001 relError=-0.0003%
testSiC_creep solver run completed

```
testSiC_creep PASSED


Time = 00:00:04

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testSiC_k_Cp_E_alpha

```
Run verification case testSiC_k_Cp_E_alpha ...

Thermal conductivity under 673.15K: 28.3167
Expected value: 28.5691153531902
Thermal conductivity under 1673.15K: 12.7816
Expected value: 12.6894181633446
Young's modulus under 673.15K: 4.05905e+11
Expected value: 406.27868852459e9
Young's modulus under 1673.15K: 2.77043e+11
Expected value: 271.766233766234e9
Specific heat under 673.15K: 1076.22
Expected value: 1073.14688043929
Specific heat under 1673.15K: 1321.65
Expected value: 1323.47047948226
Thermal strain under 673.15K: 0.00172052
Expected value: 0.00168416978242641
Thermal strain under 1673.15K: 0.00680347
Expected value: 0.006875
Relative error for Thermal conductivity under 673.15K: -0.883525%
Relative error for Thermal conductivity under 1673.15K: 0.726447%
Relative error for Young's modulus under 673.15K: -0.0919784%
Relative error for Young's modulus under 1673.15K: 1.94166%
Relative error for Specific heat under 673.15K: 0.286365%
Relative error for Specific heat under 1673.15K: -0.137553%
Relative error for Thermal strain under 673.15K: 2.15835%
Relative error for Thermal strain under 1673.15K: -1.04044%
k@673.15K snapshot: computed=28.3167 reference=28.3167 relError=0%
k@1673.15K snapshot: computed=12.7816 reference=12.7816 relError=0%
E@673.15K snapshot: computed=4.05905e+11 reference=4.05905e+11 relError=0%
E@1673.15K snapshot: computed=2.77043e+11 reference=2.77043e+11 relError=0%
Cp@673.15K snapshot: computed=1076.22 reference=1076.22 relError=0%
Cp@1673.15K snapshot: computed=1321.65 reference=1321.65 relError=0%
Th@673.15K snapshot: computed=0.00172052 reference=0.00172052 relError=0%
Th@1673.15K snapshot: computed=0.00680347 reference=0.00680347 relError=0%
k@673.15K vs analytical: computed=28.3167 reference=28.5691153531902 relError=-0.883525%
k@1673.15K vs analytical: computed=12.7816 reference=12.6894181633446 relError=0.726447%
E@673.15K vs analytical: computed=4.05905e+11 reference=406.27868852459e9 relError=-0.0919784%
E@1673.15K vs analytical: computed=2.77043e+11 reference=271.766233766234e9 relError=1.94166%
Cp@673.15K vs analytical: computed=1076.22 reference=1073.14688043929 relError=0.286365%
Cp@1673.15K vs analytical: computed=1321.65 reference=1323.47047948226 relError=-0.137553%
Th@673.15K vs analytical: computed=0.00172052 reference=0.00168416978242641 relError=2.15835%
Th@1673.15K vs analytical: computed=0.00680347 reference=0.006875 relError=-1.04044%
testSiC_k_Cp_E_alpha solver run completed

```
testSiC_k_Cp_E_alpha PASSED


Time = 00:00:02

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/trisoModulesTest/testSwellingMatpro

```
Run verification case testSwellingMatpro ...

Swelling strain: 0.00319583
Expected value: 0.00319785483012979
Relative error for swelling strain: -0.0633184%
Swelling strain snapshot: computed=0.00319583 reference=0.00319583 relError=0%
Swelling strain vs analytical: computed=0.00319583 reference=0.00319785483012979 relError=-0.0633184%
testSwellingMatpro solver run completed

```
testSwellingMatpro PASSED


Time = 00:00:02

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/NaCoolantChannelModel/vsAnalytical

```
Run verification case vsAnalytical ...

RMSE (OFFBEAT vs Analytical) = 0.261760 K
Test passed
vsAnalytical solver run completed

```
vsAnalytical PASSED


Time = 00:00:26

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/NaCoolantChannelModel/vsTRACE

```
Run verification case vsTRACE ...

RMSE (OFFBEAT vs TRACE) - Wall Temperature = 0.943721 K
Test passed
vsTRACE solver run completed

```
vsTRACE PASSED


Time = 00:00:04

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/actinidesRedistribution

```
Run verification case actinidesRedistribution ...

RMSE Pu Distribution @ 100 h : 5.396378e-03 %
RMSE Am Distribution @ 100 h : 3.218805e-03 %
Test passed
actinidesRedistribution solver run completed

```
actinidesRedistribution PASSED


Time = 00:00:22

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/waterCoolantChannel/Case_ABWR

```
Run verification case Case_ABWR ...

Maximum difference OFFBEAT vs TRACE: 4.684722 K
Test passed
Case_ABWR solver run completed

```
Case_ABWR PASSED


Time = 00:05:18

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/waterCoolantChannel/Case_AP1000

```
Run verification case Case_AP1000 ...

Maximum difference OFFBEAT vs TRACE: 3.985280 K
Test passed
Case_AP1000 solver run completed

```
Case_AP1000 PASSED


Time = 00:00:16

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/waterCoolantChannel/Case_BWR4

```
Run verification case Case_BWR4 ...

Maximum difference OFFBEAT vs TRACE: 1.979671 K
Test passed
Case_BWR4 solver run completed

```
Case_BWR4 PASSED


Time = 00:01:53

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/waterCoolantChannel/Case_VVER440

```
Run verification case Case_VVER440 ...

Maximum difference OFFBEAT vs TRACE: 2.604553 K
Test passed
Case_VVER440 solver run completed

```
Case_VVER440 PASSED


Time = 00:00:12

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/thickCylinderExpansion

```
Run verification case thickCylinderExpansion ...

Maximum relative error on inner radius stress wrt analytical solution:
Small strain solver, RhieChow: 1.103987 %
Small strain solver, multiMaterial: 1.024173 %
Large strain UpdLag solver, RhieChow: 17.897673 %
Large strain UpdLag solver, multiMaterial: 1.456558 %
SmallStrain/RhieChow snapshot: computed=1.103987% baseline=1.103987% diff=0pp
SmallStrain/multiMaterial snapshot: computed=1.024173% baseline=1.024173% diff=0pp
LargeStrain/RhieChow snapshot: computed=17.897673% baseline=17.897673% diff=0pp
LargeStrain/multiMaterial snapshot: computed=1.456558% baseline=1.456558% diff=0pp
SmallStrain/RhieChow ceiling: computed=1.103987% ceiling=3%
SmallStrain/multiMaterial ceiling: computed=1.024173% ceiling=3%
LargeStrain/RhieChow ceiling: computed=17.897673% ceiling=25%
LargeStrain/multiMaterial ceiling: computed=1.456558% ceiling=3%
thickCylinderExpansion solver run completed

```
thickCylinderExpansion PASSED


Time = 00:02:30

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/mechanics/volumeConservationLargeStrain

```
Run verification case volumeConservationLargeStrain ...

Relative error on volume conservation:
Small strain solver : -24.4529 %
Large strain UpdLag solver : 0.270131 %
Small strain snapshot: computed=-24.4529% baseline=-24.4529% diff=0pp
Large strain UpdLag snapshot: computed=0.270131% baseline=0.270131% diff=0pp
Small strain ceiling: computed=-24.4529% ceiling=30%
Large strain UpdLag ceiling: computed=0.270131% ceiling=1%
volumeConservationLargeStrain solver run completed

```
volumeConservationLargeStrain PASSED


Time = 00:00:51

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/neutronics/cylindricalPellet/testDifferentEnrichments

```
Run verification case testDifferentEnrichments ...

Max Rel diff for enrichment=5 (only enrichment whose value survives the results/maxDiff overwrite bug, see README): 2.7755 %
Max diff (enrichment=5) snapshot: computed=2.7755% baseline=2.7755% diff=0pp
Max diff (enrichment=5) ceiling: computed=2.7755% ceiling=5%
testDifferentEnrichments solver run completed

```
testDifferentEnrichments PASSED


Time = 00:00:06

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/neutronics/cylindricalPellet/testDifferentRadii

```
Run verification case testDifferentRadii ...

Max Rel diff for radius=10 (only radius whose value survives the results/maxDiff overwrite bug, see README): 3.4954 %
Max diff (radius=10) snapshot: computed=3.4954% baseline=3.4954% diff=0pp
Max diff (radius=10) ceiling: computed=3.4954% ceiling=5%
testDifferentRadii solver run completed

```
testDifferentRadii PASSED


Time = 00:00:16

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/neutronics/hollowPellet/testDifferentEnrichments

```
Run verification case testDifferentEnrichments ...

Max Rel diff for enrichment=5 (only enrichment whose value survives the results/maxDiff overwrite bug, see README): 2.7755 %
Max diff (enrichment=5) snapshot: computed=2.7755% baseline=2.7755% diff=0pp
Max diff (enrichment=5) ceiling: computed=2.7755% ceiling=5%
testDifferentEnrichments solver run completed

```
testDifferentEnrichments PASSED


Time = 00:00:08

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/neutronics/hollowPellet/testDifferentRadii

```
Run verification case testDifferentRadii ...

Max Rel diff for radius=10 (only radius whose value survives the results/maxDiff overwrite bug, see README): 3.0806 %
Max diff (radius=10) snapshot: computed=3.0806% baseline=3.0806% diff=0pp
Max diff (radius=10) ceiling: computed=3.0806% ceiling=5%
testDifferentRadii solver run completed

```
testDifferentRadii PASSED


Time = 00:00:14

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/porosity

```
Run verification case porosity ...

Percentage root-mean-square deviation:
	PRD wrt analytical - bounded Case (t=180s): 0.064061 %
	PRD wrt analytical - bounded Case (t=360s): 0.159954 %
	PRD wrt analytical - unbounded Case (t=180s): 0.064061 %
	PRD wrt analytical - unbounded Case (t=360s): 0.159954 %
bounded t=180s snapshot: computed=0.064061% baseline=0.064061% diff=0pp
bounded t=360s snapshot: computed=0.159954% baseline=0.159954% diff=0pp
unbounded t=180s snapshot: computed=0.064061% baseline=0.064061% diff=0pp
unbounded t=360s snapshot: computed=0.159954% baseline=0.159954% diff=0pp
bounded t=180s ceiling: computed=0.064061% ceiling=1%
bounded t=360s ceiling: computed=0.159954% ceiling=1%
unbounded t=180s ceiling: computed=0.064061% ceiling=1%
unbounded t=360s ceiling: computed=0.159954% ceiling=1%
porosity solver run completed

```
porosity PASSED


Time = 00:01:19

Memory = 0 Gb (Passed, expected: 0.2 Gb)

--------------------------------------------------------------------------------

## offbeat/Verification/porosity

```
Run verification case porosity ...

Percentage root-mean-square deviation:
	PRD wrt analytical - bounded Case (t=180s): 0.064061 %
	PRD wrt analytical - bounded Case (t=360s): 0.159954 %
	PRD wrt analytical - unbounded Case (t=180s): 0.064061 %
	PRD wrt analytical - unbounded Case (t=360s): 0.159954 %
bounded t=180s snapshot: computed=0.064061% baseline=0.064061% diff=0pp
bounded t=360s snapshot: computed=0.159954% baseline=0.159954% diff=0pp
unbounded t=180s snapshot: computed=0.064061% baseline=0.064061% diff=0pp
unbounded t=360s snapshot: computed=0.159954% baseline=0.159954% diff=0pp
bounded t=180s ceiling: computed=0.064061% ceiling=1%
bounded t=360s ceiling: computed=0.159954% ceiling=1%
unbounded t=180s ceiling: computed=0.064061% ceiling=1%
unbounded t=360s ceiling: computed=0.159954% ceiling=1%
porosity solver run completed

```
porosity PASSED


Time = 00:01:19

Memory = 0 Gb (Passed, expected: 0.2 Gb)DynamicMesh

```
Run verification case porosityDynamicMesh ...

The update mesh capabilities of porosityTransportDynMeshSolver are not yet available for OpenFOAM ESI version.
```
porosityDynamicMesh SKIPPED (dynamic-mesh porosity update not implemented on this OpenFOAM flavor)


Time = 00:00:01

Memory = 0 Gb (Passed, expected: 0.2 Gb)
