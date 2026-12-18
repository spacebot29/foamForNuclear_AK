# Regression cases of the neutronics module

One line per case: what it runs that the other cases do not. The edits are in
`<case>/setup`, the expected end of the negative cases in `<case>/expect`.
Quick set: `quickCases`; long set: `longCases`.

| case | purpose |
|:-----|:--------|
| extSourceDNP | Fixed-source diffusion (2D_externalSourceDiffusion) with cross sections parametrized in TFuel (two states) and delayed neutrons. |
| extSourceImplicit | 2D_externalSourceDiffusion with the implicit predictor of the fluxes. |
| extSourceModulated | 2D_externalSourceDiffusion with a tabulated modulation of the external source. |
| fftfBlock | 2D_FFTF point-kinetics transient with its feedback written as a reactivityFeedback block. |
| fftfDiff | 2D_FFTF in diffusion: 24-group eigenvalue calculation coupled with the thermal-hydraulics. |
| fftfDiffCN | fftfDiff with the Crank-Nicolson time scheme (coefficient 0.9). |
| fftfGEM | 2D_FFTF transient with the gas expansion module level in the sloped intervals of its reactivity map. |
| fftfGEMRestart | fftfGEM with the transient restarted from a written time: the GEM reference flow read back. |
| fftfSP3restart | 2D_FFTF in SP3 (24 groups): one eigenvalue step, a restart, then three transient steps. |
| godivaSN2D | SN with the Godiva_SN data (23 groups, P3) on a 2-D box mesh empty in z (folded octants). |
| godivaSN2Dy | godivaSN2D on a mesh empty in y. |
| godivaSN2DyRestart | godivaSN2Dy restarted with the angular-flux files of all 8 octants present. |
| godivaSNbox | SN eigenvalue with the Godiva_SN data on a 3-D box mesh. |
| godivaSNboxDilRestart | The Godiva box under mesh deformation (a 2 % dilation), restarted from a written time. |
| godivaSNboxReadXS | The Godiva box writing its cross sections, then restarted reading them (isReadXS). |
| godivaSNboxRestart | The Godiva box eigenvalue restarted from a written time. |
| godivaSNboxTrans | SN transient: the Godiva box (P0, low memory, 8 directions), then 5 transient steps converged in each call. |
| kiwiSP3 | 3D_KIWI-B-4E neutronics stage in SP3, serial. |
| msfrAdjoint | 2D_MSFR adjoint eigenvalue calculation with liquid fuel. |
| msfrAdjointSolid | 2D_MSFR adjoint eigenvalue calculation with solid fuel. |
| msfrAdjointTrans | Negative: the run stops (exit status 1) with "adjointDiffusionNeutronics solves the adjoint eigenvalue problem only" |
| msfrAitkenShort | 2D_MSFR liquid-fuel transient (inner residual 1e-10) in which the intra-step Aitken extrapolation acts. |
| msfrPKstage | Point kinetics reading flux files whose boundaries are albedoSP3 (1D_MSR_pointKinetics with albedoSP3 walls). |
| msfrPKtypes | Liquid-fuel point kinetics on the 2D_MSFR meshes, whose fluid and neutronics patches differ in type. |
| msfrSN | 2D_MSFR with SN and liquid fuel, eigenvalue. |
| msfrSNTrans | msfrSN followed by two transient steps (SN with liquid fuel in transient mode). |
| msfrSP3 | 2D_MSFR with SP3 and liquid fuel: eigenvalue and transient. |
| msfrSP3solid | 2D_MSFR with SP3 and solid fuel: eigenvalue and transient. |
| msfrSP3solidAlb2 | msfrSP3solid with albedoSP3 on both moments and both SP3 predictors, 10 transient steps of 1 ms. |
| msfrSP3solidAlb2NP | msfrSP3solidAlb2 without the predictors: the SP3 transient with albedoSP3 on both moments. |
| msfrSP3solidBW | msfrSP3solid with the backward time scheme. |
| msfrSP3solidCN | msfrSP3solid with the Crank-Nicolson time scheme (coefficient 0.9). |
| msfrSP3solidPred | msfrSP3solid with the SP3 predictors, 10 transient steps of 1 ms. |
| msfrSSfallback | 2D_MSFR liquid-fuel steady state with no fluid region found: precursor face flux built from U and alpha. |
| msfrSSpar | 2D_MSFR liquid-fuel eigenvalue stage, then repeated on 4 processors (converged solves, energy frozen; parallelPairs). |
| msrPK2 | 1D_MSR_pointKinetics on 2 processors: liquid-fuel point kinetics in parallel. |
| msrPKalphat | Negative: the run stops (exit status 1) with "into alphat of region neutroRegion. The liquid-fuel precursor diffusivity no longer has a field alphat" |
| msrPKemptyN | Liquid-fuel point kinetics with patches empty in the neutronics region only. |
| msrPKloop | Liquid-fuel point kinetics in a coupling loop of 3 sweeps per step (precursors initialised once). |
| msrPKloopRes | Liquid-fuel point kinetics in a coupling loop whose sweep count is set by the point-kinetics residual. |
| msrPKmixed | Liquid-fuel point kinetics with fluid and neutronics regions decomposed differently. |
| msrPKshift | Liquid-fuel point kinetics on 4 processors with the neutronics cells rotated among the processors. |
| msrPKsrc | Liquid-fuel point kinetics with a transient external source and its modulation. |
| msrPKwallN | Liquid-fuel point kinetics with patches empty in the fluid region only. |
| negativeInputs | Negative tests of the inputs as a table (run.py): each entry must stop with its message. |
| ovlAfter | Overlapping cell zones in nuclearData: the shared cells take the data of the zone listed last (overlap after core). |
| ovlBefore | Overlapping cell zones in nuclearData: the overlap listed before core. |
| parallelPairs | Serial against parallel runs: compares the references of the pairs listed in pairs. |
| pkCoolantZones | Negative: the run stops (exit status 1) with "No version reads coolantFeedbackZones: earlier versions ignored the list without a message and averaged ..." |
| pkCouplingBlock | Point-kinetics coupling tutorials with every feedback term written as a reactivityFeedback block. |
| pkCouplingTerms | Point-kinetics coupling tutorial with non-zero coefficients for the reactivity terms that the tutorials leave at 0. |
| powerTargetOldName | Negative: point-kinetics coupling tutorial with the steady-state mapping of the neutronic power to the field names of earlier versions (powerDensityStructure, powerDensityLiquid); GeN-Foam stops at start-up and names the per-cell fields to map. |
| pkDecayEqual | Negative: the run stops (exit status 1) with "point kinetics needs a positive fission power" |
| pkDrivelineOut | Point kinetics with driveline expansion and a control-rod reactivity map. |
| pkGEMOldKey | Negative: the run stops (exit status 1) with "GEMReferenceFlow of reactorState was written by a version before GEMReferencePhi, in another unit: the sum ..." |
| pkLambda5 | Negative: the run stops (exit status 1) with "lambda has 5 entries and Beta has 6" |
| pkLoopAdaptive | Point kinetics in a coupling loop of 3 calls per step with adaptive time step. |
| pkMeshDef | Negative: the run stops (exit status 1) with "meshDeformation in system/regionsDict moves region neutroRegion with the displacement field disp, but the ..." |
| pkMeshMove | Point-kinetics coupling with the fluid region under mesh deformation. |
| pkPowerFields | Point kinetics scaling a power field of another region (updatePowerFields). |
| pkPowerFieldsList | Point kinetics scaling a list of power fields of the coupled stage. |
| pkPowerFieldsQuoted | pkPowerFieldsList with the region and field names quoted. |
| pkPowerMonitoring | Subcritical point kinetics with externalSourceMode powerMonitoring. |
| pkPrec8 | Point kinetics with precursor files for 8 groups and 6 delayed groups in nuclearData (warning, extra fields kept). |
| pkPrompt | Prompt point kinetics: no delayed groups. |
| pkRestart | Subcritical point-kinetics transient restarted from a written time. |
| pkSubcritNoSrc | Point kinetics with a subcritical index and no external source. |
| pkSubcriticalDecay | Subcritical point kinetics with a decay-power time profile. |
| pkSuperPrompt | Negative: the run stops (exit status 1) with "the implicit Euler step of the point-kinetics equations is too long for the state" |
| removeBafflesN | 2D_fullCoupling with removeBaffles for the neutronics region (baffle-less copies of its fields). |
| rodEndTime | Negative: the run stops (exit status 1) with "control rod rod: endTime 0 is earlier than startTime 2" |
| rodFollowerEmpty | Negative: the run stops (exit status 1) with "followerName follower of the control rod rod is a cellZone without cells" |
| rodNameTypo | Negative: the run stops (exit status 1) with "control rod rodTypo is not a zone of the reference state of nuclearData" |
| rodNoFollower | Negative: the run stops (exit status 1) with "followerName noSuchZone of the control rod rod is not a cellZone of the mesh" |
| rodSlab | Control-rod motion with a follower in the reflected slab (cross sections, mesh and CRmove from common/xsgen.py). |
| rodSlabPar | rodSlab on 4 processors, rod and follower on different processors. |
| rodSlabX | rodSlab with the slab along x (axialOrientation (1 0 0)). |
| slab1Secondary | Slab with a secondary power fraction and volume fraction: fuel and secondary power densities. |
| slabDeadKeys | Slab with keywords that no code reads (model, isExternalSource, ROMAcceleration): warnings, same results. |
| slabDiffAdj | Diffusion with adjusted discontinuity factors reaching the integral flux targets of core and reflector. |
| slabDiffAdjRestart | slabDiffAdj restarted from a written time, with the adjusted factors read back. |
| slabDiffCap | The run ends and warns: "diffusionNeutronics, region neutroRegion, time 300.001: the neutron iterations of the call stopped at ..." |
| slabDiffPredPicard | Diffusion transient with the predictors in a coupling loop of 6 calls per step. |
| slabDiffStep09 | Diffusion step of 0.9 beta with the tutorial settings (inner residual 1e-6, 50 iterations). |
| slabLegacy | Negative: the run stops (exit status 1) with "The option -legacy (GeN-Foam V1 input) is not supported" |
| slabLiquidFuelCD | Negative: the run stops (exit status 1) with "liquidFuel in system/controlDict is read by no solver: a liquid fuel is set by liquidFuel in ..." |
| slabMeshDefShort | Negative: the run stops (exit status 1) with "/constant/neutroRegion/polyMesh/points" has 607 points, the mesh 608" |
| slabPTarget | Negative: the run stops (exit status 1) with "pTarget in 0/uniform/reactorState is read by no solver: the target power (eigenvalue calculation) and the ..." |
| slabPTargetPower | Negative: the run stops (exit status 1) with "pTarget in 0/uniform/reactorState is read by no solver: the target power (eigenvalue calculation) and the ..." |
| slabRadExpFixed | slabRadExpOblique along x with fixed displacements at the ends. |
| slabRadExpOblique | Radial expansion with an axis that is no coordinate axis. |
| slabReadXS | Slab writing its cross sections, then restarted reading a modified nuSigmaEff (isReadXS). |
| slabSP3AlbRestart | SP3 eigenvalue with albedoSP3 on both moments, restarted from a written time. |
| slabSP3EigAdaptive | SP3 eigenvalue with adaptive time step and a maximum time step. |
| slabSP3Pred | SP3 transient with the predictors (prompt jump in the first step). |
| slabSP3PredAlb | slabSP3Pred with albedoSP3 on both moments. |
| slabSP3PredPicard | slabSP3Pred in a coupling loop of 6 calls per step. |
| slabSP3PredVoid | Negative: the run stops (exit status 1) with "The total cross section of energy group 0 (sigmaRemoval plus the in-group term of scatteringMatrixP0) is 0 ..." |
| slabSP3Step09 | SP3 step of 0.9 beta with the tutorial settings (pair of slabDiffStep09). |
| slabSP3StepAitken | SP3 step of 0.5 beta, inner residual 1e-10, with aitkenAcceleration: the case where it reduces the inner iterations. |
| slabSP3Void | Negative: the run stops (exit status 1) with "The total cross section of energy group 0 (sigmaRemoval plus the in-group term of scatteringMatrixP0) is 0 ..." |
| slabSP3adj | SP3 with adjusted discontinuity factors reaching the integral flux targets. |
| slabSP3adjFar | slabSP3adj with a reflector target SP3 cannot reach: the factor falls below 0.01 and XS warns. |
| slabSP3df | SP3 eigenvalue with discontinuity factors 1 (core) and 1.3 (reflector). |
| slabSP3dfStep | SP3 step of 0.5 beta with discontinuity factors 1.2 and 1.3. |
| smallEsfrAdjoint | 3D_SmallESFR adjoint eigenvalue calculation. |
| smallEsfrAxis2 | 3D_SmallESFR with axialOrientation (0 0 2): the vector is normalised. |
| smallEsfrMeshTM | 3D_SmallESFR with the thermo-mechanical region under mesh deformation as well. |
| smallEsfrSN | 3D_SmallESFR with SN, eigenvalue, 4 processors. |
| smallEsfrSNAitken | 3D_SmallESFR with SN and the keff Aitken extrapolation (aitkenAccelerationEigenvalue). |
| smallEsfrSNParallel | smallEsfrSN with converged neutronics solves, 4 processors (parallelPairs). |
| smallEsfrSNSerial | smallEsfrSN with converged neutronics solves, serial (parallelPairs). |
| smallEsfrSNTransient | 3D_SmallESFR with SN: 5 eigenvalue steps, restart, 5 transient steps. |
| smallEsfrSP3 | 3D_SmallESFR with SP3, eigenvalue, 4 processors. |
| smallEsfrSP3Parallel | smallEsfrSP3 with converged neutronics solves, 4 processors (parallelPairs). |
| smallEsfrSP3Serial | smallEsfrSP3 with converged neutronics solves, serial (parallelPairs). |
| smallEsfrSP3Transient | 3D_SmallESFR with SP3: 5 eigenvalue steps, restart, 5 transient steps. |
| smallEsfrSP3TransientPred | smallEsfrSP3Transient with both SP3 predictors. |
| xsAxisZero | Negative: the run stops (exit status 1) with "axialOrientation (0 0 0) has no direction: give the axial direction of the core, for example (0 0 1)" |
| xsCellsNoZone | Negative: the run stops (exit status 1) with "150 cells of the mesh are in no cellZone of nuclearData" |
| xsCollinear | Negative: the run stops (exit status 1) with "do not vary the variables" |
| xsDNPIndex | Negative: the run stops (exit status 1) with "doNotParametrize lists the group 1, outside the energy groups 0 to 0 (energyGroups 1 in nuclearData)" |
| xsDupState | Negative: the run stops (exit status 1) with "zone core of nuclearData: the states s1 and s2 give the same values" |
| xsIntFlux0 | Negative: the run stops (exit status 1) with "zone reflector of nuclearData: integralFlux 0 in group 0" |
| xsLawExp | Negative: the run stops (exit status 1) with "law exp of the variable TFuel of xsVariables is unknown" |
| xsLegendreNeg | Negative: the run stops (exit status 1) with "legendreMoments -1 is negative" |
| xsLogState0 | Negative: the run stops (exit status 1) with "TFuel 0 cannot take the law log" |
| xsMode4 | Negative: the run stops (exit status 1) with "polyharmonicSplineMode 4 (r^4 ln r) needs a quadratic" |
| xsMode5 | Negative: the run stops (exit status 1) with "polyharmonicSplineMode 5 is not 1, 2 or 3" |
| xsNoDfAdjust | Negative: the run stops (exit status 1) with "adjustDiscFactors true, but no zone of nuclearData has dfAdjust true" |
| xsNoStates | Negative: the run stops (exit status 1) with "states of nuclearData is empty" |
| xsReadLowMem | Negative: the run stops (exit status 1) with "isReadXS true cannot be combined with isLowMemory true" |
| xsReadMissing | Negative: the run stops (exit status 1) with "isReadXS true: the cross-section files" |
| xsScatSize | Negative: the run stops (exit status 1) with "scatteringMatrixP0 is 2 x 2; it must be 1 x 1 (energyGroups)" |
| xsSqrtStateNeg | Negative: the run stops (exit status 1) with "TFuel -1 cannot take the law sqrt" |
| xsStateKey | Negative: the run stops (exit status 1) with "state sTR of nuclearData: Tfuel is not a variable of xsVariables" |
| xsWoDFIndex | Negative: the run stops (exit status 1) with "groupsWoDF lists the group -1, outside the energy groups 0 to 0 (energyGroups 1 in nuclearData)" |
| xsZoneNoEntry | Negative: the run stops (exit status 1) with "Zone reflector of the mesh has no entry in nuclearData" |
| xsZoneTwice | Negative: the run stops (exit status 1) with "zone core is listed twice in the state s1 of nuclearData" |
