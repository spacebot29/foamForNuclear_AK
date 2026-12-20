# Regression cases of the thermal-hydraulics

One line per case: what it runs that the other cases do not. The edits are in
`<case>/setup` (functions `_th*`, `_hx*`, `_corrChannel` and `_pipe*` of
`../common/setupFunctions.sh`), the fields and log series compared in
`<case>/quantities` (the negative tests, `<case>/expect`, check the exit
status and the message of the run). Quick set: `quickCases`; long set (before a
release): `longCases`.

The cases named hx* edit the tutorial featureCases/1D_HX/onePhase, box* its
primary channel closed by walls, baffleNusselt its two channels side by side;
channel*, directionalByRegime and regimeMapEdges the channel of the
verification case thermalHydraulics/correlations; junction* the tutorial
featureCases/1D_pipingNetwork. The cases named tp* (twoPhase) edit the
tutorial featureCases/1D_PSBT_SC/Phase_Ex1_12223 (a 1-D subchannel of 75 cells,
water at 14.7 MPa with subcooled boiling, 0.6 s; functions `_tp*`), except
tpVoidMotionSharpness (featureCases/2D_voidMotionNoPhaseChange);
twoPhaseNegativeInputs runs its own table on the PSBT case.

| case | purpose |
|:-----|:--------|
| baffleNusselt | NusseltThermalBaffle1D between two co-current channels (inlets 700 and 600 K, 0.2 m/s) on collocated mappedWall patches: the heat flux of each pair of cells equals U (T_p - T_s), with U = 1/(1/h_p + t/k + 1/h_s) = 1929.2 W/m2/K from Nu = 5 + 0.025 Re^0.8 Pr^0.8 and k/t = 1e4 W/m2/K (to 1e-12); outlet difference 83.466 K against 83.464 K from the implicit upwind balance of the 20 cells. |
| boxCompressible | The closed column of boxIncompressible with a compressible fluid (perfectFluid): the fluid mass (fluidMass in the log) is kept while p rises. |
| boxIncompressible | Closed column (the primary channel of 1D_HX, walls only) heated at rest, incompressible fluid: p in pRefCell (the bottom cell, maximum of p) equal to pRefValue 101325.5. |
| channelCellCentered | channelFaceCentered with the momentum mode cellCentered (the default). |
| channelCellCenteredFR | channelFaceCentered with the momentum mode cellCenteredFaceReconstruction (face fluxes reconstructed from the cell velocities). |
| channelFaceCentered | Momentum mode faceCentered on the channel of the verification case correlations (structure volume fraction from 0 to 0.6 cell by cell), ReynoldsPower drag. |
| directionalByRegime | byRegime drag inside localX of a directional drag (the directional run of the verification case correlations): laminar and turbulent models on a oneParameter map of Re, with linear interpolation between Re 2000 and 4000. |
| hxBase | onePhase in 1D_HX (two porous channels, a heater with fixedPower, a heat exchanger), momentum mode faceCentered, 1 s of transient: the base of the hx cases. |
| hxInletBCs | Inlet conditions of 1D_HX: fixedMassFlowRate (mass flow rate from a table) on the primary inlet, velocityRundown on the secondary inlet, and the secondary inlet temperature from timeFieldTable. |
| hxInternalEnergy | 1D_HX with the internal energy as the energy variable (energy sensibleInternalEnergy, eConst) of a compressible fluid (perfectFluid). |
| hxMappedParabolic | parabolicVelocity (0.2 s ramp) on the primary inlet of 1D_HX, and mappedDarcyVelocity (isPorousRegion true) on the secondary inlet, mapped from the primary outlet (non-porous pPipe zones, porous secondary). |
| hxPowerOffRestart | Power-off criterion fieldValueThreshold (max T above 700 K for 0.1 s) on the heater of 1D_HX, run to 2 s, then restarted to 3 s: the latched state is kept. |
| junctionBuoyancy | Hydrostatic equilibrium across a junction: the two pipes of junctionPipes with pipe2 vertical (rotational transform), gravity (0 0 -9.81), pipe1 at 300 K and pipe2 at 350 K, density 1148 - 0.5 T kg/m3, no flow, no heating, no jump terms: after 5 s the velocity is at most 1.0e-5 m/s and the flow through the junction 3.3e-5 kg/s (the buoyancy flux and the variable density enter the shared junction flux; before the junction flux change the run diverged at 0.05 s). |
| junctionMultiFace | The two pipes of junctionPipes with 3 x 3 cells across each section: junction patches of 9 faces matching one to one. The mass flow is the same on both sides (7.98400054 kg/s) in serial, on 2 processors cut at the junction (simple (2 1 1), each pipe on its own processor) and on 4 processors cut across the section (simple (1 2 2)); the parallel runs, reconstructed, give the fields of the serial run to 2e-8 (tolerance 1e-6). |
| junctionNetwork | featureCases/1D_pipingNetwork (not in the list of the tutorials' Alltest) with a quarter of the cells, to 1000 s: T-junctions with conditionalCyclicAMI (connectedPatches, correctFluxAndAreas), pressureJumpAMI with loss coefficients, a pipe of fluid fraction 0.5 with a heater; mass flows on both sides of the junctions of pipe 1 and pipe 5, equal to the solver tolerance as are the inlet and outlet flows (783.827 kg/s), outlet temperature 309.121 K (309.12 in the tutorial). |
| junctionNetworkCutT | Negative test: junctionNetwork on 2 processors with the cell next to the T-junction patch pipe10frompipe8_inletAMI (correctFluxAndAreas) alone on one processor must stop ("on processor boundaries"). |
| junctionNetworkParallel | junctionNetwork in serial and on 2 processors with pipe k on processor k % 2 (manual decomposition: the two sides of every junction on different processors), on 2 processors with scotch and on 4 processors with pipe k on processor k % 4; each parallel run is reconstructed (reconstructPar) and its fields U, p_rgh and T at 1000 s are compared with the serial ones (pipeCompare.py, tolerance 1e-6; differences 3.5e-8 at most). |
| junctionNonMatching | Negative test: the two pipes of junctionPipes with 3 x 3 faces on one side of the junction and 2 x 2 on the other must stop ("do not match one to one"). |
| junctionPipes | Two pipes (fluid fraction 0.8 and 0.4, Dh 0.1 and 0.01 m) joined by a discontinuousCyclicAMI pair: conditionalCyclicAMI on U (scaling 2 of the neighbour velocity), pressureJumpAMI on p_rgh (loss 1.5, Bernoulli term, source 500 Pa times a time table, relaxation 0.5), discontinuousCyclicAMI on T (heated pipe1). The jump of the patch values, -1745.50 Pa, equals the formula of the condition with the face velocities 1.000 and 2.000 m/s. The mass flow is the same on both sides (7.984 kg/s), the cell velocities equal the flux divided by the fluid fraction, and the cell pressures follow the analytic drop of each pipe (8.87 and 530.7 Pa per cell) and of the jump (2015.2 Pa between the two cells next to the junction, 2015.3 Pa analytic). T is continuous across the interface; alpha (created by the solver) is not coupled. Variants with only the drag (run/dragOnly) or only the fluid fraction (run/porosityOnly) changing across the junction, with the same mass flow on both sides. |
| junctionPump | Pump curve of pressureJumpAMI (pumpCoeffs, pumpVelocityTable, nominalVelocity) between two equal pipes with p_rgh given at both ends: 8.8819 kg/s at full speed (2 s) and 4.2197 kg/s at half speed (8 s), against 8.8779 and 4.2182 kg/s from the balance of pump head and friction; the restart from 8 s to 12 s keeps the half speed (4.2193 kg/s), since the pump table is written with the fields. |
| junctionPumpFaces | Negative test: a pump curve (pumpCoeffs) of pressureJumpAMI on a junction patch of 9 faces must stop ("needs a patch of one face"). |
| junctionRestartParallel | junctionNetwork on 2 processors (scotch) with a fixed step of 0.5 s, run from 0 to 50 s at once and as 0 to 25 s plus a restart to 50 s: the reconstructed fields at 50 s are identical (tolerance 1e-9), so the state of the junction conditions and the T-junction weights are the same after a restart. |
| junctionReverse | The two pipes of junctionPipes with the inlet velocity reversed from +1 to -1 m/s between 3 and 5 s, to 12 s: the mass flow is the same on both sides (7.98400 kg/s), and the jump of the patch values, 1997.0 Pa, equals the formula of pressureJumpAMI with the loss of the upstream side, now pipe2 (500 + 1.5 rho 2^2/2 - rho (2^2 - 1^2)/2 Pa, rho 998 kg/m3). |
| junctionTee | A T-junction: pipe A feeds pipe B, whose inlet face coincides with the end of A (noOrdering), and pipe C, offset by 0.25 m (translational), through the duplicated outlet faces of A (connectedPatches, correctFluxAndAreas): 9.98 kg/s split into 4.990 kg/s per branch, the same on both sides of each junction, in serial and on 2 processors with A on one and B and C on the other (manual decomposition); the parallel run, reconstructed, gives the fields of the serial run to 5e-15 (tolerance 1e-6). |
| junctionTeeFaces | Negative test: correctFluxAndAreas on a junction patch of 9 faces (a T-junction patch of more than one face) must stop ("must have one face"). |
| negativeInputs | Negative tests of the single-phase thermal-hydraulics inputs as a table (run.py): each entry must stop with its message, the base entries must run. |
| powerModelChecks | Checks of the power models that move results (run.py), on the 1D_HX base of negativeInputs: the first time step of lumpedNuclearStructure, nuclearFuelPin and heatedPin (every cell equal; lumped also on 2 processors), the surface temperature of lumpedNuclearStructure at a fresh start and at a restart from 0 K, a restart of nuclearSteadyStatePebble with temperature-dependent conductivities against a continuous run. |
| regimeMapEdges | oneParameter map of Dh with regimes given out of order and reversed bounds, byRegime drag with friction factors 0.02, 0.04, 0.08: the zones at the lower edge of the gap, at its upper edge and at the bound shared by two regimes get 0.02, 0.04 and 0.08; the zone inside the gap 0.0253254 (linear) and 0.0228360 (quadratic, in run/quadratic), to 1e-13. |
| tpPsbtBase | The PSBT case as it is: faceCentered, implicit partial elimination, implicitUpwind for the vapour, subcooled boiling (multiRegimeBoilingTRACE, SahaZuber), Bestion interfacial drag, LockhartMartinelli with filmBreakdown, the two-parameter regime map. |
| tpPsbtCellCentered | tpPsbtBase with momentumMode cellCentered (the two-phase pressure equation of the cell-centred modes, untested by the tutorials). |
| tpPsbtCellCenteredFR | tpPsbtBase with momentumMode cellCenteredFaceReconstruction. |
| tpPsbtContErr | tpPsbtBase with the continuity-error compensation Su in the momentum and Sp in the energy equations. |
| tpPsbtInternalEnergy | tpPsbtBase with the internal energy of both fluids (sensibleInternalEnergy): the pressure work of e (div(alphaPhi,p)). |
| tpPsbtKineticEnergy | tpPsbtBase with includeKineticEnergy true. |
| tpPsbtMULES | tpPsbtBase with MULES for both fluids (alphaMaxCo 0.25, sub-cycles adjusted). |
| tpPsbtPEExplicit | tpPsbtBase with partialEliminationMode explicit. |
| tpPsbtPENone | tpPsbtBase with partialEliminationMode none. |
| tpPsbtParallel | tpPsbtBase on 2 processors (simple decomposition along the channel), reconstructed and compared with the serial run: the fields of both fluids within 3.3e-6 (tolerance 1e-4). |
| tpPsbtSolveLiquid | tpPsbtBase with the implicit-upwind transport solved for the liquid, the first fluid (solvePhase liquid, alpha.liquid written with the fluid fraction 0.4345, since the phase fractions include the structure). |
| tpVoidMotionSharpness | 2D_voidMotionNoPhaseChange to 0.3 s with porousInterfaceSharpness 0.5 (the blend of the velocity reconstruction at porous-zone interfaces; the vapour fraction differs by up to 0.17 from the run with 0). |
| kns37 | The validation case 2D_KNS37-L22 (sodium boiling with flow excursion, heater trip and condensation, -2 to 18 s, about 8 min), as it is: the fields at 18 s and the volume averages of the vapour fraction and of the heater temperature at every time step (long set). |
| twoPhaseNegativeInputs | Negative tests of twoPhase (table in run.py, PSBT case to 0.02 s): partialEliminationMode implicitWithDmdt (removed), a discontinuousCyclicAMI pipe junction (handled by onePhase only), an unknown dryoutModel, criticalFilmThickness 0, no contactPartitionModel for either structure pair; the base case and dryoutModel vapourFloor must run. |

The references of hxPowerOffRestart and hxMappedParabolic are those of the
corrected code (power-off criteria that switch off fixedPower,
mappedDarcyVelocity divided by the porosity of its own side, the first time
step of fixedPower applied once): in
hxPowerOffRestart the heater power is 0 after the power-off at 0.339 s
(maximum fluid temperature 704.9 K at 2 s, 674.4 K at 3 s); in
hxMappedParabolic the velocity of the secondary inlet (fluid fraction 0.5) is
4.1271 m/s at 1 s, twice that of the last cell of the primary channel (2.0636
m/s, fluid fraction 1), so that the Darcy flux is kept across the mapped
interface.

Present behaviour recorded by the new references:

- channelCellCentered: the velocity of the first cell (Dh 2.26e-5 m) is
  0.759 m/s against 1.769 m/s from its face flux (faceCentered and
  cellCenteredFaceReconstruction), and its drag coefficient Kd.xx 1.75e6
  against 4.07e6; the pressure of that cell is 142.9 kPa against 605.5 kPa
  in faceCentered and 143.9 kPa in cellCenteredFaceReconstruction (drag weight
  of the cell-centred modes at a change of the momentum diagonal, see the
  limitations page).
