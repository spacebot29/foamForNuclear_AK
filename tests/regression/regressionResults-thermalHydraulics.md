# Regression results

- Date: 2026-12-17 21:49
- Commit: 9d2b86a7d (with uncommitted changes)
- OpenFOAM: v2606, linux64GccDPInt32Opt
- Run: ./Allrun --list thermalHydraulics/quickCases
- Result: 0 failed

| case | result | time (s) |
|:-----|:-------|---------:|
| thermalHydraulics/baffleNusselt | passed | 2 |
| thermalHydraulics/boxCompressible | passed | 1 |
| thermalHydraulics/boxIncompressible | passed | 2 |
| thermalHydraulics/channelCellCentered | passed | 1 |
| thermalHydraulics/channelCellCenteredFR | passed | 1 |
| thermalHydraulics/channelFaceCentered | passed | 1 |
| thermalHydraulics/directionalByRegime | passed | 1 |
| thermalHydraulics/hxBase | passed | 2 |
| thermalHydraulics/hxInletBCs | passed | 1 |
| thermalHydraulics/hxInternalEnergy | passed | 2 |
| thermalHydraulics/hxMappedParabolic | passed | 2 |
| thermalHydraulics/hxPowerOffRestart | passed | 3 |
| thermalHydraulics/junctionBuoyancy | passed | 2 |
| thermalHydraulics/junctionMultiFace | passed | 6 |
| thermalHydraulics/junctionNetwork | passed | 4 |
| thermalHydraulics/junctionNetworkCutT | passed | 2 |
| thermalHydraulics/junctionNetworkParallel | passed | 23 |
| thermalHydraulics/junctionNonMatching | passed | 1 |
| thermalHydraulics/junctionPipes | passed | 4 |
| thermalHydraulics/junctionPump | passed | 3 |
| thermalHydraulics/junctionPumpFaces | passed | 2 |
| thermalHydraulics/junctionRestartParallel | passed | 10 |
| thermalHydraulics/junctionReverse | passed | 2 |
| thermalHydraulics/junctionTee | passed | 5 |
| thermalHydraulics/junctionTeeFaces | passed | 1 |
| thermalHydraulics/negativeInputs | passed | 4 |
| thermalHydraulics/regimeMapEdges | passed | 1 |
| thermalHydraulics/tpPsbtBase | passed | 5 |
| thermalHydraulics/tpPsbtCellCentered | passed | 6 |
| thermalHydraulics/tpPsbtCellCenteredFR | passed | 6 |
| thermalHydraulics/tpPsbtContErr | passed | 5 |
| thermalHydraulics/tpPsbtInternalEnergy | passed | 5 |
| thermalHydraulics/tpPsbtKineticEnergy | passed | 6 |
| thermalHydraulics/tpPsbtMULES | passed | 6 |
| thermalHydraulics/tpPsbtParallel | passed | 11 |
| thermalHydraulics/tpPsbtPEExplicit | passed | 5 |
| thermalHydraulics/tpPsbtPENone | passed | 6 |
| thermalHydraulics/tpPsbtSolveLiquid | passed | 5 |
| thermalHydraulics/tpVoidMotionSharpness | passed | 47 |
| thermalHydraulics/twoPhaseNegativeInputs | passed | 4 |
