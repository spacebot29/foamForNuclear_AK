# Regression results

- Date: 2026-12-18 13:18
- Commit: 7d5b3d1ff (with uncommitted changes)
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
| thermalHydraulics/hxBase | passed | 3 |
| thermalHydraulics/hxInletBCs | passed | 2 |
| thermalHydraulics/hxInternalEnergy | passed | 2 |
| thermalHydraulics/hxMappedParabolic | passed | 2 |
| thermalHydraulics/hxPowerOffRestart | passed | 4 |
| thermalHydraulics/junctionBuoyancy | passed | 3 |
| thermalHydraulics/junctionMultiFace | passed | 20 |
| thermalHydraulics/junctionNetwork | passed | 6 |
| thermalHydraulics/junctionNetworkCutT | passed | 2 |
| thermalHydraulics/junctionNetworkParallel | passed | 160 |
| thermalHydraulics/junctionNonMatching | passed | 1 |
| thermalHydraulics/junctionPipes | passed | 4 |
| thermalHydraulics/junctionPump | passed | 4 |
| thermalHydraulics/junctionPumpFaces | passed | 2 |
| thermalHydraulics/junctionRestartParallel | passed | 11 |
| thermalHydraulics/junctionReverse | passed | 3 |
| thermalHydraulics/junctionTee | passed | 5 |
| thermalHydraulics/junctionTeeFaces | passed | 1 |
| thermalHydraulics/negativeInputs | passed | 5 |
| thermalHydraulics/regimeMapEdges | passed | 1 |
| thermalHydraulics/tpPsbtBase | passed | 6 |
| thermalHydraulics/tpPsbtCellCentered | passed | 6 |
| thermalHydraulics/tpPsbtCellCenteredFR | passed | 6 |
| thermalHydraulics/tpPsbtContErr | passed | 6 |
| thermalHydraulics/tpPsbtInternalEnergy | passed | 5 |
| thermalHydraulics/tpPsbtKineticEnergy | passed | 6 |
| thermalHydraulics/tpPsbtMULES | passed | 6 |
| thermalHydraulics/tpPsbtParallel | passed | 11 |
| thermalHydraulics/tpPsbtPEExplicit | passed | 6 |
| thermalHydraulics/tpPsbtPENone | passed | 6 |
| thermalHydraulics/tpPsbtSolveLiquid | passed | 5 |
| thermalHydraulics/tpVoidMotionSharpness | passed | 49 |
| thermalHydraulics/twoPhaseNegativeInputs | passed | 5 |
