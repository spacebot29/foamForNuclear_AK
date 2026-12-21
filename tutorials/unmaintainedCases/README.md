# Unmaintained tutorials

The cases in this folder do **not** run with the current version of foamForNuclear.
They are kept as a reference and as a starting point for whoever restores them.
`tutorials/Alltest` does not run them and the user guide does not list them.
A case goes back to its original group once it runs again and its `Alltest`
checks its results, not only that it reached its final time.

## 2D_LFRpowerPlant (formerly in `fmuCases`)

A 2D wedge of the ALFRED lead fast reactor (300 MWth) coupled through FMI to a
balance of plant modelled in Modelica, in three variants: `GeN-FoamAndModelica`
(GeN-Foam with a Modelica FMU), `GeN-FoamAs2FMU` (GeN-Foam itself packed as an
FMU, with the Modelica FMU of the plant and its control) and `GeN-FoamAs3FMU`
(GeN-Foam as an FMU, a Modelica FMU of the plant without control, and the
controllers in an FMU exported from Simulink). The three variants were already left out of the FMI set of
`tutorials/Alltest` before they were moved here.

What fails, as of December 2026:

- **Converged start state discarded (`GeN-FoamAs2FMU`, `GeN-FoamAs3FMU`).** The
  reactor FMU starts from `OfReactor/0.converged` when that folder exists. The
  committed `Reactor.fmu` files contain such a state (in
  `resources/of_case.tar.gz`: `0.converged`, written at 10000 s with `keff`
  1.12055 and the power fields of earlier versions, `powerDensityNeutronics`),
  but each `Allrun` rebuilds `Reactor.fmu` from `OfReactor/`, which has no
  `0.converged` (`0.converged*` folders are excluded by `.gitignore`). The
  reactor then starts the time-dependent calculation from a uniform flux (1e21)
  and no precursors, with `keff` 1.12055 from `0/uniform/reactorState`: the
  power of the wedge is 9.3 MW at 0.1 s, 8.5 kW at 0.15 s, and keeps falling.
  The Modelica model of the secondary circuit leaves the range of the IF97 water
  tables at about 607 s and the co-simulation stops. The published results
  (300 MW before the load ramp at 100 s) need the converged state.
- **No `system/regionsDict` (all variants).** GeN-Foam reads `system/regionsDict`,
  which no variant provides: the `GeN-FoamAndModelica` scripts copy
  `constant/regionsDict_steadyState` or `_transient` to `constant/regionsDict`,
  the reactor of
  `GeN-FoamAs2FMU` has the `regionsDict_*` files but no step that copies one, and
  the reactor of `GeN-FoamAs3FMU` has no `regionsDict` file at all, although it
  has a thermo-mechanical region. GeN-Foam stops at start-up.
- **Inputs of earlier versions (all variants).** `system/fluidRegion/fvSolution`
  has no `pMin`, which the onePhase solver requires, and no pressure reference
  for the closed loop (`pRefCell`, `pRefValue`). In the two FMU reactors,
  `nuclearData` declares `precGroups 6` but gives one-group `Beta` and `lambda`
  in all 12 zones (the six-group values are there, commented out). The
  primary pump gives `momentumSource` in its zone dictionary, which has been
  ignored since December 2025 (the loop then had no pump) and now stops the
  run: it belongs in a `pump { ... }` sub-dictionary of the zone.
- **Steady state (`GeN-FoamAndModelica`).** With the input fixes above, the
  standalone steady state of `Allrun_GeN-FoamStandalone` diverges after 12 to
  19 s of simulated time with the adaptive time step (`maxCo` 5 or 2). With a
  fixed time step of 0.05 s it runs (40 s of simulated time in about 30 s of
  wall time, so about 25 min for the 2000 s of the script), but the maximum
  fluid temperature rises from 720 K to about 1220 K in the first 20 s and stays
  there to 40 s, which has not been explained.
- **Tests.** Each `Alltest` checks only that the run reached its final time.

To restore the case: put a converged state in `OfReactor/0.converged` (the one
in the committed `Reactor.fmu` files, with its power fields renamed to
`cellPowerDensityStructure` and `cellPowerDensityLiquid`, or a new one from a
standalone steady state as `Allrun_GeN-FoamStandalone` makes) and commit it
with an exception in `.gitignore`; give each variant a `system/regionsDict`
(a copy step in the scripts of `GeN-FoamAndModelica` and of the `GeN-FoamAs2FMU`
reactor, and a new one for the `GeN-FoamAs3FMU` reactor, which also has a
thermo-mechanical region); apply the input fixes above; find a stable time
step for the standalone steady state; and check the core power in each
`Alltest` (300 MW before the load ramp, about 254 MW at its minimum in the
published plots).
