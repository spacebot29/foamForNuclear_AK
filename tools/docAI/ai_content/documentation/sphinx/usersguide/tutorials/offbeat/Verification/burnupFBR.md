# Burnup verification — fast breeder reactor (FBR) fuel pin

This case simulates burnup in a single fuel pin using `burnupLassmann` actinide
depletion under fast-reactor conditions. It compares OFFBEAT's predicted total
Pu inventory with a reference SERPENT Monte Carlo depletion calculation
(`resultsSERPENT.csv`) for the same irradiation history.

The test tracks the total Pu content, summed over all Pu isotopes, at the end of
irradiation. It checks the relative difference between OFFBEAT and SERPENT
against a tolerance of 0.5%.

> **Known issue:** `offbeat` segfaults during program teardown in
> `Foam::burnupLassmannFBR::~burnupLassmannFBR()`
> (`src/offbeatLib/burnup/burnupLassmannFBR.C:489`). This occurs *after* the
> normal-completion marker is printed and the results are written, so it does
> not affect this case's pass/fail status. However, it is a genuine destructor
> bug, likely involving a dangling or double-freed pointer, and should be fixed
> separately.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-burnup-purple.svg)]()