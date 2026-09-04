# Burnup verification — Fast Breeder Reactor (FBR) fuel pin

Single fuel pin burnup case (`burnupLassmann` actinide depletion) run under
fast-reactor conditions, comparing OFFBEAT's predicted total Pu inventory
against a reference SERPENT Monte Carlo depletion calculation
(`resultsSERPENT.csv`) for the same irradiation history.

The test tracks total Pu content (summed over all Pu isotopes) at the end of
irradiation and checks the relative difference between OFFBEAT and SERPENT
against a 0.5% tolerance.

> **Known issue:** `offbeat` segfaults during program teardown, in
> `Foam::burnupLassmannFBR::~burnupLassmannFBR()`
> (`src/offbeatLib/burnup/burnupLassmannFBR.C:489`). This happens *after* the
> normal-completion marker is printed and results are written, so it does not
> affect this case's pass/fail — but it's a real destructor bug (likely a
> dangling/double-freed pointer) worth fixing separately.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-burnup-purple.svg)]()
