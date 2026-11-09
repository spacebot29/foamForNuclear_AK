# 2D Hunt flow with explicit walls (Python API)

Tags: [![badge](https://img.shields.io/badge/MHD-onePhaseMHD-blue.svg)]()
[![badge](https://img.shields.io/badge/MHD-electricalConduction-blue.svg)]()


## Description

The Python-API version of the tutorial
[`tutorials/featureCases/2D_HuntFlowExplicitWalls`](../../../../tutorials/featureCases/2D_HuntFlowExplicitWalls/README.md):
the duct of `2D_HuntFlow`, whose Hartmann walls are a conducting solid
region, `wallRegion`, solved by `electricalConduction`. The fluid
(`onePhaseMHD`) and the wall exchange the electric potential through
`electricallyCoupledMixed` conditions, in a `picardLoopNoFluid` loop of 6
sweeps per time step, with the wall potential that the fluid receives relaxed
by IQN-ILS. Wall conductance ratio c = 1e-3, Ha = 1000. The physics,
the parameters and the expected results are described in the README of that
tutorial.

Besides the classes of the `2D_HuntFlow` Python tutorial, the scripts show:

- `solvers.mhd.ElectricalConduction`, the electrical wall region, with a
  constant conductivity (`solvers.mhd.SigmaModel`) and its `fvSolution`
  controls (`solvers.mhd.ElectricalConductionOptions`);
- the condition `boundaryConditions.ElectricallyCoupledMixed` on both sides
  of the interface (mapped patches `fluidRegion_to_wallRegion` and
  `wallRegion_to_fluidRegion`), with `relaxation="IQN-ILS"` on the fluid
  side;
- `MHDOptions.tightPotentialCoupling` and
  `ElectricalConductionOptions.tightPotentialCoupling`, which iterate the
  electric coupling within the time step;
- a `coupling.MultiPhysicsLoop` of type `picardLoopNoFluid`.

| File | What it does |
|---|---|
| `mesh.py` | the meshes of the fluid and of the wall, the same as the blockMeshDict files of the tutorial |
| `case.py` | the case; `python case.py` writes it to `case/` without running |
| `run.py` | writes the case, meshes both regions and runs GeN-Foam (about 2 minutes) |
| `post.py` | the pressure-drop coefficient K against the reference value, and the potential across the duct and the walls in `figures/` |
| `clean.py` | removes `case/` and `figures/` |


## How to run

    python run.py
    python post.py
    python clean.py


## Expected result

The reference value for c = 1e-3 at Ha = 1000 is K = 2021 (Morozov 2026,
Table 4.2); the tutorial gives K = 2010.8 (-0.50 %; see the README of the
tutorial). `post.py` accepts K within 1.5 % of 2021, as the `Alltest` of the
tutorial.


## Same case as the tutorial

The case written by `case.py` has the same meshes, fields and dictionaries as
`tutorials/featureCases/2D_HuntFlowExplicitWalls`: the same entries with the
same values, apart from formatting and comments, and these differences:

- entries that the API writes for every GeN-Foam case, and that this case
  does not read: in `controlDict`, `maxDeltaT`, `maxCo` (read only with
  `adjustTimeStep yes`), `maxPowerVariation` (neutronics) and `removeBaffles`
  (all regions `0`, the default); in the `fvSchemes` of both regions,
  `d2dt2Schemes` and `fluxRequired { default false; }` (the default); in the
  `fvSolution` of the wall, empty `relaxationFactors`; in `regionsDict`, an
  empty `meshDeformation`;
- `constant/regionProperties`, which GeN-Foam does not read, names the
  region groups after the regions (`fluidRegion`, `wallRegion`) instead of
  `fluid` and `solid`;
- `nMoles` in the `specie` dictionary of the tutorial's
  `thermophysicalProperties`: not read by OpenFOAM v2606;
- the tutorial's `decomposeParDict` files, used only for a parallel run.

With two regions, `run.py` also runs `GeN-Foam -initializeMappedFields`
before the solver (part of the API's pre-processing); with no mapped fields,
it leaves the case unchanged.

The test `../test_featureCases_MHD.py` checks this at the dictionary level,
and that the run gives K within the tolerance of the reference value and
within 0.1 % of the result of the tutorial.
