# 2D Hunt flow with heated walls (Python API)

Tags: [![badge](https://img.shields.io/badge/MHD-onePhaseMHD-blue.svg)]()
[![badge](https://img.shields.io/badge/MHD-electricalConduction-blue.svg)]()
[![badge](https://img.shields.io/badge/ThermalMechanics-extendedThermoMechanics-blue.svg)]()


## Description

The Python-API version of the tutorial
[`tutorials/featureCases/2D_HuntFlowHeatedWalls`](../../../../tutorials/featureCases/2D_HuntFlowHeatedWalls/README.md):
the duct of `2D_HuntFlowExplicitWalls`, whose Hartmann walls are heated on
one side and cooled on the other. Three regions:

- `fluidRegion` (`onePhaseMHD`), with its energy equation;
- `wallTM` (OFFBEAT, `extendedThermoMechanics`): heat conduction in the
  walls, with a polynomial conductivity k_w(T) and a volumetric heat source
  in the heated wall;
- `wallE` (`electricalConduction`): the electric potential in the same
  walls, with a conductivity sigma_w(T) that depends on the temperature
  mapped from `wallTM`.

The physics, the parameters, the analytical solution and the expected results
are described in the README of that tutorial.

Besides the classes of the `2D_HuntFlowExplicitWalls` Python tutorial, the
scripts show:

- `solvers.Offbeat` as a thermal wall region: `offbeat_lib.thermal_solver.SolidConduction`
  (with `heatFluxSummary`), `offbeat_lib.heat_source.TimeDependentVhgr` in a
  cell zone, `materials.Constant` with a
  `materials.properties.conductivity.Polynomial` conductivity, and
  `writeFields`;
- `boundaryConditions.TurbulentTemperatureCoupledBaffleMixed`, the
  conjugate-heat-transfer condition, on both sides of the fluid / wall
  interfaces (`kappaMethod="lookup"`, `kappa="k"` on the OFFBEAT side);
- `boundaryConditions.ElectricallyCoupledMixed` with own sampling: the fluid's
  patches are mapped to `wallTM`, and the potential names its neighbour in
  `wallE` (`sampleRegion`, `samplePatch`); on the fluid side it relaxes the
  wall potential between the sweeps of a time step (`relaxation="IQN-ILS"`,
  6 sweeps per step);
- `solvers.mhd.SigmaModel` with a temperature-dependent conductivity, and the
  mapping of the wall temperature, `coupling.Coupling.add_field_transfer(...,
  mapMethod="mapNearest")`;
- `functions.SurfaceFieldValue` and `functions.VolFieldValue` (the wall
  temperatures, the heat flux through the cooled face and the source power).

| File | What it does |
|---|---|
| `mesh.py` | the meshes of the fluid and of the two wall regions, the same as the blockMeshDict files of the tutorial |
| `case.py` | the case and the analytical temperatures; `python case.py` writes it to `case/` without running |
| `run.py` | writes the case, meshes the three regions and runs GeN-Foam (about 2.5 minutes) |
| `post.py` | the checks of the tutorial's `Alltest` (wall temperatures and heat flux against the analytical solution, energy balance, K against its two references), and the temperature across the duct and the walls in `figures/` |
| `clean.py` | removes `case/` and `figures/` |


## How to run

    python run.py
    python post.py
    python clean.py


## Expected result

The same as the tutorial: at 40 s, wall temperatures within 2.2e-3 K of the
analytical solution (peak 817.130 K, analytical 817.132 K), the heat flux
through the cooled face and the energy balance 9.8e-6 below their steady
values, K = 1904.50, 5.29 % below the uniform wall of
`2D_HuntFlowExplicitWalls`. `post.py` applies the tolerances of the
tutorial's `Alltest` (1e-2 K for the temperatures, 1e-4 for the heat flux
and the energy balance).


## Same case as the tutorial

The case written by `case.py` has the same meshes, fields and dictionaries as
`tutorials/featureCases/2D_HuntFlowHeatedWalls`: the same entries with the
same values, apart from formatting and comments, and these differences:

- entries that the API writes for every GeN-Foam case, and that this case
  does not read, as for `2D_HuntFlowExplicitWalls`: in `controlDict`,
  `maxDeltaT`, `maxCo`, `maxPowerVariation` and `removeBaffles` (all regions
  `0`); in the `fvSchemes` of the fluid and of `wallE`, `d2dt2Schemes` and
  `fluxRequired { default false; }`; in the `fvSolution` of `wallE`, empty
  `relaxationFactors`; in `regionsDict`, an empty `meshDeformation`;
- entries that the API writes for every OFFBEAT region, with the values that
  OFFBEAT uses when they are absent or that this case does not use:
  - `thermalSolver/calculateEnthalpy false` (the default);
  - the options of `mechanicsSolver` (`forceSummary`, `cylindricalStress`,
    `sphericalStress`, `RhieChowCorrection`, `RhieChowScaleFactor`,
    `multiMaterialCorrection`), which apply to a mechanics solution; the
    `constant` mechanics solver keeps the displacement unchanged;
  - `T0 0` in the polynomial conductivity (the default);
  - in `stressAnalysis` (`fvSolution` of `wallTM`): the convergence
    tolerances `D`, `T`, `neutronFlux0`, the switches `useRelRes*` and an
    empty `referencePairs`. With `maxOuterIter 1` the region makes one
    iteration per call whatever the tolerances; they change only the
    residual that it reports to the loop, which, with `maxResidual 0`, does
    not stop the loop;
  - empty `equations` and `fields` in the `relaxationFactors` of `wallTM`;
- the library of the function objects is written quoted,
  `libs ("fieldFunctionObjects")`: OpenFOAM loads the same library;
- `constant/regionProperties`, which GeN-Foam does not read, names the
  region groups after the regions instead of `fluid` and `solid`;
- `nMoles` in the `specie` dictionary of the tutorial's
  `thermophysicalProperties`: not read by OpenFOAM v2606;
- the tutorial's `decomposeParDict` files, used only for a parallel run;
- the mesh of `wallE`: the tutorial builds it from
  `system/wallTM/blockMeshDict`, the API writes the same dictionary as
  `system/wallE/blockMeshDict`. The meshes are the same, byte for byte.

`run.py` also runs `GeN-Foam -initializeMappedFields` before the solver (part
of the API's pre-processing): it maps the initial temperature of `wallTM` to
`wallE`, equal to the one already there.

The test `../test_featureCases_MHD.py` checks this at the dictionary level,
and that the run passes the checks of the tutorial's `Alltest` and gives the
same K as the tutorial (within 0.1 %).
