# 2D Hunt flow (Python API)

Tags: [![badge](https://img.shields.io/badge/MHD-onePhaseMHD-blue.svg)]()


## Description

The Python-API version of the tutorial
[`tutorials/featureCases/2D_HuntFlow`](../../../../tutorials/featureCases/2D_HuntFlow/README.md):
the MHD solver `onePhaseMHD` on Hunt's flow, the fully developed laminar flow
of a liquid metal in a square duct, in a uniform magnetic field normal to two
of its walls (Hunt, 1965). The Hartmann walls (normal to the field) are
perfect electrical conductors and the side walls are insulating; Ha = 1000.
The physics, the parameters and the expected results are described in the
README of that tutorial.

The scripts show the MHD classes of the API:

- `solvers.mhd.OnePhaseMHD`, with its electrical conductivity
  (`solvers.mhd.SigmaModel`, file `sigmaProperties`) and the optional
  `onePhaseMHD` controls of `fvSolution` (`solvers.mhd.MHDOptions`);
- the fields `fields.Pot` (electric potential) and `fields.B0` (applied
  magnetic field);
- `thermo.LiquidPolynomial`, a liquid with polynomial (here constant)
  properties;
- `fvOptions.MeanVelocityForce`, which drives the periodic duct.

| File | What it does |
|---|---|
| `mesh.py` | the mesh: 4 blocks graded toward the walls, the same as the blockMeshDict of the tutorial |
| `case.py` | the case: fields, properties, numerics and settings; `python case.py` writes it to `case/` without running |
| `run.py` | writes the case, meshes it and runs GeN-Foam (about 2-3 minutes) |
| `post.py` | the pressure-drop coefficient K against the analytical value, and the velocity profiles in `figures/` |
| `clean.py` | removes `case/` and `figures/` |


## How to run

    python run.py
    python post.py
    python clean.py


## Expected result

The result is the MHD pressure-drop coefficient K of Morozov (2026),
dp/dz = -(mu u0/a^2) K, from the pressure gradient that `meanVelocityForce`
prints in `case/log.GeN-Foam`. The analytical value at Ha = 1000 is K = 95860;
the tutorial gives K = 96780 (+0.96 %, mostly discretisation error; see the
README of the tutorial). `post.py` accepts K within 1.5 % of 95860, as the
`Alltest` of the tutorial.


## Same case as the tutorial

The case written by `case.py` has the same meshes, fields and dictionaries as
`tutorials/featureCases/2D_HuntFlow`: the same entries with the same values,
apart from formatting and comments, and these differences:

- entries that the API writes for every GeN-Foam case, and that this case
  does not read: in `controlDict`, `maxDeltaT`, `maxCo` (read only with
  `adjustTimeStep yes`), `maxPowerVariation` (neutronics) and `removeBaffles`
  (all regions `0`, the default); in `fvSchemes`, `d2dt2Schemes` and
  `fluxRequired { default false; }` (the default); in `regionsDict`, an empty
  `meshDeformation`; the file `constant/regionProperties`, which GeN-Foam does
  not read;
- `nMoles` in the `specie` dictionary of the tutorial's
  `thermophysicalProperties`: not read by OpenFOAM v2606;
- the tutorial's `system/fluidRegion/decomposeParDict`, used only for a
  parallel run. The API writes it, and runs in parallel, when
  `fluid.decomposeParDict.numberOfSubdomains` is larger than 1.

The test `../test_featureCases_MHD.py` checks this at the dictionary level,
and that the run gives K within the tolerance of the reference value and
within 0.1 % of the result of the tutorial.


## References

- J. C. R. Hunt, "Magnetohydrodynamic flow in rectangular ducts", Journal of
  Fluid Mechanics 21 (1965) 577-590, doi:10.1017/S0022112065000344.
- I. Morozov, *Magnetohydrodynamic Solver Development for Liquid Metal Fusion
  Blanket Simulation in foamForNuclear*, MSc thesis, ETH Zurich, 2026,
  section 4.1 and Table 4.1.
