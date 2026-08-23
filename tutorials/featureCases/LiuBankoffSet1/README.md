# Liu-Bankoff Set 1

This feature case reproduces Set 1 of the vertical air-water bubbly-flow
experiments of Liu and Bankoff and is used to assess the Euler-Euler
interfacial-momentum models implemented in GeN-Foam.

## Operating conditions

- Test-section inner diameter: 0.0381 m
- Liquid superficial velocity: 0.376 m/s
- Gas superficial velocity: 0.027 m/s
- Mean inlet gas volume fraction: 0.0407
- Bubble diameter: 0.002678 m
- Comparison plane: L/D = 36
- Continuous phase: water
- Dispersed phase: air
- Phase change: disabled

The computational domain is a quarter pipe with symmetry boundary
conditions on the two symmetry planes.

## Interfacial momentum models

The case uses:

- Tomiyama slightly-contaminated bubble drag
- standard dispersed-phase drag formulation
- Shaver-Podowski near-wall lift damping with Cl0 = 0.025
- logarithmic turbulent dispersion

Wall lubrication is disabled in this baseline case.

## Running

The case is configured for 8 MPI ranks:

    ./Allrun

To remove generated solution fields, processor directories,
post-processing data, and logs:

    ./Allclean

The mesh is provided with the tutorial.

## Validation

Radial profiles are compared at L/D = 36 for:

- gas axial velocity
- liquid axial velocity
- gas volume fraction

Experimental profiles in
`validation/experimentalProfiles_digitized.csv` were digitized from the
published comparison and are not the original raw experimental dataset.

The bundled file
`validation/referenceCFDProfile_t4_LD36.csv` contains the reference
simulation profile at t = 4 s.

Running

    python3 validation/plotComparison.py

computes bias, MAE, RMSE, and maximum absolute error and generates the
comparison plots.

If a new simulation has been run and sampled with
`LiuBankoffLD36`, the script automatically uses the newly generated
sampling data. Otherwise it uses the bundled reference CFD profile.

## Notes

The supplied validation data are intended to reproduce the published
profile comparison. Digitization uncertainty is retained explicitly in
the experimental-data file.

## Reference

R. Sugrue, B. Magolan, N. Lubchenko, E. Baglietto,
"Assessment of a simplified set of momentum closure relations for low
volume fraction regimes in STAR-CCM+ and OpenFOAM,"
Annals of Nuclear Energy 110 (2017) 79-87.
https://doi.org/10.1016/j.anucene.2017.05.059

The experimental profiles distributed with this tutorial were digitized
from the Set 1 comparison reported in this publication, which uses the
Liu and Bankoff experimental database.
