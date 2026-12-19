# Gap volume in parallel

Verifies that a fuel rod with a gap gives the same gap-gas results on 4
processors as in serial, and that the face lists of `gapContact`,
`hydrogenIngress` and `convectiveHTC` survive the decomposition and the
reconstruction of their fields.

The fuel rod is the one of [gapVolumeHeatedFuel](../gapVolumeHeatedFuel/README.md)
(2D r-z, fuel, cladding, gap and top and bottom plena, fuel surface heated
from 293 to 500 K in 1 s), copied by `Allrun`, with the bottom ends of the
fuel and of the cladding fixed axially. With every boundary free of traction
the axial position of the fuel column is not determined, and serial and
parallel runs settle on different positions (the two plena then differ by
1e-2 with the same total). A serial run to 0.5 s is continued to 1 s in
serial and on 4 processors (four slabs along the pin axis). This is done twice: with
the AMI of the gap updated with the displacement (`updateAMI true`, as in
gapVolumeHeatedFuel) and with the AMI built once on the mesh
(`updateAMI false`).

Checks:

- for both, the gap volume, the top and bottom plenum volumes and the gas
  pressure of the parallel run equal those of the serial run within a
  relative 1e-4 (the logs print 6 digits, and the two runs differ by a few
  1e-6);
- with the AMI updated, their sum equals the volume expected in
  gapVolumeHeatedFuel, `1.37734E-07 m^3` (0.1% tolerance);
- the parallel runs end within 10 minutes each (a few seconds on an idle
  machine): processors that make different numbers of reductions hang
  instead of stopping;
- in a copy of the case that is decomposed and reconstructed but not run
  (folder `mapping`, OFFBEAT loaded), with one value per face in
  `interfaceP`, `slip` and `frictionTraction` of `gapContact` on the gap
  patches, in `ingressRate` of `hydrogenIngress` on the cladding surface of a
  field `Css`, and in `h` and `T0` of `convectiveHTC` on the cladding surface
  of `T`: every list of the processor fields has the length of its patch, and
  `reconstructPar` gives back the original lists.

Not checked: the gas pressure is not applied to the fuel and cladding
surfaces in this rod (`pressure 0` in their conditions), so the case compares
the gap-gas quantities and not their effect on the deformation; the mapping
of the lists by `autoMap`, used when the mesh changes during a run, is not
exercised; other boundary conditions with face lists are not decomposed.

The parallel runs start from a time written by the serial run, which carries
`uniform/gapGas`; the processor directories of the initial time have no gap
gas file, and the `Frapcon` gap gas model needs one.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-gapGeometry-purple.svg)]() [![badge](https://img.shields.io/badge/OFFBEAT-parallel-purple.svg)]()
