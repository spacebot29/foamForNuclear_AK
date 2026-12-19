# Mechanics verification suite

A group of solid-mechanics verification cases for the OFFBEAT structural
solver. Each sub-case compares OFFBEAT results against an analytical solution
or well-established reference.

| Sub-case | Reference |
|---|---|
| `beamBending` | Euler–Bernoulli beam deflection |
| `thickCylinderExpansion` | Lamé thick-cylinder pressure expansion |
| `plateHole` | Kirsch stress concentration around a circular hole |
| `multiMaterial` | Multi-material interface stress transfer; non-orthogonal correction under `modifiedPlaneStrain` (`skewBlockPlaneStrain`, uniform stress, exact) |
| `contact/hertzContact` | Hertz contact pressure distribution |
| `contact/forceConservation` | Contact force conservation |
| `flangeTorsion` | Pipe held by a flange under torsion and thermal expansion (exact) |
| `volumeConservationLargeStrain` | Volume conservation under large-strain deformation |
| `smearedCracking/uniaxialTension` | Smeared crack stress–strain curve and fracture energy in uniaxial tension |
| `smearedCracking/multipleCracks` | Two orthogonal smeared cracks, fixed crack frame, shear retention and closure |
| `smearedCracking/meshObjectivity` | Bar with a softening crack on 4, 8 and 16 cells: same response and dissipated energy |
| `smearedCracking/snapBack` | Cell wider than the snap-back limit: lowered cracking stress and abrupt softening |
| `smearedCracking/weibull` | Weibull cracking stress per cell, same field in serial and parallel |
| `smearedCracking/pelletDisk` | Radial cracks in a heated pellet disk: cracking onset, crack count, discrete vs smeared (1D) cracks |
| `mazars/tensionCompression` | Mazars μ model on the tension–compression path of Mazars et al. (2015), concrete parameters |
| `mazars/multiaxial` | Mazars μ model with UO2 parameters on a multiaxial strain path, boundary face consistency |

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-mechanics-purple.svg)]()
