# Mechanics verification suite

A group of solid-mechanics verification cases for the OFFBEAT structural
solver. Each sub-case compares OFFBEAT results against an analytical solution
or well-established reference.

| Sub-case | Reference |
|---|---|
| `beamBending` | Euler–Bernoulli beam deflection |
| `thickCylinderExpansion` | Lamé thick-cylinder pressure expansion |
| `plateHole` | Kirsch stress concentration around a circular hole |
| `multiMaterial` | Multi-material interface stress transfer |
| `contact/hertzContact` | Hertz contact pressure distribution |
| `contact/forceConservation` | Contact force conservation |
| `flangeTorsion` | Pipe held by a flange under torsion and thermal expansion (exact) |
| `volumeConservationLargeStrain` | Volume conservation under large-strain deformation |

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-mechanics-purple.svg)]()
