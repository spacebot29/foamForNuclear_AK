# Mechanics verification suite

This suite contains solid-mechanics verification cases for the OFFBEAT structural
solver. Each case compares OFFBEAT results with an analytical solution or a
well-established reference.

| Sub-case | Reference |
|---|---|
| `beamBending` | Euler–Bernoulli beam deflection |
| `thickCylinderExpansion` | Lamé thick-cylinder pressure expansion |
| `plateHole` | Kirsch stress concentration around a circular hole |
| `multiMaterial` | Multi-material interface stress transfer |
| `contact/hertzContact` | Hertz contact pressure distribution |
| `contact/forceConservation` | Contact force conservation |
| `volumeConservationLargeStrain` | Volume conservation under large-strain deformation |

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-mechanics-purple.svg)]()