# Gap volume

Verifies OFFBEAT's fuel-clad gap volume calculation (gap + top/bottom
plenum) against a pre-computed reference volume for a fixed, unheated
geometry (2D r-z). The three volume contributions logged by `offbeat` are
summed and checked against the reference `1.44042E-07 m^3` (0.1% tolerance)
and against the last known-good snapshot (0.05% tolerance).

See also [gapVolume1D](../gapVolume1D/README.md),
[gapVolumeHeatedFuel](../gapVolumeHeatedFuel/README.md), and
[gapVolumeHeatedFuel1D](../gapVolumeHeatedFuel1D/README.md) for the 1D and
heated-fuel variants of this same check.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-gapGeometry-purple.svg)]()
