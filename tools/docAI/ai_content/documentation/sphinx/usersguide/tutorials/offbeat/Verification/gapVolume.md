# Gap volume

Verifies OFFBEAT's fuel-clad gap volume calculation (gap plus top and bottom
plenums) against a precomputed reference volume for a fixed, unheated
2D r-z geometry. The three volume contributions logged by `offbeat` are
summed and checked against the reference value of `1.44042E-07 m^3` with a
0.1% tolerance, and against the last known-good snapshot with a 0.05%
tolerance.

See also [gapVolume1D](../gapVolume1D/README.md),
[gapVolumeHeatedFuel](../gapVolumeHeatedFuel/README.md), and
[gapVolumeHeatedFuel1D](../gapVolumeHeatedFuel1D/README.md) for the 1D and
heated-fuel variants of this check.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-gapGeometry-purple.svg)]()