# Porosity/gas-element transport verification

This test verifies OFFBEAT's porosity and gas-element transport solver by
comparing the computed radial porosity profile with an analytical reference at
two times (`t = 180 s` and `t = 360 s`). The comparison is performed for both
the `bounded` and `unbounded` advection-term formulations of
`elementTransportOptions`. The metric is the percentage root-mean-square
deviation (PRD) between the OFFBEAT and analytical profiles.

Each of the four PRD values is checked against a physically motivated ceiling
of 1% and against the last known-good snapshot, with a tolerance of 0.001
percentage points. No author-defined acceptance threshold existed for these
tests originally.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-gasTransport-purple.svg)]()