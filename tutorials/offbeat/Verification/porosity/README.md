# Porosity / gas element transport verification

Verifies OFFBEAT's porosity/gas element transport solver by comparing the
computed radial porosity profile against an analytical reference at two
times (t=180s, t=360s), for both the `bounded` and `unbounded` advection
term formulations of `elementTransportOptions`. The metric is the
percentage root-mean-square deviation (PRD) between OFFBEAT and the
analytical profile.

Checks each of the four PRD values against a physically-set ceiling (1%)
and against the last known-good snapshot (0.001 percentage points), since
no author-set acceptance threshold existed for these originally.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-gasTransport-purple.svg)]()
