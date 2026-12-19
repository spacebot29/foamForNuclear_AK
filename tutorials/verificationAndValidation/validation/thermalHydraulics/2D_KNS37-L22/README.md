# 2D KNS37-L22

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-twoPhase-blue.svg)]()


## Description

This test-case is representative of the test L22 sodium boiling transient that
was performed at the KNS-37 facility at Karlsruhe in the 1980s. It involves a
single mock-up assembly with 37 electrically heated pins undergoing a ULOF,
with subsequent sodium boiling, two-phase flow excursion, power-off, and flow
restoration. For further details, refer to:

F. Huber and A. Kaiser and K. Mattes and W. Peppler, "Steady state and
transient sodium boiling experiments in a 37-pin bundle", Nuclear Engineering
and Design vol 100, pp. 377-386, 1987,
[https://www.sciencedirect.com/science/article/pii/0029549387900872](https://www.sciencedirect.com/science/article/pii/0029549387900872)

The computational models consists of a 2-D axial-symmetric wedge representative
of the assembly, while the pump ramp-down is represented via a time-dependent
inlet pressure boundary condition.

The simulation lasts 20s in the -2s to 18s range. The first 5s of simulation
serve the purpose of reaching a steady-state before the pump trip. Pump trip
occurs at 3s, and boiling starts at ~ 9.1s. Flow excursion occurs when the
vapour has radially expanded to occupy the entirety of the available cross-
sectional assembly area, and power is turned off at ~ 12.4s. After that,
the liquid-vapour mixture cools the bundle and condenses until the two-phase
flow ends at ~ 15s.

The plotting script `plot.py` is specific for this transient and allows to
visualize the time evolution of several quantities. To use it, you need to have
matplotlib installed, it works with any Python version >= 2.7. To launch it,
run

``` bash
python plot.py log.GeN-Foam
# or
python3 plot.py log.GeN-Foam
```

## Comparison with measurements

`Allrun` meshes the case, runs it and then runs `check.py`, which compares
the computed and measured values below (measured series digitised from
Huber et al. 1987, in `experimentalResults/`; times from the pump trip,
which is at 3 s in the simulation). The case passes when every check is
within its band.

| Quantity | Computed | Measured | Band |
|:---------|---------:|---------:|-----:|
| Inlet flow 2 s after the trip, normalised by its value at the trip | 0.543 | 0.538 | 0.03 |
| Inlet flow 4 s after the trip | 0.359 | 0.365 | 0.03 |
| Inlet flow 6 s after the trip | 0.263 | 0.263 | 0.03 |
| Start of boiling after the trip [s] | 6.11 | 6.26 (6.11 to 6.41) | 0.5 |
| First inlet flow reversal after the trip [s] | 9.35 to 9.39 | 9.49 | 0.5 |

The start of boiling is the first time with vapour in the bundle; the
measured value is the middle of the interval between the last zero and the
first non-zero measured vapour volume. The vapour volume and the axial
extent of the vapour (`totalVapourVolume.txt`, `centerlineVapourExtent.txt`,
`edgeVapourExtent.txt`) and the pressure (`p.txt`) are not compared: their
units and reference positions need the original paper. The flow reversal
moves between 9.35 and 9.39 s between runs of the same code written with 6
or 17 digits (the mesh and the fields read back differ in the last digits),
so that its band is much wider than this spread. Run time: about 8 min on
one core.
