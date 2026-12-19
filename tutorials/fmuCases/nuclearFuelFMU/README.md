# nuclearFuelFMU: fuel pins computed by an external model

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Multicode-FMI-red.svg)]()

Checks the power model `nuclearFuelFMU` (built with `Allwmake --fmi`) and its
exchanges with an external fuel model. The external model is a Python class,
`case/fuelModel.py`, loaded by the `FMUSimulator` function object in place of
an FMU: at the steady state it returns the heat flux at the surface of the
pins, `q'' = f q'''_fuel / a`, from the fuel power density `q'''_fuel` that
foamForNuclear sends, with `f` the fuel volume per unit cell volume
(`fuelFraction`) and `a` the volumetric area.

The channel is the one of the verification case
`thermalHydraulics/heatedChannelEnergyBalance`, turned along z (the axial
direction of the model): a structure of volume fraction 0.6 over
0.25 < z < 0.75 m heats a liquid entering at 500 K, with the power per unit
cell volume `cellPowerDensity = 6e7` W/m3, `fuelFraction 0.5` and
`volumetricArea 400`. It runs 36 variants (`test.py`):

| Variant | Setup | What it exercises |
|:--|:--|:--|
| heatFlux | one zone, one pin, Gaussian (epsilon (0 0 40)), heat flux from the model | the base |
| rhoCpdTdt | stored power as the only input (0) | heat flux from the stored power |
| both | both inputs, 90 % heat flux and 10 % stored power | both interpolated |
| krigingBoth | both, with kriging | kriging with both inputs |
| factor | both, the model returning 0.9 + 0.3 of the power | correction factor 1/1.2 |
| fraction | heatFlux with `fractionOfPowerFromNeutronics 0.5` | fraction in the heat and in the values sent |
| twoZones | heaterA: 3 pins, polyharmonic spline; heaterB: 1 pin, Gaussian | parameters per zone |
| ramp | power rising from 3e7 to 9e7 W/m3 along the zone | a non-uniform profile |
| powerOff | power switched off at 1e5 s | power-off criterion |
| relax | heatFlux with the four relaxation factors 0.5, to 4e5 s | relaxation once per exchange |
| restart | relax stopped at 1e5 s, restarted with other initial values | restart |
| fine | heatFlux on a mesh three times finer along z | interpolation between sampling points |
| faces | heatFlux with the 11 sampling points on cell faces, ends on the faces of the zone | choice of the cell of a point |
| tfuel | heatFlux with fuel and cladding temperatures from the model (900 + 100 z, 700 + 100 z K) | their interpolation |
| fuelLength | heatFlux with `fuelLength 0.5` (sampling length 0.45 m) | average sent = integral/fuelLength |
| xy | 2 x 2 cells in x-y, power tilted by quadrant, 4 pins at the column centres, Gaussian | interpolation in x-y |
| xyFace | xy mesh, one pin on the face between two columns | choice of the cell of a point on a face |
| lattice | xy with the pins given as a lattice (`xyPosLattice`) | lattice positions and the order of the ports (along y first) |
| uniformValue | heatFlux with the model returning one value per line | one value per line |
| rhoCpdTdtShare | the stored power as the only input, 0.25 of the power | heat flux from a stored power that is not 0 |
| parallel, factorParallel, facesParallel, parallelRestart | heatFlux, factor, faces and restart on 4 processors, slabs along z | parallel equals serial |
| xyParallelX, xyParallelXY, xyFaceParallel | xy and xyFace on 2 (along x) and 4 (along x and y) processors | parallel equals serial |
| restartProcs | relax stopped at 1e5 s in serial and restarted on 2 processors | restart on another number of processors |
| badEpsilon, badKriging, badPolyRow, badDuplicate, badEpsilonZ, badEpsilonNeg, badNoInput, badSingleAxial | twoZones with a Gaussian epsilon that does not separate the pins, an unknown kriging type, pins in a row with the polyharmonic spline, two pins at one position (kriging); heatFlux with epsilon (0 0 0) or (0 0 -40), without the heat flux input, or with one axial location | the construction stops |

Checks, at the steady state (tolerances in `test.py`):

- the power density sent to the model is the power of the pins per unit
  volume of fuel (`6e7/0.5 = 1.2e8` W/m3; half with the fraction 0.5), with
  its profile normalised to a unit integral along the line (trapezoidal);
- the power reaches the liquid: `T_out - T_in = P/(m_dot c_p) = 18.75` K, as
  in heatedChannelEnergyBalance (90 % in both, 75 % with the factor, 50 %
  with the fraction, 0 after power off), and the powers printed for each
  zone equal its power (`P = 3e5` W; 1.5e5 W per zone in twoZones);
- in each heated cell the surface temperature is `T_s = T + q''/H`, and the
  temperatures sent to the model satisfy `T_struct - T_fluid = q''/H`;
- in xy each pin receives the power of its column, and the pin of xyFace
  that of the column of high x; in tfuel the fuel and cladding temperatures
  of the cells are those returned;
- the parallel runs equal their serial runs (fields and values sent), and
  restart, parallelRestart and restartProcs equal relax, also at the first
  exchange after the restart (the model returns the same values at every
  exchange, so that the restart of the values received, one exchange late,
  does not show);
- at the first exchange of relax the values sent are 0.5 times those of
  heatFlux plus 0.5 times the initial ones;
- the bad inputs stop at the construction with their message.

The runs agree with the references within 5.3e-11 where the sampling points
are the cell centres (6e-8 in xy and lattice, where the Gaussian matrix of
the 40 sampling points has a condition number of 1.9e9); in fine and faces the
interpolation between sampling points moves the power by 1.6e-4 and 5e-5.
Parallel runs equal serial ones within 1e-13.

## Run

```bash
./Allclean
./Allrun
```

Needs the FMI build and the Python package `FMU4FOAM`. The 36 runs take
about 40 s.
