# 1D Tritium Permeation Through a Wall

Tags: [![badge](https://img.shields.io/badge/TritiumTransport-tritiumTransport-blue.svg)]()


## Description

Hydrogen-isotope permeation through a 1 mm steel-like wall at 600 K, solved
by the `tritiumTransport` solver. The wall holds one type of trap. The same
wall (`rootCase`) is run six times, each case changing one option:

-   `sieverts`: gas at 10 Pa upstream, vacuum downstream, `sieverts`
    condition on both faces. The traps are far from saturation and in local
    equilibrium with the lattice, so the downstream flux has an analytical
    solution with the effective diffusivity D/(1 + k n/p);

-   `recombination`: finite recombination to vacuum downstream
    (`recombination`, Kr0 = 1e-26 m4/s), so the release is limited by the
    surface;

-   `enclosure`: the upstream gas is a closed volume of 1 L per m2 of wall
    at 300 K, initially at 10 Pa, whose pressure falls as the wall takes up
    the gas;

-   `kineticSurface`: the upstream surface has its own population of
    adsorbed atoms (`kineticSurface`), with the same equilibrium solubility
    as the other cases but a slow adsorption;

-   `implantation`: no gas; a plasma implants 1e19 atoms/m2/s at a depth of
    10 nm, most of which recombines back upstream. Displacement damage
    (1e-6 dpa/s, `0/wall/damageRate`) creates a second trap type during the
    run. The mesh is refined towards the plasma-facing surface;

-   `soret`: the temperature falls linearly from 700 K upstream to 500 K
    downstream (`0/wall/T`, set with `setExprFields`), and the heat of
    transport (0.3 eV) adds thermal diffusion.

The files that differ from `rootCase` are in `dictionaries/<case>`.


## How to run

Use `./Allclean` to remove previous results, if any. Use `./Allrun` to run
all the cases; each case is written in its own directory, with the solver
log in `<case>/log.GeN-Foam`. The solver writes the tritium balance of every
time step (inventories, sources, flux through each patch, gas pressure,
balance error) to `<case>/postProcessing/wall/0/tritiumBalance.dat`.

`./Alltest` runs the cases and checks them: the downstream flux of the
`sieverts` case against the analytical solution at six times (within 1 % of
the steady flux), and the tritium balance error of every case. Both tables
are written to `test.out`.


## Results

The `sieverts` case matches the analytical flux within 0.2 % of the steady
flux at the six times checked by `Alltest`. With respect to it, the flux at
the end of the run is 0.45 times as large with recombination downstream,
0.58 times with the closed gas volume (still falling), 0.85 times with the
kinetic surface, 2.2 times with the temperature gradient and 35 times under
plasma implantation. The balance error stays below 1e-9 in all the cases.
