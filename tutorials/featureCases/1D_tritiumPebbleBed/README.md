# 1D Tritium Release from a Pebble Bed into a Purge Gas

Tags: [![badge](https://img.shields.io/badge/TritiumTransport-tritiumTransport-blue.svg)]()


## Description

A helium purge gas flows through a 0.2 m long bed of lithium ceramic
pebbles at 700 K, solved by the `tritiumTransport` solver. The pebbles,
1 mm in diameter, fill 63 % of the bed (`volumeFraction 0.63` of the
`pebbleBed` sub-scale structure of the cell zone `breeder`), so the gas
fills the fraction alpha = 0.37 of the cells. The pebbles breed tritium,
1e18 atoms per m3 of pebble and per second, uniformly (the field
`0/purgeGas/tritiumSource.breeder`, which a neutronics region would map in
a coupled case). The tritium diffuses out of every pebble (each resolved
along its radius in 20 cells), crosses the mass transfer film of the gas
(Wakao and Funazkri correlation) and is carried by the gas to the outlet.

The velocity of the gas is the uniform field `0/purgeGas/U`, 0.1 m/s, the
interstitial velocity, as it would be mapped from a porous
thermal-hydraulics region; the gas carries the flux alpha U.

The gas holds tritium as molecules of an ideal gas, C = 2 p/(kB T): the
region follows Henry's law with K = 2/(kB T) = 2.0694e20 1/m3/Pa at 700 K,
while the pebble material follows Sieverts' law. The surface between the
two laws is solved exactly by the pebble model.

The inlet gas is clean (`fixedValue` 0); the outlet is `zeroGradient`.
Decay is off, so that the balance at steady state is exact.


## How to run

Use `./Allclean` to remove previous results, if any. Use `./Allrun` to run
the case; it is written in `pebbleBed`, with the solver log in
`pebbleBed/log.GeN-Foam`. The solver writes the tritium balance of every
time step (gas inventory, flux through the inlet and the outlet, release
from the pebbles `into_breeder`, negative, and their inventory
`inventory_breeder`, balance error) to
`pebbleBed/postProcessing/purgeGas/0/tritiumBalance.dat`.

`./Alltest` runs the case and checks the steady state: the release from
the pebbles and the tritium leaving the channel (outlet, plus the small
diffusive loss through the inlet) both equal the tritium bred,
0.63 x 1e18 x 0.2 = 1.26e17 atoms/s, within 0.1 %, and the balance error
stays below 1e-6. The results are written to `test.out`.


## Results

The release is within 0.1 % of its steady value after 25000 s (the
pebbles empty with the time constant R^2/(pi^2 D), about 2500 s). At steady state
the release and the outflow equal the tritium bred to the digits printed;
the outlet gas holds 3.4e18 atoms/m3, a tritium partial pressure of
0.016 Pa, and the pebbles hold 3.2e20 atoms. The balance error stays below
1e-11.
