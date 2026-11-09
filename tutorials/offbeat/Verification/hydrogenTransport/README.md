# Hydrogen transport verification suite

Verification and validation cases for hydrogen in Zircaloy cladding with the
hydride nucleation-growth-dissolution model (`elementTransport` solver
`HNGD`): diffusion, thermal diffusion (Soret), precipitation and dissolution
of hydrides, hydrogen entering through the outer surface, and stress-driven
hydride reorientation. `test.py` in each folder prints the errors and
`Test passed` or `Test failed`.

| Sub-case | What is checked | Reference | OFFBEAT result |
|---|---|---|---|
| `heatingCooling` | 200 wt.ppm, cooling 650 → 300 K at 100 to 0.1 K/min | TSSd/TSSp at the end of each heating/cooling; Passelaigue et al. (2021) | Css on TSSd within 0.06% |
| `hydrideOvershoot` | 1000 s time step on a 1D bar: dissolution limited to the hydrides present | equilibrium Css = TSSd; 10 s step run | 0.11 wt.ppm from the 10 s step |
| `hydrideReorientation` | Desquines law for hoop stresses 0.8–299 MPa in one run, cooling, reheat and second cooling | Desquines law summed over the precipitation history | 1e-9 wt.ppm in the probe cell |
| `hydrogenIngress` | fixed ingress rate on the outer surface of a 1D rodlet, 1000 days | mass balance, 200 wt.ppm | 0.0003% |
| `hydrogenUptake` | pickup of 20% of the hydrogen from oxidation (`oxidePickupFraction`) | mass balance from the final oxide thickness | 0.015% |
| `laCroixBenchmark` | repeated heating/cooling of a 254 wt.ppm sheet | Lacroix experiment | RMS 8.9 wt.ppm |
| `sawatzky` | 64 wt.ppm in a 157–454 °C gradient for 41 days | Sawatzky approximate solution | heat of transport fitted within 0.7% |

Options of the hydrogen models are documented in the YAML files next to the
sources in `src/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport`.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-hydrogen-purple.svg)]()
