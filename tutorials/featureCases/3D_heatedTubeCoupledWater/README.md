# 3D heated tube coupled to a 1-D water channel

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-twoPhase-blue.svg)]() [![badge](https://img.shields.io/badge/ThermalMechanics-extendedThermoMechanics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-picardLoop-orange.svg)]()

## Description

A heated tube resolved in 3-D, cooled by water solved on a coarse 1-D mesh, coupled by the boundary condition `porousStructureCoupledTemperature`.

- **Tube** (region `tube`, OFFBEAT `extendedThermoMechanics`, thermal only):
  - inner radius 4 mm, outer radius 5.25 mm (the inner tube of the double-walled tubes of the WCLL breeding blanket), length 0.5 m;
  - EUROFER-like constants (k = 30 W/m/K);
  - uniform heat source of 2.08e8 W/m³, about 0.30 MW/m² at the inner surface;
  - outer surface and ends adiabatic.
- **Water** (region `water`, `twoPhase`):
  - a channel with the area of the tube, meshed with one cell across and 50 along;
  - slip walls;
  - the closures of the tutorial `1D_CHF/imposedTemperature`: Dittus–Boelter forced convection, nucleate and subcooled boiling;
  - water properties at 15.5 MPa: the liquid fitted on the isobar from 560 K to saturation (IAPWS-IF97), the vapour with the properties of saturated steam, its density at saturation (`perfectFluid`: 102 kg/m³, where a perfect gas gives 54) and a reference enthalpy that makes h_v − h_l at saturation equal to the latent heat of the `water` model;
  - 2 m/s, 568.15 K at the inlet, 15.5 MPa.
- **The wall of the channel** is a structure of the water with a `fixedPower` power model: its wetted area per volume is `volumetricArea` 4/D, and `volumeFraction` 1 only sets a fictitious heat capacity, large enough for boiling (see Notes).
- **The coupled condition** is set on the inner surface of the tube:
  - each face of the tube samples the nearest water cell and takes from it the heat transfer coefficient and the temperature of the water (Robin condition);
  - after each evaluation, it gives the heat that leaves the faces to the structure of that cell, as its power;
  - the water computes the wall temperature with its own closures, so boiling at the wall is represented.
- **Coupling loop:** `picardLoop` with 2 sweeps per time step, run to 12 s (steady state).

## Checks (`Alltest`, `checkResults.py`)

| Check | Tolerance | Result |
|---|---|---|
| Heat into the water against the heat generated in the tube | 1e-3 | 3.9e-7 |
| Area-average face temperature of the tube against the structure temperature of the water cell | 1e-3 K | 1.7e-5 K |
| Heat transfer coefficient of the water against Dittus–Boelter at the local state | 1e-6 | 1.6e-8 |

Run time: 1–2 min on one core.

## Notes

- The flow is single-phase in this tutorial (wall about 15 K above the water, well below saturation). The condition was also verified with subcooled boiling: the coupled solution equals that of the stand-alone water with the same power, to 1e-6 K in wall temperature.
- **Boiling:** the water updates the structure temperature with the heat transfer coefficient of its previous PIMPLE iteration. In nucleate boiling the wall heat flux rises steeply with the wall temperature (about 5e5 W/m²/K at 0.3 MW/m² and 15.5 MPa), and this converges only if `volumeFraction` ρ c_p/Δt of the structure exceeds about `volumetricArea` dq/dT_w:
  - here, `volumeFraction` 0.1 gives a cycle of two PIMPLE iterations (`PIMPLE: not converged` at every step), which looks steady in the written fields because each step has an even number of iterations;
  - `volumeFraction` 1 converges. Check the log.
- With a small `volumeFraction` (0.01), the wall temperature can overshoot past the temperature of the critical heat flux in the first iterations, and the closures then stay on the film-boiling branch.
