# Hron–Turek FSI3 Benchmark

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-rhoPimpleFoam-blue.svg)]() [![badge](https://img.shields.io/badge/ThermalMechanics-extendedThermoMechanics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-fsiLoop-orange.svg)]()


## Overview

The Hron–Turek benchmark is a classical two-dimensional fluid–structure interaction (FSI) test. It consists of laminar, incompressible flow through a channel past a rigid circular cylinder, with an elastic rectangular beam attached to the downstream side of the cylinder.

The **FSI3** variant is the most demanding of the series. It targets strong added-mass coupling and large-amplitude, self-excited oscillations of the flexible beam. It is therefore a standard test for validating partitioned and monolithic FSI solvers.


## Geometry

- **Channel length:** \(L = 2.5\) m.
- **Channel height:** \(H = 0.41\) m.
- **Cylinder center (from the lower-left corner):** \((0.2, 0.2)\) m.
- **Cylinder radius:** \(r = 0.05\) m.
- **Elastic beam (attached to the cylinder):**
  - **Length:** \(l = 0.35\) m.
  - **Thickness:** \(h = 0.02\) m.
  - **Right-bottom corner of the undeformed beam:** \((0.6, 0.19)\) m.
- **Reference point on the beam tip:** \(A(0) = (0.6, 0.2)\) m.

The geometry was generated using `blockMesh`. The `blockMeshDict` files were taken from the [public solids4Foam repository](https://www.solids4foam.com/tutorials/more-tutorials/fluid-solid-interaction/HronTurekFsi3.html).

![FSI3 Geometry](images/2D_HronTurekFSI3_problemGeometry.png)


## Governing Equations

- **Fluid:** Incompressible Newtonian flow governed by the laminar Navier–Stokes equations.
- **Solid:** Compressible elastic material using the Saint-Venant–Kirchhoff model.
- **FSI interface:** No-slip velocity continuity and traction equilibrium.


## Boundary & Initial Conditions

- **Inlet (\(x = 0\)):** Parabolic velocity profile with mean velocity \(\bar{U}\) and maximum velocity \(1.5\bar{U}\):
  \(v_{\text{in}}(y) = 1.5\,\bar{U}\ \frac{y(H-y)}{(H/2)^2}\).
  The inlet velocity is smoothly ramped from zero during the first 2 seconds:
  \(v(t) = v_{\text{in}} \cdot \frac{1 - \cos\left(\frac{\pi}{2}t\right)}{2}, \quad t < 2\ \text{s}\).
- **Walls (top and bottom):** No-slip.
- **Cylinder surface:** Rigid, no-slip boundary.
- **Beam root:** Clamped to the cylinder.
- **Outlet (\(x = L\)):** Zero-mean pressure, with the reference pressure specified at the outlet.


## Material Properties

|            Parameter             | Value (FSI3) |   Units    |
| :------------------------------: | :----------: | :--------: |
|    Fluid density, \(\rho_f\)     |     1000     | kg/m$^3$ |
|    Fluid viscosity, \(\nu_f\)    |     0.001    | m$^2$/s |
| Mean inlet velocity, \(\bar{u}\) |      2       |    m/s     |
|    Solid density, \(\rho_s\)     |     1000     | kg/m$^3$ |
|  Solid Young's modulus, \(E_s\)  |     5.6      |    MPa     |
| Solid Poisson's ratio, \(\nu_s\) |     0.4      |            |


## Numerical Guidelines

- **Inlet ramp:** Use a cosine ramp during the first 2 seconds to avoid transients.
- **Time step:** Use \(\Delta t \approx 10^{-3}\) s and refine it as needed.
- **Mesh:** Refine the mesh near the cylinder–beam interface.
- **Coupling:** For partitioned solvers, use acceleration or relaxation to manage the strong added-mass effect.

## Expected Results

The parameters used to benchmark the results are the horizontal and vertical displacement histories of the beam tip, together with the dominant oscillation frequency.

|           Parameter           |    foamForNuclear      | Expected Results [1] |
| :---------------------------: | :--------------------: | :------------------: |
| \(u_x\) in mm |  −2.67 ± 2.59 [10.81]  | −2.69 ± 2.53 [10.9]  |
| \(u_y\) in mm |  1.53 ± 33.45 [5.38]   |  1.48 ± 34.38 [5.3]  |


## How to run

To run the case, launch the `Allrun` script with `./Allrun`. Because the solid undergoes large deformations, convergence is relatively slow and requires strong under-relaxation of the FSI coupling (0.05). The case takes approximately 15 hours to converge. Domain decomposition does not improve the runtime because the mesh is relatively small.

The solid-body oscillations become nearly steady after 4 seconds. Therefore, the computation time can be halved by simulating until 4 seconds instead of 6 seconds. Future work will focus on accelerating the convergence of tightly coupled FSI problems such as this one.


## Reference

S. Turek & J. Hron — *Proposal for numerical benchmarking of fluid–structure interaction between an elastic object and laminar incompressible flow* (2006)