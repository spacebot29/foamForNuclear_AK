# Vynnycky Conjugate Heat Transfer (CHT) Benchmark

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/ThermalMechanics-extendedThermoMechanics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-chtLoop-orange.svg)]()

## Description

The **Vynnycky et al. CHT benchmark** is a canonical problem for validating conjugate heat transfer solvers. It is based on the following study:

> Vynnycky M., Kimura S., Kanev K., Pop I. (1998) *Forced convection heat transfer from a flat plate: the conjugate problem*. Int. J. Heat Mass Transfer, 41(1), 45–59.

The problem consists of steady forced convection over a flat plate of finite thickness. Heat is conducted through the solid and removed by the fluid flow. The coupling between conduction in the plate and convection in the fluid makes this problem well suited for verifying CHT implementations.

In this case, the replicated configuration corresponds to:

- Reynolds number: $Re = 10^4$
- Prandtl number: $Pr = 10^{-2}$
- Fluid thermal conductivity: $k_f = 5\ \mathrm{W\,m^{-1}\,K^{-1}}$
- Plate aspect ratio: $\frac{L_s}{L_f} = 0.25$

---

## Geometry

The geometry consists of:

- A flat plate with thickness $L_s$ and length $L_f$
- A fluid domain with height $H$ and length $L_d$, containing the plate
- Flow aligned with the plate in a parallel-flow configuration

| Parameter        | Symbol | Value | Unit |
|------------------|--------|-------|------|
| Plate length     | $L_f$  | 1.0   | m    |
| Plate thickness  | $L_s$  | 0.25  | m    |
| Domain height    | $H$    | 1.0   | m    |
| Domain length    | $L_d$  | 3.0   | m    |

The mesh was generated using the `blockMeshDict` files available in the `multiRegionFoam` git repository:

https://github.com/hmarschall/multiRegionFoam/tree/dev/tutorials/conjugateHeatTransfer/flowOverHeatedPlate

---

## Material Properties

| Property                   | Symbol    | Fluid Value             | Solid Value | Unit    |
|----------------------------|-----------|-------------------------|-------------|---------|
| Density                    | $\rho$    | 1.0                     | 1.0         | kg/m³   |
| Specific heat capacity     | $c_p$     | 500                     | 100         | kJ/kg/K |
| Thermal conductivity       | $k$       | 5                       | 100         | W/m/K   |
| Kinematic viscosity        | $\nu$     | $1.0 \times 10^{-4}$    | —           | m²/s    |
| Prandtl number             | $Pr$      | $10^{-2}$               | —           | —       |

---

## Boundary & Initial Conditions

- **Inlet:** A uniform velocity profile, $U_\infty = 1\ \mathrm{m/s}$, is prescribed such that  
  $Re = \frac{U_\infty L_f}{\nu} = 10^4$  
  with a uniform fluid temperature $T_\infty$.

- **Plate top surface (fluid–solid interface):**
  - Coupled CHT:
    $-k_f \left.\frac{\partial T_f}{\partial y}\right|_{\text{interface}} = -k_s \left.\frac{\partial T_s}{\partial y}\right|_{\text{interface}}$
  - Temperature continuity:
    $T_f|_{\text{interface}} = T_s|_{\text{interface}}$

- **Plate bottom surface:** Dirichlet BC,  
  $T_s = 310\ \mathrm{K}$

- **Plate left and right surfaces:** Adiabatic BC,  
  $\frac{\partial T_s}{\partial y} = 0$

- **Outlet:** Zero-gradient conditions for velocity and temperature, with a fixed reference pressure.

- **Walls:** No-slip velocity and an adiabatic temperature boundary condition.

---

## Folder Structure and Coupling Strategies

This benchmark case is provided in **two alternative subfolders**, showcasing two different approaches to fluid–solid thermal coupling:

### 1. `CHTLoop`

In this folder, coupling is handled using the **FFN** feature of `CHTLoop`. This approach provides:

- A **simplified input deck** with reduced boundary-condition complexity
- A **dedicated interface residual**, computed from the temperature mismatch across the coupling interface. This provides a more physically meaningful convergence criterion than the classical Picard-loop residual.

### 2. `boundaryCoupling`

In this folder, coupling is implemented using the **traditional OpenFOAM boundary-condition approach**, relying on standard mapped boundary conditions.

---

## Comparison of the Two Approaches

Both coupling strategies are **theoretically equivalent** and yield **identical results** for this benchmark problem.

The main differences are:

- **Input complexity:** `CHTLoop` requires a simpler and more compact setup.
- **Residual control:** `CHTLoop` monitors a **physics-based interface residual**, whereas the classical approach relies on a **Picard-loop residual**, defined as the maximum residual across all solved fields.

---

## Geometry Illustration

![Geometry](images/2D_flowOverHeatedPlate_geometry.png)