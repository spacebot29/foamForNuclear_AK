# Generic PWR fuel rod — 2D r–θ

The 2D r–θ counterpart to the 1D tutorial (`generic_pwr_1D`).
Most physical models, boundary conditions, and operating assumptions are
identical. The geometry (pellet-disc cross-section), mesh (generated
externally with Salome), and mechanical formulation (plane stress instead of
modified plane strain) are the only differences.

The main purpose of this case is to illustrate:

- The use of externally generated meshes
- The impact of a different mechanical assumption on circumferential stress
  and temperature distributions within the pellet

```{warning}
This case requires an externally generated mesh (`PelletDiscCoarser.unv`).
Run `ideasUnvToFoam` and the scaling and translation steps described below
before launching the solver.
```

---

## Geometry and mesh

This case uses a single pellet disc to represent a transverse cross-section of
the fuel rod.

- 2D r–θ geometry with no axial resolution
- A single fuel disc without explicit axial extent
- Circumferential discretization enabled

Mesh generation:

- Generated externally using **Salome**; file: `PelletDiscCoarser.unv`
- Imported with `ideasUnvToFoam`
- Scaled from metres to millimetres and translated to the rod mid-height

The fuel and cladding radii differ slightly from those in the 1D case. This
difference is reflected in the relocation model parameters (`GapCold`,
`DiamCold`).

---

## Physics included

### Thermal

Thermal conduction is modelled in the fuel and cladding over the 2D r–θ
domain. Boundary conditions and thermal histories are the same as in the 1D
case.

### Mechanics

Solid mechanics is solved in **plane stress** over the pellet disc.

Key differences from the 1D case:

- Plane stress formulation instead of modified plane strain
- Circumferential stress variations resolved explicitly

Fuel models:

- Relocation model (FRAPCON-type) with updated geometric parameters
  (`GapCold`, `DiamCold`) that reflect the slightly different rod radius
- Densification: resintering density change of 0.3 instead of 1.0 in the 1D
  case

Cladding: von Mises plasticity with irradiation creep, as in the 1D case.

### Gap gas

Gap gas pressure is treated identically to that in the 1D case.

### Neutronics and burnup

These are identical to those in the 1D case, including the power input and
burnup-dependent quantities.

### Heat source (LHGR)

The time-dependent LHGR history and axial power normalization are the same as
in the 1D case. Power is applied uniformly over the pellet disc, while radial
shaping is still derived from burnup.

### Fast flux

The time-dependent fast-flux history is the same as in the 1D case and drives
irradiation-dependent material behaviour.

### Fission gas release

Fission gas release is computed through the same SCIANTIX interface and
configuration as in the 1D case.

---

## Materials

**Fuel (UO₂):** The grain radius and enrichment are the same as in the 1D
case. The densification amplitude is reduced, and the relocation geometry is
updated.

**Cladding (Zircaloy):** Constitutive behaviour is identical to that in the 1D
case.

---

## Time control

The time-integration settings are the same as in the 1D case, enabling direct
comparison of 1D and 2D results under identical operating conditions.

---

## Expected outputs

This case produces the same classes of diagnostic quantities as the 1D case,
adapted to the 2D geometry:

- Temperature and stress fields over the pellet disc
- Circumferential stress variations
- Gap-related quantities when contact occurs
- Burnup and fission gas release indicators

This case is particularly useful for assessing azimuthal variations that
cannot be captured in a 1D formulation.

---

## Scope

**Good for:** Demonstrating 2D r–θ thermo-mechanics; assessing circumferential
stress and temperature variations; comparing plane stress and modified plane
strain assumptions; and verifying consistency between 1D and 2D formulations.

**Not intended for:** Full 3D fuel rod simulations; licensing-grade
predictions; or detailed axial behaviour and end effects.

---

## How to run

```bash
ideasUnvToFoam PelletDiscCoarser.unv
# ESI syntax:
transformPoints -scale    "(0.001 0.001 0.001)"
transformPoints -translate "(0.0 0.0 1.5)"
# Foundation syntax: replace -scale/-translate flags with key=value form
changeDictionary
offbeat
```

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-thermoMechanics-purple.svg)]()