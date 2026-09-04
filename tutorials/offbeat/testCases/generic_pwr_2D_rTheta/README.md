# Generic PWR fuel rod — 2D r–θ

The 2D r–θ counterpart of the 1D tutorial (`generic_pwr_1D`).
Most physical models, boundary conditions, and operating assumptions are
identical. Only the geometry (pellet disc cross-section), mesh (externally
generated with Salome), and mechanical formulation (plane stress instead of
modified plane strain) differ.

The main purpose of this case is to illustrate:

- the use of externally generated meshes
- the impact of a different mechanical assumption on circumferential stress
  and temperature distribution within the pellet

```{warning}
This case requires an externally generated mesh (`PelletDiscCoarser.unv`).
Run `ideasUnvToFoam` and the scaling/translation steps described below
before launching the solver.
```

---

## Geometry and mesh

Single pellet disc representing a transverse cross-section of the fuel rod.

- 2D r–θ geometry (no axial resolution)
- Single fuel disc, without explicit axial extent
- Circumferential discretization enabled

Mesh generation:

- Externally generated using **Salome**; file `PelletDiscCoarser.unv`
- Imported with `ideasUnvToFoam`
- Scaled from metres to millimetres; translated to mid-height of the rod

Fuel and cladding radii are slightly different from the 1D case; this is
reflected in the relocation model parameters (`GapCold`, `DiamCold`).

---

## Physics included

### Thermal

Thermal conduction in fuel and cladding over the 2D r–θ domain.
Boundary conditions and thermal histories are the same as in the 1D case.

### Mechanics

Solid mechanics solved in **plane stress** over the pellet disc.

Key differences with respect to the 1D case:

- Plane stress formulation (instead of modified plane strain)
- Circumferential stress variations explicitly resolved

Fuel models:

- Relocation model (FRAPCON-type) with updated geometric parameters
  (`GapCold`, `DiamCold`) reflecting the slightly different rod radius
- Densification: resintering density change 0.3 (instead of 1.0 in the 1D case)

Cladding: von Mises plasticity with irradiation creep, as in the 1D case.

### Gap gas

Gap gas pressure treated identically to the 1D case.

### Neutronics and burnup

Identical to the 1D case; drive power and burnup-dependent quantities.

### Heat source (LHGR)

Same time-dependent LHGR history and axial power normalization as the 1D case.
Power applied uniformly over the pellet disc; radial shaping still derived from
burnup.

### Fast flux

Same time-dependent fast flux history; drives irradiation-dependent material
behaviour.

### Fission gas release

Computed through the same SCIANTIX interface and configuration as the 1D case.

---

## Materials

**Fuel (UO₂):** same grain radius and enrichment as the 1D case; reduced
densification amplitude; updated relocation geometry.

**Cladding (Zircaloy):** constitutive behaviour identical to the 1D case.

---

## Time control

Same time integration settings as the 1D case, enabling direct comparison of
1D and 2D results under identical operating conditions.

---

## Expected outputs

Same class of diagnostic quantities as the 1D case, adapted to the 2D geometry:

- Temperature and stress fields over the pellet disc
- Circumferential stress variations
- Gap-related quantities when contact occurs
- Burnup and fission gas release indicators

This case is particularly useful for assessing azimuthal variations that
cannot be captured in a 1D formulation.

---

## Scope

**Good for:** demonstrating 2D r–θ thermo-mechanics; assessing circumferential
stress and temperature variations; comparing plane stress and modified plane
strain assumptions; verifying consistency between 1D and 2D formulations.

**Not intended for:** full 3D fuel rod simulations; licensing-grade predictions;
detailed axial behaviour or end effects.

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
