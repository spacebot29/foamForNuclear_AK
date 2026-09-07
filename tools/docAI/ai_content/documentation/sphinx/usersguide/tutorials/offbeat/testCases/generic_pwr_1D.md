# Generic PWR fuel rod — 1D

A generic 1D PWR fuel rod simulation using an axisymmetric r–z formulation
with a coarse axial discretization. It is intended as a reference case for
exercising the coupled thermal, mechanics, gap, neutronics/burnup, and
fission gas release models under a time-dependent power history representative
of LWR operating conditions.

The model includes:

- UO₂ fuel and Zircaloy cladding.
- A fuel–clad gap with gap heat transfer, gap gas pressure, and contact.
- A time-dependent linear heat generation rate (LHGR) with an axial shape.
- A fast flux history.
- Burnup evolution and radial power shaping based on burnup.
- Fission gas release through an external model (SCIANTIX interface).

This is not a plant-specific case. The geometry, histories, and models are
representative and have been selected for robustness and demonstration
purposes.

---

## Geometry and mesh

The rod is modeled as two concentric solid regions:

- Fuel pellet: from `fuel_ri = 0` to `fuel_ro = 4.5 mm`.
- Cladding: from `clad_ri = 4.565 mm` to `clad_ro = 5.315 mm`.

The axial extent consists of an active fuel length of `3.0 m` and a plenum
length of `0.2 m`.

Discretization:

- Fuel radial cells: `fuel_nr = 30`.
- Cladding radial cells: `clad_nr = 10`.
- Axial slices: `slices = 10` (uniform).

```{note}
The axial discretization is intentionally coarse to mirror traditional
1.5D fuel performance codes and to keep runtime low. The model is
axisymmetric; only the radial coordinate is resolved within each axial slice.
```

---

## Physics included

### Thermal

Solid heat conduction is modeled in the fuel and cladding. The boundary
conditions are:

- `fuelOuter`: gap heat transfer on the fuel side.
- `cladInner`: gap heat transfer on the cladding side.
- `cladOuter`: imposed cladding temperature history, tabulated in time.

The initial temperature is `T0 = 300 K`. The cladding outer temperature is
ramped from `300 K` at `t = 0` to `600 K` at `t = 1 h`, and is then held
constant.

### Mechanics

Small-strain solid mechanics is modeled in the fuel and cladding. Fuel–clad
mechanical interaction is represented by a gap/contact interface on `fuelOuter`
and `cladInner`.

The cladding outer surface is subjected to a tabulated coolant pressure
history, ranging from near-atmospheric pressure to high pressure.

Fuel models:

- Relocation (FRAPCON-type), based on the cold gap and cold fuel diameter,
  with a recovery fraction.
- Densification (FRAPCON-type), with a 1% resintering density change.
- Isotropic cracking damage model.

Cladding models:

- von Mises plasticity with irradiation creep.

### Gap gas

The gap gas pressure is initialized to a single value and evolved by the gap
gas model on the `fuelOuter` and `cladInner` patches.

### Neutronics and burnup

A simplified, diffusion-based neutronics model provides burnup- and
power-related quantities. Burnup is computed using a
Lassmann-/TUBRNP-inspired model.

### Heat source (LHGR)

The time-dependent LHGR history is:

- Time (h): `0 → 1 → 35 000`.
- LHGR (W/m): `0 → 20 000 → 10 000`.

The radial profile is derived from burnup (`FromBurnup`), enabling
burnup-dependent radial power peaking.

### Fast flux

A time-dependent fast flux history of `0 → 2×10¹³ → 1×10¹³` is applied to
the fuel and cladding. It drives irradiation-dependent material behaviour,
including cladding creep.

### Fission gas release

Fission gas release is computed through the SCIANTIX interface, including
grain growth, diffusion, bubble evolution, and other sub-models. The output
is collected by a dedicated function object.

---

## Materials

**Fuel (UO₂):** The name is `fuel`, and the grain radius is
`rGrain = 5 µm`. The enrichment is U-235 4.5% / U-238 95.5%. The models
include isotropic cracking, densification, and relocation.

**Cladding (Zircaloy):** The name is `cladding`. The models include von Mises
plasticity with irradiation creep.

---

## Time control

- End time: `35 000 h`; user time unit: hours.
- Initial `deltaT = 0.001 h`; `maxDeltaT = 100 h`; `minDeltaT = 0.01 h`.
- `writeControl = timeStep`; `writeInterval = 100`.
- `maxOuterIter = 100`.

---

## Expected outputs

1. Fuel centerline probes — `T`, `Bu`.
2. Fuel outer-surface patch probes — `T`, `Bu`, `gapWidth`, `interfaceP`,
   `hGap`.
3. Radial profile graph — `T`, `sigma`.
4. Fission gas release output (SCIANTIX).

Typical post-processing checks include the temperature ramp and quasi-steady
radial profile, gap-width and contact-pressure evolution, burnup accumulation,
cladding creep, and fission gas release trends.

---

## Scope

**Good for:** Regression testing of coupled physics; sanity checks of time
histories and boundary conditions; and demonstration of typical rod-level
quantities, such as temperature, gap conductance, and burnup.

**Not intended for:** Licensing-grade predictions; detailed axial resolution
(10 slices only); or high-fidelity coolant–cladding coupling, because the
cladding outer temperature is prescribed.

---

## How to run

```bash
blockMesh
changeDictionary   # optional: modify run-time parameters
offbeat            # or:  offbeat | tee log.offbeat
gnuplot Residuals.gp
```

Post-process the results with `python3 plot.py`.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-thermoMechanics-purple.svg)]()