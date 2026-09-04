# Generic PWR fuel rod — 1D

A generic 1D PWR fuel rod simulation (axisymmetric r–z formulation with a
coarse axial discretization), intended as a reference case to exercise the
coupled thermal, mechanics, gap, neutronics/burnup, and fission gas release
models under a time-dependent power history representative of LWR operating
conditions.

The model includes:

- UO₂ fuel and Zircaloy cladding
- a fuel–clad gap with gap heat transfer, gap gas pressure, and contact
- time-dependent linear heat generation rate (LHGR) with an axial shape
- fast flux history
- burnup evolution and radial power shaping from burnup
- fission gas release via an external model (SCIANTIX interface)

This is not a plant-specific case: geometry, histories, and models are
representative and chosen for robustness and demonstration purposes.

---

## Geometry and mesh

The rod is modeled as two concentric solid regions:

- Fuel pellet: `fuel_ri = 0` to `fuel_ro = 4.5 mm`
- Cladding: `clad_ri = 4.565 mm` to `clad_ro = 5.315 mm`

Axial extent: active fuel length `3.0 m`, plenum `0.2 m`.

Discretization:

- Fuel radial cells: `fuel_nr = 30`
- Cladding radial cells: `clad_nr = 10`
- Axial slices: `slices = 10` (uniform)

```{note}
The axial discretization is intentionally coarse to mirror traditional
1.5D fuel performance codes and to keep runtime low. The model is
axisymmetric; only the radial coordinate is resolved within each axial slice.
```

---

## Physics included

### Thermal

Solid heat conduction in fuel and cladding. Boundary conditions:

- `fuelOuter`: gap heat transfer (fuel side)
- `cladInner`: gap heat transfer (clad side)
- `cladOuter`: imposed cladding temperature history (tabulated in time)

Initial temperature `T0 = 300 K`. Cladding outer temperature ramped from
`300 K` at `t = 0` to `600 K` at `t = 1 h`, then held.

### Mechanics

Small-strain solid mechanics in fuel and cladding.
Fuel–clad mechanical interaction via gap/contact interface on `fuelOuter`
and `cladInner`.
Clad outer loading: tabulated coolant pressure history (near-atmospheric to
high pressure).

Fuel models:

- Relocation (FRAPCON-type): based on cold gap and cold fuel diameter, with a recovery fraction
- Densification (FRAPCON-type): 1% resintering density change
- Isotropic cracking damage model

Cladding models:

- von Mises plasticity with irradiation creep

### Gap gas

Gap gas pressure initialized to a single value and evolved through the gap
gas model on patches `fuelOuter` and `cladInner`.

### Neutronics and burnup

Simplified diffusion-based neutronics model supporting burnup- and
power-related quantities. Burnup computed using a Lassmann- / TUBRNP-inspired
model.

### Heat source (LHGR)

Time-dependent LHGR history:

- Time (h): `0 → 1 → 35 000`
- LHGR (W/m): `0 → 20 000 → 10 000`

Radial profile derived from burnup (`FromBurnup`), enabling
burnup-dependent radial power peaking.

### Fast flux

Time-dependent fast flux history `0 → 2×10¹³ → 1×10¹³` applied to fuel
and cladding; drives irradiation-dependent material behaviour (cladding creep).

### Fission gas release

Computed through the SCIANTIX interface (grain growth, diffusion, bubble
evolution, and other sub-models). Output collected via a dedicated function
object.

---

## Materials

**Fuel (UO₂):** name `fuel`, grain radius `rGrain = 5 µm`,
enrichment U-235 4.5% / U-238 95.5%;
models: isotropic cracking, densification, relocation.

**Cladding (Zircaloy):** name `cladding`; von Mises plasticity with
irradiation creep.

---

## Time control

- End time: `35 000 h`; user time unit: hours
- Initial `deltaT = 0.001 h`; `maxDeltaT = 100 h`; `minDeltaT = 0.01 h`
- `writeControl = timeStep`, `writeInterval = 100`
- `maxOuterIter = 100`

---

## Expected outputs

1. Fuel centerline probes — `T`, `Bu`
2. Fuel outer surface patch probes — `T`, `Bu`, `gapWidth`, `interfaceP`, `hGap`
3. Radial profile graph — `T`, `sigma`
4. Fission gas release output (SCIANTIX)

Typical post-processing checks: temperature ramp and quasi-steady radial
profile; gap-width and contact-pressure evolution; burnup accumulation;
cladding creep; FGR trends.

---

## Scope

**Good for:** regression testing of coupled physics; sanity checks of time
histories and boundary conditions; demonstration of typical rod-level
quantities (temperature, gap conductance, burnup).

**Not intended for:** licensing-grade predictions; detailed axial resolution
(10 slices only); high-fidelity coolant–cladding coupling (clad outer
temperature is prescribed).

---

## How to run

```bash
blockMesh
changeDictionary   # optional: modify run-time parameters
offbeat            # or:  offbeat | tee log.offbeat
gnuplot Residuals.gp
```

Post-process with `python3 plot.py`.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-thermoMechanics-purple.svg)]()
