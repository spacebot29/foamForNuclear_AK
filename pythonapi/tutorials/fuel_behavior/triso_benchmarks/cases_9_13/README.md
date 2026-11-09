# CRP-6 in-pile cases 9-13: mean particle

Five irradiation experiments of the IAEA CRP-6 benchmark (TECDOC-1674 §9.3)[^1],
modelled as one particle with the mean dimensions and properties of each batch: a 1D
sphere (wedge of 0.25°) with kernel, buffer, IPyC, SiC and OPyC, large strain (Hencky).
The benchmark compares the gas pressure, the SiC tangential stress and the SiC failure
fraction computed by the participating codes.

| Case | Experiment | Kernel Ø (µm) | Buffer / IPyC / SiC / OPyC (µm) | T (K) | Time (efpd) | Burnup (% FIMA) | Fluence (10²⁵ n/m²) | PyC set |
|---|---|---|---|---|---|---|---|---|
| case_9  | HRB-22    | 544 (UO₂) | 97 / 33 / 34 / 39  | 1576 | 89  | 4.79 | 2.1 | STRESS3 |
| case_10 | HFR-K3/B/2 | 497 (UO₂) | 94 / 41 / 36 / 40  | 1346 | 359 | 10.0 | 5.3 | STRESS3 |
| case_11 | HFR-P4/3  | 497 (UO₂) | 94 / 41 / 36 / 40  | 1608 | 351 | 14.0 | 7.2 | STRESS3 |
| case_12 | NPR-1 A5  | 200 (UCO) | 102 / 53 / 35 / 39 | 1533 | 170 | 79.0 | 3.8 | NPR |
| case_13 | HFR-EU1   | 502 (UO₂) | 95 / 41 / 35 / 40  | 1298 | 600 | 20.0 | 5.4 | STRESS3 |

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration (radii to scale for case 10)</figcaption>
</figure></div>

Inputs (`_config.py`) are taken from Tables 9.6, 9.8 and 9.12-9.14:

- PyC E = 39.6 GPa, ν = 0.33; SiC E = 370 GPa, ν = 0.13 (Table 9.6).
- PyC irradiation creep and creep Poisson ratio, and Weibull strength and modulus of
  PyC and SiC (Table 9.14): STRESS3 set 4.93·10⁻⁴ (MPa·10²⁵ n/m²)⁻¹, 0.4,
  SiC 873 MPa / m = 8.02, IPyC 200 MPa / m = 5; NPR set (case 12) 2.70·10⁻⁴, 0.5,
  SiC 572 MPa / m = 6, IPyC 218 MPa / m = 9.5.
- PyC swelling strain rates (Table 9.8): correlation (e), polynomial up to 6.08·10²⁵ n/m²
  and constant rate above, for STRESS3; correlation (f) for NPR (`PyCCorrelation`).
- Constant fission rate and fast flux giving the end-of-life burnup and fluence; the
  temperature is held constant and uniform (thermal solver `constant`).

Benchmark simplifications (§9.3.2) and how they are modelled:

- **Buffer disconnected from kernel and IPyC**, no swelling or creep: zero-width gaps
  kernel/buffer and buffer/IPyC without contact. Kernel swelling can carry the kernel
  surface past the buffer inner surface; `gapOverlap` keeps the free volume consistent
  (IPyC cavity − kernel − buffer solid), i.e. the kernel takes up buffer pore volume.
  Up to ~20 % of the pore volume (cases 11 and 13). This overlap is a modelling
  stand-in for a buffer of zero stiffness and is not physical geometry.
- **Gas pressure** from `gapTRISO`: SCIANTIX fission gas release (Xe, Kr; grain-boundary
  vacancy diffusion of Pastore et al. 2015), CO from Proksch (none for the UCO kernel of
  case 12: its carbide phase takes up the oxygen), Redlich-Kwong equation of
  state. The cavity gas fills the open buffer pores, so it loads the kernel surface and
  the IPyC inner surface (`gapPressure`).
- **Kernel** UO₂ with Frapcon solid fission-product swelling and densification. Case 12
  (UC₀.₃₆O₁.₅₁) uses the UO₂ property correlations, as PARFUME does for lack of UCO data;
  its O/U and C/U ratios (`oxygenMetalRatio`, `carbonMetalRatio`) enter the heavy-metal
  density.
- **Failure fraction**: Weibull with the maximum tangential stress of the layer and the
  median strength, P_f = 1 − exp[−ln 2 (σ_t,max / σ₅₀)^m] (German model, TECDOC
  eq. 9.1), from `weibullFailure` with `stressComponent tangential`. A compressed SiC
  gives P_f = 0. The dashed curve uses the maximum principal stress instead.

The pressure/free-volume coupling is damped with a relaxation factor of 0.5 on `D`.
The time step is limited by the PyC creep (at most 10⁻⁴ creep strain per step) and, early on,
by the fast fluence (at most 0.007·10²⁵ n/m² per step, while the PyC swelling builds up the
stress). A 3× smaller creep step changes the peak IPyC stress by 0.13 % (case 10).

## Results

The reference curves are the participants' results digitised from the vector graphics of
Figs 9.17-9.21 (`reference_figures/extractPDFPlotData.py`, CSV files
`reference_figures/case_<n>_<quantity>.csv`).

<div style="text-align: center;"><figure>
<img src="figures/case_11_crp6.png" alt="run test to generate figure" width="75%">
<figcaption>Case 11: SiC failure fraction, gas pressure and SiC tangential stress vs burnup</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="figures/case_12_crp6.png" alt="run test to generate figure" width="75%">
<figcaption>Case 12: SiC failure fraction, gas pressure and SiC tangential stress vs burnup</figcaption>
</figure></div>

End of life, OFFBEAT vs the range of the participants:

| Case | Gas pressure (MPa) | SiC σ_θ (MPa) | SiC P_f |
|---|---|---|---|
| case_9  | 3.5 (0.7 … 16)   | −124 (−167 … −76)  | 0 (3.8·10⁻⁹) |
| case_10 | 6.8 (0.2 … 19)   | −149 (−184 … −93)  | 0 (1.3·10⁻⁷ … 2.2·10⁻⁴) |
| case_11 | 58.5 (6.2 … 75)  | +69 (−216 … +438)  | 9.5·10⁻¹⁰ (2.5·10⁻⁵ … 0.16) |
| case_12 | 13.7 (2.4 … 30)  | −102 (−183 … +148) | 0 (9.6·10⁻⁸ … 3.0·10⁻³) |
| case_13 | 19.7 (12 … 84)   | −91 (−127 … +433)  | 0 (3.6·10⁻⁴ … 0.13) |

Pressure and SiC stress are inside the participants' range in all five cases. The failure
fractions are lower: the mean particle's SiC stays in compression except at the end of
case 11, while most participants report the failure of a batch (scatter of the particle
properties) and some include SiC failure induced by IPyC cracking.

`post.py` also checks the Weibull output against the formula above (relative error
< 10⁻⁵), the Weibull stress against the sampled SiC stress (< 1 MPa) and the IPyC
swelling strain against the integral of the Table 9.8 rates (< 10⁻⁶); it prints
`Test passed` or `Test failed`.

```bash
python run.py               # all cases, ~2 min in total
python post.py              # figures/ and the checks
python clean.py
```

[^1]: IAEA, Advances in High Temperature Gas Cooled Reactor Fuel Technology,
      IAEA-TECDOC-1674, Vienna, 2012, Section 9.3.
