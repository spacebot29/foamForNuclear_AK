# Stress-driven hydride reorientation (Desquines law)

A 1 cm Zircaloy block (10 × 10 × 1 cells, elastic, no thermal expansion) is
pulled along x with 300 MPa; the planes x = 0, y = 0 and z = 0 are symmetry
planes. The stress is uniaxial and uniform, so the hoop stress about the z
axis, σθθ = 300 sin²θ MPa, goes from 0.8 MPa to 299 MPa over the cells: one
run covers the whole range of the reorientation law. The block holds 200
wt.ppm of hydrogen (no flux at the boundaries, Kammenzind TSSd and TSSp) and
follows a uniform temperature history: 673 K (all hydrogen in solution) →
373 K at 1 K/min, 1 h hold, reheat to 573 K at 1 K/min (part of the hydrides
dissolve) and cool again to 373 K at 1 K/min.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Block, loading, symmetry planes and temperature history</figcaption>
</figure></div>

The hydride reorientation is switched on in `HSolverOptions` with
`hydrideReorientation { type Desquines; }` and needs `cylindricalStress on;`
in `mechanicsSolver`. In each time step the hydrides that precipitate become
radial in the fraction (σθθ − σ0)/(σ100 − σ0), clipped to [0, 1], with[^1]

- σ100 = 65 (1 − exp(−Ctot/65)) + 110 = 172.0 MPa for Ctot = 200 wt.ppm;
- σ0 = 0.02 Ctot − 0.3862 min(T, T_TSSd) + 186.9 MPa (T in °C), where
  T_TSSd = 394 °C is the temperature at which TSSd equals Ctot.

Precipitation starts at 602 K, where σ0 = 64.3 MPa; σ0 rises as the block
cools (152 MPa at 373 K), so the hydrides formed late need a higher stress to
turn radial and the fraction is not linear in the stress. Dissolving hydrides
remove radial and circumferential hydrides in proportion: the radial fraction
does not change during the reheat. The hydrides formed in the second cooling
are radial in a smaller fraction because they precipitate at lower
temperature.

Expected result: the Desquines law summed step by step over the precipitation
history of the block (T and Cpp from the probe cell, hoop stress of each cell).

<div style="text-align: center;"><figure>
<img src="fracRHy.png" alt="run test to generate figure" width="50%">
<figcaption>Radial hydride fraction against hoop stress, OFFBEAT cells and Desquines law</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="history.png" alt="run test to generate figure" width="50%">
<figcaption>Temperature, hydrides and radial hydrides in the probe cell (45°, 150 MPa)</figcaption>
</figure></div>

`test.py` checks:

- radial hydrides in the probe cell against the law over the whole history,
  using the hoop stress of each step (it varies by about 0.02 MPa with the
  convergence of the mechanics): within 1e-6 wt.ppm; OFFBEAT gives 1e-9;
- radial hydrides of all cells at 22200 s and 46200 s, using the final stress
  and the probe-cell history (the cells differ by up to 0.03 wt.ppm in Cpp):
  within 0.05 wt.ppm; OFFBEAT gives 0.03;
- no radial hydrides below 64.3 MPa and only radial hydrides above 172.0 MPa;
- the radial fraction does not change in the steps where hydrides dissolve.

In the probe cell (150 MPa) 67.4% of the hydrides are radial after the first
cooling and 62.6% at the end.

[^1]: J. Desquines, D. Drouan, M. Billone, M. P. Puls, P. March, S. Fourgeaud, C. Getrey, V. Elbaz, M. Philippe, Influence of temperature and hydrogen content on stress-induced radial hydride precipitation in Zircaloy-4 cladding, Journal of Nuclear Materials 453 (2014) 131–150, https://doi.org/10.1016/j.jnucmat.2014.06.049
