# Generic TRISO particle (1D, full particle)

A full TRISO particle with a UO2 kernel (radius 251 µm), buffer (95 µm), IPyC (41 µm), SiC
(35 µm) and OPyC (40 µm), modelled in 1D as a 0.25° × 0.25° cone along the x-axis (76 cells),
built with the Python API (`case.py`). The buffer and IPyC are separate meshes joined by a
pair of `regionCoupledOFFBEAT` patches (`bufferOuter`, `ipycInner`) with a zero gap as
fabricated: the gap opens when the buffer shrinks under irradiation.

- Mechanics: `largeStrainTotLag`, Hencky strain. PARFUME models for the buffer (swelling,
  creep, E, CTE) and the PyC layers (swelling with BAF 1.03, creep, E, CTE); SiC elastic
  (PARFUME E). UO2 kernel with MATPRO E (about 190 GPa at 1300 K), bonded to the buffer.
- Gap: `trisoGap` for the heat transfer (gas conduction in a spherical shell, radiation,
  contact). Mechanics: `gapContact` on the IPyC, which adds the gas pressure, and plain
  `contact` on the buffer. The buffer is open-porous and the gas fills its pores, so the gas
  pressure acts on all pore walls and does not push the buffer inwards (as in PARFUME).
- Gas: `gapTRISO` (Redlich-Kwong equation of state, gas in the gap and in the buffer pores),
  fission gas released by SCIANTIX in the kernel plus recoil (fragment range 8 µm: 2.4 % of
  the Xe and Kr produced goes straight to the buffer), CO from the Proksch correlation[^1],
  initial He at 0.1 MPa. The buffer pore volume is the current buffer volume minus the buffer
  mass over its theoretical density (1050 and 2250 kg/m³: porosity 0.533 as fabricated), so the
  pores shrink as the buffer densifies.
- Fission products: Cs, Ag and Kr diffuse from the kernel through all layers
  (`FpDiffusion`, diffusivities and yields of the IAEA CRP-6 benchmark cases 4 in
  `triso_fp_diffusion`), zero concentration on the outer surface. Across the gap
  `concentrationCoupled` keeps the concentration and the flux continuous (no transfer resistance:
  the metals cross the open gap as vapour much faster than they diffuse in the layers). This Kr
  is a tracer of the diffusion through the coatings only: the gas pressure uses the SCIANTIX
  release above.
- Failure: `weibullFailure` writes the Weibull failure probability at every time step, with
  tensile principal stresses only. SiC as in PARFUME[^1]: volume integral of the three principal
  stresses over the whole particle, \( P_f = 1-\exp[-\int_V \sum_i (\sigma_i/\sigma_0)^m dV] \),
  m = 6, σ₀ = 9.64 MPa·m^(3/6). IPyC with the CRP-6 cases 9–13 values[^2] (strength 200 MPa,
  m = 5) used as a median strength on the largest stress, \( P_f = 1-\exp[-\ln 2\,(\sigma_{max}/\sigma_m)^m] \)
  (the German pressure vessel form). The largest probability reached so far is the failure
  probability of the particle: a cracked layer stays cracked.
- Irradiation: 3e9 W/m³ in the kernel for 5e7 s (≈580 days), fast flux 1.04e14 n/cm²/s
  (E > 0.18 MeV) in all layers, outer surface at 1298 K and 0.1 MPa. All layers are stress
  free at 1298 K.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Particle layers, gap and boundary conditions</figcaption>
</figure></div>

## Expected result

There is no reference code result for this particle; `post.py` checks the run against a
hand calculation from the case inputs at the end of the run (t = 5e7 s, power off, uniform
1298 K) and at the last written time under power:

- fissions in the model: \( N_f = \int q'''\,dt \; V_k / E_f \) with \( E_f = 3.2\times10^{-11} \) J;
- CO: \( N_f \,(O/F)/N_A \), with \( O/F = t^2 / (1.211\times10^{10}\,10^{8500/\bar{T}}) \)
  (t in s, \( \bar{T} \) time-averaged outer surface temperature);
- Xe + Kr in the gas: \( (1-F)\,N_{released} + F\,N_{produced} \) from the SCIANTIX atoms,
  with the recoil fraction of a sphere \( F = \tfrac{3}{4}x - \tfrac{1}{16}x^3 \), \( x = \lambda/a \);
- CO with `GA` (current kernel surface temperature, also checked under power) or `none`
  when the case is switched to these models;
- initial He: \( p_0 V_{pores}/(Z R T_0) \);
- free volume (gap + buffer pores) against the exact spherical shells from the displacements
  of the three surfaces, \( \frac{4\pi}{3}\left[(R+u_i)^3-(R+u_b)^3\right] \) for the gap
  and the buffer shell minus \( m_{buffer}/\rho_{TD} \) for the pores;
- pressure: Redlich-Kwong, \( n = \sum_j p V_j/(Z_j R T_j) \) with Z from the cubic
  (solved independently with `numpy.roots`; ideal gas \( p = nR / \sum V/T \) when selected);
- radial Cauchy stress on the loaded surfaces equal to the applied pressure (gas on the
  IPyC inner surface, 0.1 MPa outside) and zero on the buffer outer surface;
- gap temperature drop against two concentric spheres at the current radii,
  \( Q = \left[\frac{4\pi k_{gas}}{1/r_{in}-1/r_{out}} + 4\pi r_{in}^2 h_{rad}\right]\Delta T \);
- fission products: Kr produced \( = 0.297\,N_f/N_A \); for each species, amount in the particle
  + released + decayed = produced; same concentration on both sides of the gap;
- Weibull probabilities at the end recomputed from the cell stresses (principal stresses with
  `numpy`, cell volumes as exact spherical shells).

<div style="text-align: center;"><figure>
<img src="results.png" alt="run test to generate figure" width="100%">
<figcaption>Gas pressure and moles (left); gap width and buffer outer surface temperature (centre); SiC and IPyC failure probability (right)</figcaption>
</figure></div>

The gap opens to 37 µm at the end; the buffer porosity falls from 0.533 to 0.206 by
densification and the gas pressure reaches 21.6 MPa (Xe 67 %, CO 25 % of the moles), 4.3 %
above the ideal gas value. All the hand-calculated quantities are matched within 0.04 %, except
the free volume (0.2 %) and the gap temperature drop (0.4 %). With intact coatings the particle
releases 0.9 % of its Ag, 1.8e-7 of its Cs and no Kr (1e-105); the fission product mass balance
closes within 1e-7. The IPyC is in tension early, when it shrinks under irradiation, and reaches
a cracking probability of 0.22 at 69 days; the SiC is in compression for most of the irradiation
and only the gas pressure at the end gives it tension (failure probability 3.7e-6). The
probabilities match the hand values within 0.001 %. The split of the free volume
between gap (−1.0 %) and buffer pores (+3.1 %) is printed but not tested: the buffer outer
surface takes the mesh-point displacement, interpolated from face and cell values, which is
about 0.4 µm short of the face value (the error decreases with the cell size).

## How to run

With the OpenFOAM environment and the foamForNuclear Python API loaded: `python run.py` writes and
runs the case in `case/` (about 2 minutes on one core), `python post.py` makes `results.png` and prints
the hand check (`Test passed`/`Test failed`), `python clean.py` removes the results.
`build_case(mechanicsSolver=...)` in `case.py` runs the same particle with another mechanics solver
(the updated solvers get the `DD` field).

[^1]: PARFUME Theory and Model Basis Report, INL/EXT-08-14497 Rev. 1, Idaho National
     Laboratory, 2018 (CO production, layer models, SiC Weibull parameters §7.1.5.3).
[^2]: IAEA-TECDOC-1674, Advances in High Temperature Gas Cooled Reactor Fuel Technology, 2012,
     Table 9.14.
