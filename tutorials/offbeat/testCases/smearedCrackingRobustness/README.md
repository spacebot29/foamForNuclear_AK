# Smeared Cracking: Robustness of the Radial Crack Pattern

The macro run of the verification case
`Verification/mechanics/smearedCracking/pelletDisk` (a UO2 pellet slice of
radius 4.0965 mm in plane strain, free surface at 600 K, uniform heat source
raising the centre-to-surface temperature difference \( \Delta T \) from 0
to 400 K, Weibull cracking stress with mean 130 MPa and modulus 10, new
cracks only at the start of a time step) gives 4 radial cracks from
\( \Delta T \) = 100 K and 8 from 250 K on. This case checks that the
crack pattern and the pellet radial displacement do not depend on choices
that should not matter:

- **seed1, seed2, seed3**: other samples of the Weibull cracking stress on
  the same quarter disk (2700 cells, 0.1 mm at the surface); **seed7** is
  the `pelletDisk` macro run, the reference;
- **fine**: seed 7 on a mesh twice as fine in each direction (10800 cells,
  0.05 mm at the surface). The Weibull size effect (reference volume
  1e-12 m³, the volume of a coarse cell) makes the smaller cells about
  15 % stronger, \( 4^{1/10} \) = 1.149, so that the probability of
  failure of a given volume of fuel stays the same;
- **full**: seed 7 on the full disk (the quarter mirrored twice), without
  symmetry planes, with cells twice as large (2700 cells, 0.2 mm at the
  surface; the Weibull size effect makes them about 13 % weaker). The
  quarter forces every crack to repeat four times (or twice on a symmetry
  plane), so it can only give 4, 6 or 8 cracks; the full disk does not.
  With no displacement constraint left, one cell next to the centre is
  pinned (`referencePairs`) and the mean rigid rotation is removed after
  each solve (`removeRigidRotation`): neither loads the disk, and without
  the second the cracked disk turns freely and the iterations stall.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>The three meshes: quarter disk with symmetry planes (four
seeds), finer quarter disk, full disk with one pinned cell</figcaption>
</figure></div>

`Allrun` copies the `pelletDisk` `baseCase` into each run, sets the
time-step rule of the `pelletDisk` macro run and changes the seed, the mesh
size or the mesh (functions in `pelletDisk/diskFunctions`). The six runs
take about 2 hours in serial (6 minutes per seed, 76 minutes for `fine`,
22 minutes for `full`), which is why the case is here and not in the
verification suite.

Two measures are taken on the outer ring of cells at each time:

- the **number of radial cracks**: separate stretches of the ring where the
  crack opening (hoop crack strain times the cell width \( r \Delta\theta \))
  exceeds 0.1 µm. Stretches closer than 0.3 mm count as one crack: on the
  fine mesh a crack can open along two neighbouring rows of cells;
- the **total surface crack opening**: the sum of these openings around the
  full pellet, i.e. the sum of the widths of all crack mouths. With the
  hoop stress near zero in the cracked ring, almost all of the growth of
  the circumference goes into the cracks: at 400 K, 87.0 µm of the
  \( 2\pi u_R \) = 89.2 µm in the reference run. The total does not depend
  on how many cracks share it.

There is no analytical solution for the number of cracks. The expected
result is a count in the range of the reference (8) and of measurements on
irradiated pellets, 10 ± 3 after base irradiation at about 20 kW/m [^1],
and a total opening and radial displacement within a few percent of the
reference.

<div style="text-align: center;"><figure>
<img src="crack_count.png" alt="run test to generate figure" width="100%">
<figcaption>Number of radial cracks in the full pellet versus linear heat
rate, and pellet radial displacement, for all runs</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="crack_patterns.png" alt="run test to generate figure"
width="100%">
<figcaption>Hoop crack strain at \( \Delta T \) = 400 K</figcaption>
</figure></div>

Results at \( \Delta T \) = 400 K:

| Run | Cracks | Total opening [µm] | \( u_R \) [µm] |
|---|---|---|---|
| quarter, seed 7 (reference) | 8 | 87.52 | 14.411 |
| quarter, seed 1 | 6 | 90.05 | 14.526 |
| quarter, seed 2 | 8 | 86.81 | 14.450 |
| quarter, seed 3 | 8 | 89.73 | 14.389 |
| quarter, seed 7, 2x finer mesh | 8 | 89.43 | 14.648 |
| full disk, seed 7, 2x coarser mesh | 5 | 84.77 | 14.741 |

From \( \Delta T \) = 250 K, when the reference has its final 8 cracks,
all runs give 5 to 8 cracks (the full disk 5, from 200 K on). The radial
displacement stays within 2.3 % of the reference (full disk at 400 K) and
the total opening within 5.0 % (full disk at 250 K, 50.7 against
53.4 µm). At 200 K the reference still has 4 cracks and the other runs
differ by up to 9 % in total opening (seed 3), which is why the check
starts at 250 K. Some cracks branch or run side by side over a few cells;
the count merges paths closer than 0.3 mm.

## Test thresholds

The test passes if, for \( \Delta T \ge \) 250 K, every run gives between 5
and 12 radial cracks in the full pellet, a radial displacement within 5 %
and a total surface crack opening within 8 % of the seed 7 run.

[^1]: J. Sercombe, I. Aubrun, C. Nonon, Power ramped cladding stresses and
    strains in 3D simulations with burnup-dependent pellet–clad friction,
    Nuclear Engineering and Design 242 (2012) 164–181.
