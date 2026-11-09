# Smeared Cracking: Weibull Cracking Stress

A plate of 40 × 40 cubic cells of side 25 µm, without load, uses the
`smearedCracking` damage model with a cracking stress sampled per cell from
a Weibull distribution. The case is run in serial and on 2 processors and
checks the sampled `crackingStress` field written at the first time step.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="70%">
<figcaption>Plate and domain decomposition (illustrative cracking stress map)</figcaption>
</figure></div>

The cracking stress of a cell of volume \( V \) is

\[
    \sigma_{cr,cell} = s \left( \frac{V_0}{V} \right)^{1/m}
    \left( -\ln U \right)^{1/m},
    \qquad
    s = \frac{\sigma_{cr}}{\Gamma(1 + 1/m)}
\]

with mean \( \sigma_{cr} \) = 130 MPa at the reference volume
\( V_0 \) = 4 \( V \), modulus \( m \) = 10 and \( U \) uniform in (0, 1).
\( U \) is computed from the cell centre and the seed, not from the cell
number, so the field does not depend on the domain decomposition. The case
checks that:

- the 1600 samples follow the Weibull distribution, size factor included;
- the serial and parallel fields are identical.

<div style="text-align: center;"><figure>
<img src="weibull.png" alt="run test to generate figure" width="80%">
<figcaption>Distribution of the cell cracking stresses</figcaption>
</figure></div>

`Allrun` copies `baseCase` into `serial` and `parallel` and runs each copy
there.

OFFBEAT samples the distribution correctly: 1600 cells, mean 149.5 MPa
(expected 149.3 MPa), Kolmogorov–Smirnov distance 0.016 against the limit of
0.034, and the serial and 2-core parallel fields are the same.

## Verification thresholds

The test passes if the Kolmogorov–Smirnov distance to the Weibull
distribution is below the 5 % limit \( 1.36/\sqrt{n} \), the sample mean is
within three standard errors of the expected mean, and the serial and
parallel fields differ by less than \( 10^{-6} \) of the mean cracking stress.
