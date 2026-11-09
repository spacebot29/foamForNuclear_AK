# Hydrogen ingress at a fixed rate

A 1 mm high 1D fuel rodlet (UO2 fuel, Zircaloy cladding) is irradiated for
1000 days with a linear heat generation rate that decreases from 230 to
180 W/cm. Hydrogen enters the cladding through its outer surface at a fixed
rate (`hydrogenIngress` condition on `Css`, `ingressRate` of
1.6136e-9 wt.ppm m/s) and is transported with the `HNGD` model (BISON
solubility limits and diffusion coefficient).

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Layout of the 1D wedge rodlet with hydrogen ingress on the cladding outer surface</figcaption>
</figure></div>

With this rate and the cladding surface-to-volume ratio, the mass balance
gives an average hydrogen concentration of 200 wt.ppm after 1000 days. The
final average total concentration is compared with this value. The split
between hydrogen in solid solution and in hydrides is checked against
regression values.

<div style="text-align: center;"><figure>
<img src="timePlot.png" alt="run test to generate figure" width="100%">
<figcaption>Volume-average hydrogen in solid solution (Css), in hydrides (Cpp) and in total, with the mass balance</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="C_profile.png" alt="run test to generate figure" width="100%">
<figcaption>Hydrogen across the cladding wall at 1000 days (x from the inner surface), with the solubility limits TSSd and TSSp</figcaption>
</figure></div>

After 1000 days the average total hydrogen is 199.9995 wt.ppm against
200 wt.ppm from the mass balance (0.0003 %, tolerance 0.1 %); hydrides form
only in the outer 40 µm, where the concentration first exceeds TSSp.
