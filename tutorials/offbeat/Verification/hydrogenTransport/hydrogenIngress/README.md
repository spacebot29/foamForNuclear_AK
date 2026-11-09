# Hydrogen ingress at a fixed rate

A 1 mm high 1D fuel rodlet (UO2 fuel, Zircaloy cladding) is irradiated for
1000 days with a linear heat generation rate that decreases from 230 to
180 W/cm. Hydrogen enters the cladding through its outer surface at a fixed
rate (`hydrogenTransport` condition on `Css`, `ingressRate` of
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
