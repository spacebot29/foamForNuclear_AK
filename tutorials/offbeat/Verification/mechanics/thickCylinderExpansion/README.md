# Expanding Cylinder

An infinite hollow cylinder initially has inner and outer radii of 1 cm and 2 cm respectively.
The inner surface of the cylinder is expanded radially outwards over 75 s at a rate of ~1 mm/s to 
a final inner radius of ~8.5 cm. The bulk and shear modulus of the material are 3.8 GPa and 40 GPa 
respectively. The yield stress of \( \sigma_y \) = 500 MPa. We assume perfect plasticity.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

The analytical solution for this case is given by[^1]

\[
    \sigma_{rr} = \frac{\sigma_y}{\sqrt{3}} \ln \left( \frac{\left( \frac{r_0}{a_0} \right)^2 + \left( \frac{a}{a_0} \right)^2 - 1}{\left( \frac{b_0}{a_0} \right)^2 + \left( \frac{a}{a_0} \right)^2 - 1} \right)
\]

where \( a_0 \) is the initial inner radius, \( b_0 \) is the initial outer radius, \( r_0 \) is 
the radius in the initial conﬁguration at which the stresses are being calculated and \( a \) is 
the current value of the inside radius. We consider the radial stress at the inner surface \( r_0 = a_0 \).

The comparison between OFFBEAT and the analytical solution is shown below.

<div style="text-align: center;"><figure>
<img src="Stresses_misesPlasticity_multiMaterial.png" alt="run test to generate figure" width="75%">
<figcaption>Radial stress at the inner surface versus the inner radius of the expanding cylinder</figcaption>
</figure></div>


[^1]: E. Brunetto et al., Extension of the OFFBEAT fuel performance code to finite strains and validation 
     against LOCA experiments, Nuclear Engineering and Design, Volume 406, May 2023, 112232, 
     https://doi.org/10.1016/j.nucengdes.2023.112232

## Verification thresholds

Four solver/discretization combinations are checked against the analytical
solution above: small-strain and large-strain (UpdLag) mechanics solvers,
each with RhieChow and multiMaterial pressure corrections. Each is checked
against a physically-set error ceiling and against the last known-good
snapshot (0.01 percentage points), since no author-set acceptance threshold
existed for these errors originally.

The error of the small-strain (`misesPlasticity`) row with the multiMaterial
correction depends on the time step: at the inner radius it is
$e = e_{space} + c\,\Delta t$ with $c \approx -4.8\ \%/\mathrm{s}$ (same for the
previous solver version), measured with the pressure increment scaled with
$\Delta t$. With $\Delta t = 0.5$ s the spatial error of $+0.44\ \%$ and the time
error of $-2.4\ \%$ give the reported value; the spatial error itself does not
change with the mesh (80 or 160 cells). The neoHookean rows do not show this
time-step dependence.
