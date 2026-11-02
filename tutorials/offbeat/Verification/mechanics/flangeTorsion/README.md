# Flange torsion

A straight pipe is held at one end by the `flange` displacement BC and twisted by a torque
\( T = 2 \) kN·m on its free end (`fixedTorque`), while it is heated uniformly by
\( \Delta T = 100 \) K. The flange fixes the axial and circumferential displacement of its end
and leaves the radial displacement free, so the case checks both parts: the flange must carry the
torque (no rotation) and let the pipe grow radially.

The pipe has inner radius \( r_i = 4 \) cm, outer radius \( r_o = 5 \) cm and length
\( L = 20 \) cm (full 360° mesh). The inner and outer surfaces are traction-free. The material is
linear elastic with \( E = 200 \) GPa, \( \nu = 0.3 \) and \( \alpha = 10^{-5} \) 1/K.

## Analytical solution

The problem is linear, so torsion of a circular tube and free thermal expansion add:

\[
    u_r = \alpha \Delta T\, r, \qquad
    u_\theta = \frac{T\, r\, z}{G J}, \qquad
    u_z = \alpha \Delta T\, z
\]

\[
    \sigma_{\theta z} = \frac{T\, r}{J}, \qquad
    \sigma_{rr} = \sigma_{\theta\theta} = \sigma_{zz} = \sigma_{r\theta} = \sigma_{rz} = 0
\]

with \( G = E / (2(1 + \nu)) = 76.9 \) GPa and \( J = \pi (r_o^4 - r_i^4)/2 \). At the flange
(\( z = 0 \)) this gives \( u_\theta = u_z = 0 \) with zero radial traction, which is exactly what
the BC imposes, while \( u_r = \alpha \Delta T\, r \) stays free. Here \( \sigma_{\theta z} \) is
13.8 MPa at the inner and 17.3 MPa at the outer surface, the twist at the free end is
0.90 mrad, and \( u_r \) is 40 µm at the inner and 50 µm at the outer surface.

Neither part alone tests the whole BC. Torsion alone gives \( u_r = 0 \), so a fully fixed end
(`fixedDisplacement`) gives the same result; expansion alone gives \( u_\theta = 0 \), so
`fixedDisplacementZeroShear` gives the same result. With both loads, either replacement fails
the test: `fixedDisplacementZeroShear` lets the pipe spin, and `fixedDisplacement` holds the
radial growth at the flange.

`fixedTorque` applies the torque as a uniform shear rather than the exact \( T r / J \), so the
solution differs from the analytical one within about a wall thickness of the loaded end
(Saint-Venant). The checks stay away from that end.

<div style="text-align: center;"><figure>
<img src="flangeTorsion.png" alt="run test to generate figure" width="75%">
<figcaption>Circumferential and radial displacement along the pipe at mid-wall</figcaption>
</figure></div>

## Verification thresholds

`test.py` samples `D` and `sigmaCyl` along a radial line at mid-length and an axial line at
mid-wall from the flange to \( z = 3L/4 \). Displacement errors are divided by the largest
analytical displacement and stress errors by \( T r_o / J \); all must be within 0.5 %.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-mechanics-purple.svg)]()
