# Skew block in modified plane strain

This case checks the non-orthogonal correction of the multi-material face force when
`modifiedPlaneStrain` is active and the multi-material weights are 0. In plane strain the
correction is taken in full in the explicit stress term, whatever the weights.

The domain is a 2D strip, 4 cm high, with vertical left and right edges and top and bottom edges
at 30° (8.66 cm wide, 10 cm along the bottom edge). The mesh has 40 x 16 parallelogram cells,
so every internal face is 30° non-orthogonal. One material: E = 200 GPa, ν = 0.3.
A pressure p = 1 MPa acts on the left edge, the right edge is clamped, and the top and bottom
edges carry the traction of the exact solution, t = σ·n (see below). The rheology uses
`modifiedPlaneStrain` with one slice (`sliceMapper byMaterial`), so the axial strain is free and the axial force is zero.
The `multiMaterialCorrection` is `uniform` with `defaultWeights 0`.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Case geometry and configuration</figcaption>
</figure></div>

The exact solution is a uniform stress state. The clamped right edge gives zero strain in y,
the free slice gives zero axial stress, and Hooke's law then gives

\[
    \sigma_{xx} = -p = -1~\mathrm{MPa}, \qquad
    \sigma_{yy} = \nu \, \sigma_{xx} = -0.3~\mathrm{MPa}, \qquad
    \sigma_{zz} = \sigma_{xy} = 0
\]

On the slanted top edge, with outward normal n = (−sin 30°, cos 30°), this stress gives the
traction t = (0.5 p, −0.26 p), and the opposite on the bottom edge. The boundary faces carry no
non-orthogonal correction, so the correction on the internal faces does not cancel in the
cells next to the slanted edges: without it the outer iterations do not converge.

`test.py` compares the stress in every cell with these values; the test passes if the run
converges within `maxOuterIter` and the largest difference is below 10<sup>-4</sup> p.

<div style="text-align: center;"><figure>
<img src="sigma.png" alt="run test to generate figure" width="75%">
<figcaption>Stress components in all cells and exact solution</figcaption>
</figure></div>

OFFBEAT reproduces the exact stresses in all cells to within 6·10<sup>-6</sup> p (1263 outer iterations;
the same error on 4 ranks). Without the non-orthogonal correction the outer iterations diverge.
