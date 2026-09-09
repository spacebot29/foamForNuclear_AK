# Hollow pellet — neutronics vs TUBRNP, different radii

Verifies OFFBEAT's diffusion-based neutronics solver against a reference
TUBRNP radial form-factor profile for a hollow (annular) pellet, across
outer radii 2-10 mm. For each radius, the maximum relative difference
between OFFBEAT and TUBRNP form factors is computed and written to
`results/<radius>.png` / `results/maxDiff`.

> **Known bug:** same `results/maxDiff` overwrite issue as
> [cylindricalPellet/testDifferentRadii](../../cylindricalPellet/testDifferentRadii/README.md)
> — only the last radius's (10 mm) value survives. The verification below
> only gates on that surviving value.
