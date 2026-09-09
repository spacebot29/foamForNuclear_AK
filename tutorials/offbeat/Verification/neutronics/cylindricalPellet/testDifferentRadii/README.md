# Cylindrical pellet — neutronics vs TUBRNP, different radii

Verifies OFFBEAT's diffusion-based neutronics solver against a reference
TUBRNP radial form-factor profile for a solid cylindrical pellet, across
pellet radii 1-10 mm. For each radius, the maximum relative difference
between OFFBEAT and TUBRNP form factors is computed and written to
`results/<radius>.png` / `results/maxDiff`.

> **Known bug:** `results/maxDiff` is overwritten on every loop iteration
> (fixed filename, not per-radius), so only the last radius's (10 mm) value
> survives — the other 9 comparisons are computed and plotted
> (`results/1.png`…`9.png`) but their numeric max-diff values are discarded.
> Fixing this properly means changing both this script's output naming and
> the group-level `neutronics/Allrun` aggregator that reads it, so it's left
> as-is here (same issue as
> [testDifferentEnrichments](../testDifferentEnrichments/README.md)); the
> verification below only gates on the radius=10 value that actually
> survives.
