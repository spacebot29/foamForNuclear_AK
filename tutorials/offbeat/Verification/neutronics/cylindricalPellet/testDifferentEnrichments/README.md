# Cylindrical pellet — neutronics vs TUBRNP, different enrichments

Verifies OFFBEAT's diffusion-based neutronics solver against a reference
TUBRNP radial form-factor profile for a solid cylindrical pellet, across
enrichments 2%-5%. For each enrichment, the maximum relative difference
between OFFBEAT and TUBRNP form factors is computed and written to
`results/<enrichment>.png` / `results/maxDiff`.

> **Known bug:** `results/maxDiff` is overwritten on every loop iteration
> (fixed filename, not per-enrichment), so only the last enrichment's (5%)
> value survives — the 2%/3%/4% comparisons are computed and plotted
> (`results/2.png`…`4.png`) but their numeric max-diff values are discarded.
> Fixing this properly means changing both this script's output naming and
> the group-level `neutronics/Allrun` aggregator that reads it, so it's left
> as-is here; the verification below only gates on the enrichment=5 value
> that actually survives.
