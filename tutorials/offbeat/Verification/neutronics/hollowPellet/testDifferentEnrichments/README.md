# Hollow pellet — neutronics vs TUBRNP, different enrichments

Verifies OFFBEAT's diffusion-based neutronics solver against a reference
TUBRNP radial form-factor profile for a hollow (annular) pellet, across
enrichments 2%-5%. For each enrichment, the maximum relative difference
between OFFBEAT and TUBRNP form factors is computed and written to
`results/<enrichment>.png` / `results/maxDiff`.

> **Known bug:** same `results/maxDiff` overwrite issue as
> [cylindricalPellet/testDifferentEnrichments](../../cylindricalPellet/testDifferentEnrichments/README.md)
> — only the last enrichment's (5%) value survives. The verification below
> only gates on that surviving value.
