# Water coolant channel — AP1000

Verifies OFFBEAT's water/steam coolant channel HTC model against a
reference TRACE transient for an AP1000-type channel. Checks the maximum
wall-temperature difference between OFFBEAT and TRACE against a
physically-set ceiling (10 K) and against the last known-good snapshot
(0.01 K), since no author-set acceptance threshold existed for this metric
originally.

See also the [Case_ABWR](../Case_ABWR/README.md),
[Case_BWR4](../Case_BWR4/README.md), and
[Case_VVER440](../Case_VVER440/README.md) variants of this same check.
