# Water coolant channel — ABWR

Verifies OFFBEAT's water/steam coolant channel HTC model against a
reference TRACE transient for an ABWR-type channel (`TRACE_ABWR_Twall.txt`).
Checks the maximum wall-temperature difference between OFFBEAT and TRACE
against a physically-set ceiling (10 K) and against the last known-good
snapshot (0.01 K), since no author-set acceptance threshold existed for
this metric originally.

See also the [Case_AP1000](../Case_AP1000/README.md),
[Case_BWR4](../Case_BWR4/README.md), and
[Case_VVER440](../Case_VVER440/README.md) variants of this same check.
