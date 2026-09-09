# Porosity with dynamic mesh update

Verifies OFFBEAT's `porosityTransportDynMeshSolver`, which updates the mesh
geometry as porosity evolves, unlike the fixed-mesh
[porosity](../porosity/README.md) case. The test checks the inner cladding
radius before and after the transient.

> **ESI limitation:** The dynamic-mesh update capability is implemented only
> for OpenFOAM Foundation. On OpenFOAM ESI (this environment), `Allrun` does
> not run `offbeat`; it only writes a "not yet available" notice to `results`.
> `Alltest` recognizes this condition and reports the case as **SKIPPED**
> rather than as a false PASS. It still exits with status 0, so the case does
> not block the regression suite on ESI.
>
> On OpenFOAM Foundation, the case computes the initial and final inner
> radii, but it does not yet have an acceptance threshold or snapshot
> baseline. These must be captured from a real Foundation run before this case
> can become a hard gate there. This has not been done because this environment
> is ESI-only.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-gasTransport-purple.svg)]()