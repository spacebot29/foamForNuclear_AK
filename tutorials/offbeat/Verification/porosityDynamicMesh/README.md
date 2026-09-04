# Porosity with dynamic mesh update

Verifies OFFBEAT's `porosityTransportDynMeshSolver`, which updates the mesh
geometry as porosity evolves (unlike the fixed-mesh
[porosity](../porosity/README.md) case). Checks the inner cladding radius
before/after the transient.

> **ESI limitation:** the dynamic-mesh update capability is only implemented
> for OpenFOAM Foundation — on OpenFOAM ESI (this environment), `Allrun`
> doesn't run `offbeat` at all and just writes a "not yet available" notice
> to `results`. `Alltest` recognizes this and reports the case **SKIPPED**
> rather than a false PASS, but still exits 0 so it doesn't block the
> regression suite on ESI.
>
> On OpenFOAM Foundation, the case computes an initial/final inner radius
> but has no acceptance threshold or snapshot baseline yet — that needs to
> be captured from a real Foundation run before this can be a hard gate
> there; not done here since this environment is ESI-only.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-gasTransport-purple.svg)]()
