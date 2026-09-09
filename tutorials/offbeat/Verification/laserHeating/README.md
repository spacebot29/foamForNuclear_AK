# Laser heating — photon attenuation verification

1D case verifying OFFBEAT's photon/laser intensity attenuation against the
analytical Beer-Lambert solution \( I(z) = I_0 \cdot e^{-\alpha z} \). The
test samples intensity `I` along the axial line and checks the RMSE against
the analytical profile against a 0.5% tolerance.

> **Known issue:** `system/axialIntensity` uses `type lineCellFace;` for its
> sampled line set, which is not a registered `sampledSet` type on OpenFOAM
> ESI (only on Foundation OpenFOAM, which this dict appears to have been
> written for) — `postProcess -func axialIntensity` fails outright on ESI
> builds. Unlike other cases in this suite (e.g. `mechanics/plateHole`,
> `porosityDynamicMesh`), `Allrun` has no ESI/Foundation branching at all, so
> this case is currently broken on ESI. Needs an ESI-compatible sample-set
> type (e.g. `midPoint`/`midPointAndFace`/`polyLine`) chosen and verified by
> someone who can confirm it samples equivalently — left unfixed here rather
> than guessed.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-thermalConduction-purple.svg)]()
