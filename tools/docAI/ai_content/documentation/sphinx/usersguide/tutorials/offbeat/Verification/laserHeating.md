# Laser heating — photon attenuation verification

This 1D case verifies OFFBEAT's photon/laser intensity attenuation against the
analytical Beer–Lambert solution \( I(z) = I_0 \cdot e^{-\alpha z} \). The test
samples the intensity `I` along the axial line and checks the RMSE against the
analytical profile, with a tolerance of 0.5%.

> **Known issue:** `system/axialIntensity` uses `type lineCellFace;` for its
> sampled line set. However, `lineCellFace` is not a registered `sampledSet`
> type in OpenFOAM ESI; it is available only in Foundation OpenFOAM, which this
> dictionary appears to target. Consequently, `postProcess -func axialIntensity`
> fails on ESI builds. Unlike other cases in this suite, such as
> `mechanics/plateHole` and `porosityDynamicMesh`, `Allrun` does not branch
> between ESI and Foundation versions. This case is therefore currently broken
> on ESI. An ESI-compatible sample-set type, such as `midPoint`,
> `midPointAndFace`, or `polyLine`, must be selected and verified to ensure
> equivalent sampling. It remains unfixed here rather than relying on an
> unverified choice.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-thermalConduction-purple.svg)]()