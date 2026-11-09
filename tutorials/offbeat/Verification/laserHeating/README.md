# Laser heating — photon attenuation verification

1D case verifying OFFBEAT's photon/laser intensity attenuation against the
analytical Beer-Lambert solution \( I(z) = I_0 \cdot e^{-\alpha z} \). The
test samples intensity `I` along the axial line and checks the RMSE against
the analytical profile against a 0.5% tolerance.

> **Known issues:**
> - The whole `0/` folder was never committed (missing since the case was
>   imported). The solvers are set to `fromLatestTime`, so they read their
>   fields (`I`, `T`, `D`, ...) from `0/`; `offbeat` stops at the first one,
>   `cannot find file "0/I"`. The case is excluded from `tutorials/Alltest`
>   until `0/` is restored from the original case.
> - Fixed: `Allrun` now picks the sampled-set type per fork
>   (`axialIntensity_FOUNDATION` uses `lineCellFace`, `axialIntensity_ESI`
>   uses `midPointAndFace`; same points here, since the line runs through the
>   cell centres of the 1x1x500 mesh), and the empty `enrichment` entry in
>   `constant/solverDict` is set to 0.045.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-thermalConduction-purple.svg)]()
