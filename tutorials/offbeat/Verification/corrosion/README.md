# Corrosion verification suite

Verification cases for the waterside oxidation of Zircaloy cladding
(`corrosion byPatch` with `ZircaloyOuterCorrosion`). Each sub-case compares
the oxide thickness computed by OFFBEAT with a reference that integrates the
same rate equations, and `test.py` in each folder prints the error and
`Test passed` or `Test failed`.

| Sub-case | What is checked | Reference | OFFBEAT error |
|---|---|---|---|
| `fixedInnerHeatFlux` | 1D rodlet, 1000 days, `EPRI-KWU-CE`; the oxide resistance raises the interface temperature; Kingery and MATPRO oxide conductivity | `calculateOxidation.py`, `calculateOxidationMatpro.py` | 0.005%, 0.010% |
| `fixedInterfaceTemperature` | uniform 603.15 K for 800 days, cubic then linear growth; `EPRI-KWU-CE`, `MATPRO-CORROS-PWR`, `MATPRO-CORROS-BWR` | analytic solution, `calculateOxidation.py` | < 0.001% |
| `kineticsModels_lowT_01` | 620 K outer surface and 0–150 W/cm² heat flux, 1000 days; four low-temperature models; `fixedTemperature` outer condition counts the oxide once | Almarshad (1990) case, `calculateOxidation.py` | within the 0.02% tolerance |
| `kineticsModels_highT_01` | 700–2300 K along a bar, 1000 s; Baker-Just, Cathcart-Pawel, Leistikow | rate laws | within the 0.1% tolerance |
| `kineticsModels_highT_02` | 800 °C cube versus time; same three models | rate laws, FRAPTRAN-2.0 Fig. F.2 | within the 0.1% tolerance |

Options of the corrosion models are documented in the YAML files next to the
sources in `src/offbeatLib/corrosion`.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-corrosion-purple.svg)]()
