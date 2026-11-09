# Hydrogen pickup from waterside oxidation

A 1 mm high 1D fuel rodlet (UO2 fuel, Zircaloy cladding with a constant
conductivity of 16 W/m/K) is irradiated for 1000 days with a linear heat
generation rate that decreases from 230 to 180 W/cm. The cladding oxidises
with the `EpriKwuCe` kinetics, and 20% of the hydrogen released by the
oxidation reaction enters the cladding (`oxidePickupFraction` condition on
`Css`). Hydrogen is transported with the `HNGD` model.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Layout of the 1D wedge rodlet with hydrogen pickup from the oxidation reaction</figcaption>
</figure></div>

Each oxidised zirconium atom releases four hydrogen atoms, so the mass
balance links the average hydrogen concentration to the final oxide
thickness and to the cladding surface-to-volume ratio. The final average
total concentration is compared with this value. The split between hydrogen
in solid solution and in hydrides is checked against regression values.

<div style="text-align: center;"><figure>
<img src="timePlot.png" alt="run test to generate figure" width="100%">
<figcaption>Volume-average hydrogen in solid solution (Css), in hydrides (Cpp) and in total, with the mass balance from the oxide thickness</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="C_profile.png" alt="run test to generate figure" width="100%">
<figcaption>Hydrogen across the cladding wall at 1000 days (x from the inner surface), with the solubility limits TSSd and TSSp</figcaption>
</figure></div>

After 1000 days the average total hydrogen is 517.70 wt.ppm against
517.62 wt.ppm from the mass balance (0.015 %, tolerance 0.1 %).
