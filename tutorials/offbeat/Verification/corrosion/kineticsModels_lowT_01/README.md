# Verification of low temperature oxidation models

This case is based on one of the cases included in the thesis of Almarshad[^1].
A zircaloy sample is subjected to a fixed outer (right) surface temperature of 620 K
and a constant heat flux at the inner (left) surface. The buildup of corrosion on
the outer surface is simulated for 1000 days.
The influence of the heat flux on the oxide thickness and interface temperature is
shown in the figures below for the low temperature oxidation models.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Layout of the Zircaloy sample with imposed heat flux on the left and fixed temperature on the right</figcaption>
</figure></div>

The final oxide thickness and interface temperature are compared with
`calculateOxidation.py`, which integrates the same equations for the steady
1D heat flux through the oxide. The MATPRO PWR case at 150 W/cm² is run a
second time with a `fixedTemperature` condition on the outer surface instead
of `fixedValue`, to check that the oxide resistance is counted only once
(through the `resistiveLayer` condition that the corrosion model sets on `k`).

<div style="text-align: center;"><figure>
<img src="heatFluxInfluence_EPRI-KWU-CE.png" alt="run test to generate figure" width="60%">
<figcaption>Calculated influence of heat flux on the oxide-metal interface temperature 
and its effect on the corrosion rate for the EPRI KWU/CE model</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="heatFluxInfluence_EPRI-SLI.png" alt="run test to generate figure" width="60%">
<figcaption>Calculated influence of heat flux on the oxide-metal interface temperature 
and its effect on the corrosion rate for the EPRI SLI model</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="heatFluxInfluence_MATPRO-CORROS-PWR.png" alt="run test to generate figure" width="60%">
<figcaption>Calculated influence of heat flux on the oxide-metal interface temperature 
and its effect on the corrosion rate for the MATPRO PWR model</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="heatFluxInfluence_MATPRO-CORROS-BWR.png" alt="run test to generate figure" width="60%">
<figcaption>Calculated influence of heat flux on the oxide-metal interface temperature 
and its effect on the corrosion rate for the MATPRO BWR model</figcaption>
</figure></div>

[^1]: A. Almarshad, A Model For Waterside Oxidation of Zircaloy Fuel Cladding in 
      Pressurized Water Reactors, PhD thesis, Oregon State University, 1990
