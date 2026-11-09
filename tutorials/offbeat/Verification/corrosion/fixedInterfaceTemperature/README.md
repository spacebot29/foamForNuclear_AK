# Oxidation at a fixed interface temperature

The temperature of a Zircaloy cladding is uniform and fixed at 603.15 K for
800 days, with no heat flux. The metal/oxide interface temperature is
therefore known and constant, and the low temperature oxidation models have an
analytic solution: cubic growth up to the transition thickness, then linear
growth.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Layout of the cladding wedge with fixed outer temperature and no heat flux</figcaption>
</figure></div>

The case is run with the `EPRI-KWU-CE`, `MATPRO-CORROS-PWR` and
`MATPRO-CORROS-BWR` models. The oxide thickness after 800 days is compared
with the analytic solution of `calculateOxidation.py`.
