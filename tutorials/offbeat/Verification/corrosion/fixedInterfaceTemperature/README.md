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

The case is run with the `EpriKwuCe`, `MatproCorrosPwr` and
`MatproCorrosBwr` models. The oxide thickness after 800 days is compared
with the analytic solution of `calculateOxidation.py`.

<div style="text-align: center;"><figure>
<img src="oxideThickness.png" alt="run test to generate figure" width="100%">
<figcaption>Oxide thickness versus time for the three models: OFFBEAT and the analytic solution</figcaption>
</figure></div>

After 800 days OFFBEAT gives 2.159, 7.926 and 18.764 µm, equal to the
analytic values to the 6 digits written (`test.py`, tolerance 0.1 %).
