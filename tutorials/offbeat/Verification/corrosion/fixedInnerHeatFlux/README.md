# Oxidation of a fuel rod cladding with heat flux

A 1 mm high 1D fuel rodlet (UO2 fuel, Zircaloy cladding with a constant
conductivity of 16 W/m/K) is irradiated for 1000 days. The linear heat
generation rate rises to 130 W/cm in one day and then decreases linearly to
100 W/cm at 1000 days. The cladding outer surface is cooled by water at
600 K with a heat transfer coefficient of 2e4 W/m2/K.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Layout of the 1D wedge rodlet: radii, linear heat generation rate history and waterside cooling</figcaption>
</figure></div>

The waterside oxide grows with the `EpriKwuCe` kinetics. The oxide layer
adds a thermal resistance (through the `resistiveLayer` condition that the
corrosion model sets on `k`), so the metal/oxide interface temperature, and
therefore the oxidation rate, increase as the oxide grows.

The oxide thickness after 1000 days is compared with `calculateOxidation.py`,
which integrates the same equations for a steady 1D heat flux through the
oxide.

The oxide conductivity is the default `Kingery` fit (about 2.0 W/m/K). The
`Allrun` repeats the case with `oxideConductivity { type MATPRO; }` (linear
fit, about 0.94 W/m/K): the interface is about 4 K hotter and the expected
oxide thickness after 1000 days rises from 21.86 to 23.99 µm
(`python3 calculateOxidation.py MATPRO`).

<div style="text-align: center;"><figure>
<img src="oxideThickness.png" alt="run test to generate figure" width="100%">
<figcaption>Oxide thickness versus time for both oxide conductivities: OFFBEAT and the reference integration</figcaption>
</figure></div>

After 1000 days OFFBEAT gives 21.864 µm (Kingery) and 23.990 µm (MATPRO),
within 0.005 % and 0.010 % of the reference (`test.py`, tolerance 0.1 %).
