# Heating and Cooling Test Case

A Zircaloy sample is precharged with 200 wt.ppm. of hydrogen and then repeatedly cooled from 650 K to 300 K at different cooling rates. The TSSp and TSSd curves from BISON are used. The hydrogen behaviour is summarised in the figure below. The results agree well with the reference provided by Passelaigue[^1].

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Layout of the cubic sample and the imposed temperature cycles (cooling rates in K/min)</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="Css_log.png" alt="run test to generate figure" width="50%">
<figcaption>Hydrogen concentration behaviour for different heating and cooling rates</figcaption>
</figure></div>

`test.py` checks the physics of the HNGD model on this case:

- hydrogen is conserved (Css + Cpp = 200 wt.ppm within 0.01%);
- at the end of each 1 K/min heating (650 K) the hydrides are dissolving and
  Css lies on TSSd (137.6 wt.ppm) within 1%; OFFBEAT is within 0.06%;
- at the end of each cooling (300 K) Css lies on TSSp (1.3 wt.ppm) within 2%;
- the peak supersaturation max(Css/TSSp) of a cooling does not grow when the
  cooling is slower; OFFBEAT gives 1.21, 1.03, 1.00 and 1.00 for 100, 10, 1
  and 0.1 K/min.

[^1]: F. Passelaigue et al., Implementation and Validation of the Hydride Nucleation-Growth-Dissolution (HNGD) model in BISON, Journal of Nuclear Materials Volume 544, February 2021, 152683, https://doi.org/10.1016/j.jnucmat.2020.152683
