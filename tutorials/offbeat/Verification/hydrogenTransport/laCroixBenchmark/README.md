# La Croix Benchmark

Experimental studies of Lacroix [^1] to study the behaviour of hydrogen in a cold-worked stress-relieved Zircaloy-4 sheet subjected to repeated heating and cooling cycles.
The sample is initially charged with 254 wt.ppm of hydrogen.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Layout of the cubic sample and the imposed temperature history</figcaption>
</figure></div>

The OFFBEAT simulation is run using the following fitted TSSp and TSSd curves.

$$
    TSSp = 6.8 \times 10^4 e^{\frac{29770}{RT}}
$$

$$
    TSSd = 1.6552 \times 10^6 e^{\frac{50660}{RT}}
$$

The temperature history and the resulting hydrogen concentration are shown below.

<div style="text-align: center;"><figure>
<img src="T.png" alt="run test to generate figure" width="50%">
<figcaption>Temperature history for the experiment of Lacroix</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="Css.png" alt="run test to generate figure" width="50%">
<figcaption>Hydrogen concentration history for the experiment of Lacroix</figcaption>
</figure></div>


`test.py` checks that hydrogen is conserved (Css + Cpp = 254 wt.ppm within
0.02%) and compares Css with the measurements: each cycle is split at its
highest temperature into a heating and a cooling branch, and the computed
Css is interpolated at the measured temperatures of the same branch. The
root-mean-square difference over the 165 measured points must stay below
12 wt.ppm (about 5% of the charge); OFFBEAT gives 8.9 wt.ppm.

[^1]: E. La Croix et al., Experimental determination of zirconium hydride precipitation and dissolution in zirconium alloy, Journal of Nuclear Materials, Volume 509,  October 2018, Pages 162-167
