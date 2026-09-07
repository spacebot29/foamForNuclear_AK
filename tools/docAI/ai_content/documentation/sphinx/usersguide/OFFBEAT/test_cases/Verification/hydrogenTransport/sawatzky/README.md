# Sawatzky Problem

Time-dependent hydrogen distribution in a precharged Zircaloy-2 specimen under a fixed temperature gradient, based on the work of Sawatzky.[^1]

The case considered is a 25.4 mm-long rectangular specimen, initially charged with 64 ppm hydrogen and annealed for 41 days in a constant temperature gradient. The cold- and hot-end temperatures are 157&deg;C and 454&deg;C, respectively.

The approximate analytical solutions are:

* At the cold, two-phase end:

$$
N = C_0 e^{-\frac{Q^*}{RT}}
$$

* At the hot, single-phase end:

$$
N = N_i + \frac{K^2 D_0 N_0 \left(\Delta H + Q^*\right)}{RT^4}
      \left(\frac{\Delta H + Q}{R}-2T\right) t e^{-\frac{\Delta H + Q}{RT}}
$$

where:

- $N$ is the total hydrogen concentration.
- $R$ is the universal gas constant.
- $T$ is the temperature.
- The hydrogen diffusion coefficient is defined as $D = D_0 e^{-\frac{Q}{RT}}$.
- $D_0$ is the frequency factor.
- $Q$ is the activation energy for diffusion.
- $Q^*$ is the heat of transport.
- $\Delta H$ is the heat of mixing.
- $N_0$ and $C_0$ are unknown constants fitted to the problem.

<div style="text-align: center;"><figure>
<img src="C_41.0d.png" alt="run test to generate figure" width="50%">
<figcaption>Hydrogen profiles after 41 days</figcaption>
</figure></div>

[^1]: A. Sawatzky, *Hydrogen in Zircaloy-2: Its Distribution and Heat of Transport*, Journal of Nuclear Materials, 2(4), 321–328 (1960).