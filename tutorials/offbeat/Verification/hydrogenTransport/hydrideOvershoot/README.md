# Hydride dissolution limiter (large time step)

A 10 mm Zircaloy bar (1D, 100 cells) is held at a uniform 600 K, where the
BISON curves give TSSd = 79.6 wt.ppm and TSSp = 202 wt.ppm. Both ends are
closed (no hydrogen flux). At the start the left half holds Css = 150 wt.ppm
in solution and Cpp = 100 wt.ppm as hydrides (between TSSd and TSSp: the
hydrides grow), the right half Css = 20 wt.ppm and Cpp = 50 wt.ppm (below
TSSd: the hydrides dissolve). The mean total hydrogen is 160 wt.ppm.

<div style="text-align: center;"><figure>
<img src="layout.svg" alt="run test to generate figure" width="100%">
<figcaption>Bar, initial hydrogen and temperature</figcaption>
</figure></div>

The time step is 1000 s, about 16 times the time hydrogen needs to diffuse
across one cell (0.1 mm, D = 1.6e-10 m2/s). In one step the dissolution rate
of a cell below TSSd can then ask for more hydrogen than its hydrides hold,
because diffusion carries the dissolved hydrogen on to the neighbours. HNGD
limits this: a cell whose hydrides would become negative dissolves exactly the
hydrides it holds in that step, and the step is solved again. The case is the
test of this limiter; the HNGD debug switch (`DebugSwitches { HNGD 1; }` in
`controlDict`) prints in how many cells it acts.

Expected result: hydrogen is conserved, no concentration becomes negative,
and the bar ends in equilibrium with Css = TSSd everywhere and the hydrides
left in the left half (the right half holds 70 wt.ppm, below TSSd, so its
hydrides dissolve and it fills up to TSSd from the left). The large step must
also give the same answer as a small step: `Allrun` repeats the first 1e5 s
with a 10 s step (folder `smallStep`; a 1 s step changes Css by less than
0.005 wt.ppm, so 10 s is converged).

<div style="text-align: center;"><figure>
<img src="Css.png" alt="run test to generate figure" width="50%">
<figcaption>Hydrogen in solution along the bar</figcaption>
</figure></div>

<div style="text-align: center;"><figure>
<img src="Cpp.png" alt="run test to generate figure" width="50%">
<figcaption>Hydrides along the bar</figcaption>
</figure></div>

`test.py` checks that the limiter acts (102 cells), the hydrogen balance
(within 0.01%), that no concentration is negative, Css = TSSd within 0.1% at
3e6 s, and, at 1e5 s, that the 1000 s step stays within 0.5 wt.ppm of the
10 s step for Css and within 0.5% for the hydride inventory. OFFBEAT gives
0.11 wt.ppm and 0.03%; only the position of the dissolution front differs,
by about one cell.
