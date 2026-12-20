# PSBT test series 1: void fraction in a PWR subchannel

Validation of the two-phase solver (`twoPhase`) against the steady void
fractions of test series 1 of the OECD/NRC PSBT benchmark (NUPEC PWR
subchannel tests, Phase I Exercise 1: central subchannel S1), 12 of its 16
runs, at 9.8 to 16.6 MPa. The four runs at 5.0 and 7.4 MPa (1.5221,
1.5222, 1.6221, 1.6222, inlet at 189 to 244 C) are left out: there the
liquid density of the tutorial, a fit for 280 to 340 C, is 13 to 24 % low.

## Case

Each run is a copy of the tutorial `featureCases/1D_PSBT_SC/Phase_Ex1_12223`
(run 1.2223 of the series) made by `setup.py` with the conditions of
`series1.dat`: outlet pressure, inlet temperature, inlet velocity (the mass
flux divided by the liquid density of the tutorial at the inlet
temperature), power density (scaled with the test power) and the molar
mass of the ideal-gas vapour, set so that the vapour has the IAPWS-IF97
density of saturated steam at the saturation temperature of the run. The
runs end at 3 s, when the void fraction no longer changes (the tutorial
stops at 0.6 s). `Allrun` runs the 12 runs, up to 12 at a time (`NJOBS`),
then `check.py`.

The void fraction is compared at 1.4 m above the start of the 1.555 m
heated length, where the CT scanner measures it (NEA/NSC/DOC(2012)1): the
normalised vapour fraction is interpolated between the centres of cells 67
and 68 of the tutorial mesh.

## Checks

- every run ends normally;
- the void fraction of each run within 0.20 of the measurement;
- the mean error within 0.05 and the sample standard deviation of the
  errors within 0.08.

The measurement uncertainty is 0.03 (1 sigma). The bands of the mean and of
the spread are about 1.3 times the present values, so that a change of the
two-phase models that degrades the agreement fails the case.

## Result

With `adjust true` in the latent-heat model (the default) and `Bestion`
interfacial drag with `maxProfileSlip` 20: mean error -0.040, sample
standard deviation 0.060, largest error -0.150 (run 1.2423). Run time
30 s with 12 runs at a time.

In run 1.2422 the outlet cell is the first to boil, and it keeps an
evaporation rate of about 4100 kg/(m3 s), 36 times that of the cell
upstream, with subcooled liquid (585.7 K against 611 K upstream); the void
fraction at 1.4 m is 0.215. Runs of the same inputs that start boiling
differently end without this state (0.228 at 1.4 m, mean error of the series
-0.039, deviation 0.062): the onset of boiling in the first boiling cell is a
limitation of the solver (see the limitations page of the thermal-hydraulics
guide).

## References

- OECD/NEA, *International Benchmark on Pressurised Water Reactor Sub-channel and Bundle Tests, Volume II: Benchmark Results of Phase I: Void Distribution*, NEA/NSC/R(2015)4 (2016): conditions, Table 3.2.1-1; measured void fractions, Table AI-1.
- OECD/NEA, *OECD/NRC Benchmark Based on NUPEC PWR Sub-channel and Bundle Test (PSBT), Volume I: Experimental Database and Final Problem Specifications*, NEA/NSC/DOC(2012)1 (2012): position of the CT scanner and its uncertainty.
