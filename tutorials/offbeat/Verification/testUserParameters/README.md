# User parameters (behavioral model perturbation factors)

Verifies that OFFBEAT's user-settable perturbation factors on behavioral
models (`F_epsilonDensification`, `F_epsilonRelocation`,
`F_epsilonSwelling`) correctly propagate into the solution. A single fuel
rod case is run with all three factors set to 1.25 and the resulting
centerline temperature is compared to a previously-verified reference value
(1040.01 K), with a 0.5% tolerance.

> **Known issue:** currently failing — computed temperature is 1064.89 K vs
> the 1040.01 K reference, a 2.39% relative error. This predates this
> registration into `Alltest` (first run performed while wiring this case
> up); root cause not investigated here.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-parameters-purple.svg)]()
