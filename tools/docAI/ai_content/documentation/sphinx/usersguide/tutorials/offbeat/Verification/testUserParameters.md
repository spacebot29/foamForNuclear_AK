# User parameters (behavioral model perturbation factors)

This test verifies that OFFBEAT's user-settable perturbation factors for
behavioral models (`F_epsilonDensification`, `F_epsilonRelocation`, and
`F_epsilonSwelling`) are correctly propagated into the solution. A single-fuel-
rod case is run with all three factors set to 1.25. The resulting centerline
temperature is compared with a previously verified reference value of
1040.01 K, using a tolerance of 0.5%.

> **Known issue:** This test is currently failing. The computed temperature is
> 1064.89 K, compared with the reference value of 1040.01 K, corresponding to
> a relative error of 2.39%. This issue predates the case's registration in
> `Alltest`; the first run was performed while the case was being configured.
> The root cause has not been investigated here.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-parameters-purple.svg)]()