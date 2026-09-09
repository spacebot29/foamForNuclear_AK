# 1D Critical Heat Flux

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-twoPhase-blue.svg)]()


## Description

This tutorial provides two examples of 1-D channels with boiling water that reach
critical heat flux conditions: one with imposed power and one with imposed
temperature.

For the imposed-power case, the power is gradually increased and then
decreased to reproduce the well-known hysteresis caused by the boiling crisis.

For the imposed-temperature case, the temperature is increased over time. This
demonstrates that, with an imposed temperature, the system passes through the
Leidenfrost temperature.

The resulting heat flux versus wall temperature curves can be plotted using the
following script, which is available in each case folder:
``` bash
python3 printResults.py
```

**N.B. 1:** The CHF and post-CHF models have not yet been validated. Use them
with care.

**N.B. 2:** Currently, the critical heat flux can only be imposed as a constant
value. No models or lookup tables have yet been implemented to predict it.