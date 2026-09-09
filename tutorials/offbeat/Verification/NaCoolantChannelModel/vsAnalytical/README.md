# Sodium coolant channel — analytical verification

Verifies the sodium coolant channel HTC model against the analytical
temperature profile for a 1D channel with a sinusoidal power density
distribution. Checks the RMSE between OFFBEAT's computed sodium temperature
and the analytical solution against a physically-set ceiling (1 K) and
against the last known-good snapshot (0.01 K), since no author-set
acceptance threshold existed for this RMSE originally.
