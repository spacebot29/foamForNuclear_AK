# Conservation of volume for an expanding cylinder

The [expanding cylinder case](../thickCylinderExpansion/README.md) is used to confirm the conservation of
volume for the large strain solver of OFFBEAT[^1]. The first two seconds of the transient are considered and
the volume plotted versus time for the small strain and large strain solvers. The large strain solver 
conserves volume while the small strain does not.

<div style="text-align: center;"><figure>
<img src="volumes.png" alt="run test to generate figure" width="100%">
<figcaption>Volume of the expanding cylinder versus time</figcaption>
</figure></div>

[^1]: E. Brunetto et al., Extension of the OFFBEAT fuel performance code to finite strains and validation 
     against LOCA experiments, Nuclear Engineering and Design, Volume 406, May 2023, 112232, 
     https://doi.org/10.1016/j.nucengdes.2023.112232

## Verification thresholds

Consistent with the point above, the large-strain UpdLag solver's volume
error is checked against a tight ceiling (1%), while the small-strain
solver's (expected, large) volume error is only checked against a loose
ceiling (30%) — its purpose is to catch a further regression, not to assert
volume conservation. Both are also checked against the last known-good
snapshot (0.01 percentage points).
