.. _userguide_neutronics_quadratureSet:

The *quadratureSet* dictionary
------------------------------

The *quadratureSet* dictionary provides the quadrature set used for discrete
ordinates calculations. It is located under
*constant/(neutronicsRegionName)/*. Examples of three different quadrature
sets can be found in the tutorial `Godiva_SN
<https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/Godiva_SN/constant/neutroRegion/>`_.
S4 and S8 Chebyshev–Legendre quadrature sets can be found in `Godiva_SN
<https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tools/chebichevLegendreQuadratureSets/>`_.

The following entries are used to set the *quadratureSet* dictionary:

:discreteDirectionsOct: An integer representing the number of directions per octant.
:directionUxOct: A list of scalar values representing the direction cosines along the
                 X-axis. The length of the list must equal the value specified for
                 ``discreteDirectionsOct``.
:directionUyOct: A list of scalar values representing the direction cosines along the
                 Y-axis. The length of the list must equal the value specified for
                 ``discreteDirectionsOct``.
:directionUzOct: A list of scalar values representing the direction cosines along the
                 Z-axis. The length of the list must equal the value specified for
                 ``discreteDirectionsOct``.
directionWeightsOct: A list of scalar values representing the directional weights.
                     The length of the list must equal the value specified for
                     ``discreteDirectionsOct``.