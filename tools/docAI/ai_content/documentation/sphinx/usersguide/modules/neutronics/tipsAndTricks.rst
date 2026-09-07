.. _neutronics_tipsAndTricks:

Tips and tricks
---------------

.. note ::

    The ``defaultPrec`` field has units of 1/m3, except in the adjoint solver,
    which requires units of 1/m2/s.

.. note ::

    In point kinetics, ``power`` (in *reactorState*) MUST match the power value
    used to reach the steady state. The neutronics module uses the value found
    under *powerDensity*, or under the *powerDensity* of the *fluidRegion* if
    it does not find *powerDensity* in the *neutroRegion*. The ``power`` field
    does not enter the calculation; it is used only to plot the results.