.. _neutronics_tipsAndTricks:

Tips and tricks
---------------

.. note ::

    ``defaultPrec`` field has 1/m3 units except for the adjoint solver that 
    needs 1/m2/s.

.. note ::

    In point kinetics, ``power`` (in *reactorState*) MUST be the same as the one 
    used for reaching the steady-state. As power, the neutronics module uses what it finds 
    under *powerDensity*, or under the *powerDensity* of the *fluidRegion* if it 
    does not find a *powerDensity* in the *neutroRegion*. These fields are
    rescaled by the ratio of the computed power to the previous one, so at the
    start of a transient ``power`` mainly sets the power that is printed and
    plotted. It enters the calculation through the decay power, which is
    subtracted from it to give the fission power, and on a restart, where it is
    the power of the interrupted run.
