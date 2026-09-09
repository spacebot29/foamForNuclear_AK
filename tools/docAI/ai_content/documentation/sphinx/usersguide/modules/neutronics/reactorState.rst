.. _neutronics_the-reactorstate-dictionary:

The *reactorState* dictionary
-----------------------------

The *reactorState* dictionary is found under the *timeFolder/uniform/*
subfolder. Its main keywords are:

:keff: is used in the spatial kinetics solvers as an initial guess for ``keff``
       during an eigenvalue calculation. It is then updated automatically at
       each time step (i.e., during each power iteration) with the calculated
       value of ``keff``. During a transient calculation with the spatial
       kinetics solvers, ``keff`` is instead used to divide the neutron source
       term and is not updated during the simulation. Typically, a spatial
       kinetics transient simulation is preceded by an eigenvalue calculation.
       The resulting ``keff`` is the value that makes the reactor critical in
       the subsequent transient simulation. ``keff`` is disregarded by the
       point kinetics sub-solver.
:power: is used in the spatial kinetics solvers as the target power during an
        eigenvalue calculation. It is also used by the point kinetics
        sub-solver, but only to plot the results correctly. The neutronics
        module obtains the power from ``powerDensity`` in the *neutroRegion*,
        or from ``powerDensity`` in the *fluidRegion* if it does not find
        ``powerDensity`` in the *neutroRegion*. To plot point kinetics results
        correctly, ``power`` must be consistent with these power densities.
:precursorPowers: can be read by the point kinetics sub-solver when the user
                  wishes to set the initial precursor concentrations. If it is
                  not found, the precursor concentrations are initialized in
                  equilibrium with the starting conditions (i.e., a steady
                  state is assumed), :math:`C_i(0) = \frac{\beta_i}{\lambda_i \Lambda} \text{power}`.

The point kinetics sub-solver also writes and re-reads the reference state used
to evaluate the feedback reactivities. This ensures that a restart resumes
from a consistent condition:

:TFuelRef, TCladRef, TCoolRef, rhoCoolRef, TStructRef, TStructMechRef, TDrivelineRef:
    are the reference temperatures and coolant density against which the
    feedback reactivities are computed (:math:`\alpha_x (x - x^{ref})`). They
    are established at the first time step of a run, defaulting to the current
    field values if they are absent, and are stored here. On a restart, they
    are read from *reactorState*, so the feedback baseline is preserved rather
    than reset to the values at the restart time. Any of them may also be set
    manually to impose a specific reference.
:precEquilibriumReactivity: (liquid fuel only) is the reactivity offset that
    makes the circulating-fuel configuration critical at the start of the
    transient, :math:`\rho_{eq} = \beta_{tot} - \beta_{tot}^{eff}`. It is
    computed once, when the equilibrium precursor distribution is initialized
    (``initPrecursorsLiquidFuel true`` in *nuclearData*), and is stored here.
    On a restart, it is read back, so the potentially hours-long equilibrium
    solve does not have to be repeated. Initialize once with the flag enabled,
    then restart subsequent transients with the flag disabled to reuse the
    stored value together with the persisted precursor fields. See the
    point-kinetics solver documentation for the complete run-once/restart-many
    workflow.


All neutronics models can be used for liquid-fuel reactors. This option can be
activated using the ``liquidFuel`` keyword in
*/constant/(nameOfNeutronicsRegion)/neutronicsProperties*. In such cases,
ensure that appropriate boundary conditions are set for the precursors.

A commented *reactorState* can be found in `3D_SmallESFR
<https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/0/uniform/reactorState>`_.

.. note ::

    In parallel calculations, the updated *reactorState* can be found in
    *timeStep/uniform/*.


.. warning ::

    The *powerDensity* file written to disk contains the power density calculated
    by neutronics (``sigmaPow<g>`` multiplied by ``flux<g>``), divided by the
    ``fuelFraction`` specified in *nuclearData*. Therefore, it provides the
    power density in the fuel rather than distributing it over the
    cross-section homogenization region. For example, if the model is an
    assembly with its own one-group cross-section set and the fuel fraction is
    specified as 0.3, ``powerDensity`` is equal to:

    .. math::

        q''' = \frac{\sum_g \kappa_g \Sigma_{f,g} \phi_g}{\alpha_{fuel}} = \frac{\sum_g \text{sigmaPower}_g \times \text{flux}_g}{\text{fuelFraction}}