.. _modules_thermalHydraulics_porousMedium_twoPhaseSpecific:

Sub-dictionaries specific to two-phase simulations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Two-phase simulations need a few additional entries in *phaseProperties*
compared to single-phase simulations:

- The keywords ``fluid1`` and ``fluid2`` give the names of the two fluids.
  The fields in the time folders carry these names after the dot (for
  instance ``alpha.liquid``, ``U.vapour``, ``T.liquid``), and so do the
  pair dictionaries of ``physicsModels`` and the files
  *thermophysicalProperties.<name>* and *turbulenceProperties.<name>*.
- One dictionary per fluid, named ``<name>Properties`` with the names
  given by ``fluid1`` and ``fluid2``.

Each of the two dictionaries can contain the following keywords:

.. list-table::
   :header-rows: 1
   :widths: 25 15 60

   * - Entry
     - Mandatory
     - Description
   * - ``stateOfMatter``
     - in practice
     - ``liquid`` or ``gas`` (default ``undetermined``). Every phase-change
       model, every interfacial-area model (also ``spherical``) and every
       fluid-fluid drag model except ``SchillerNaumann`` stops the run unless
       one fluid is ``liquid`` and the other ``gas``. The power density of
       the neutronics is deposited only in a ``liquid`` fluid.
   * - ``dispersedDiameterModel``
     - Y
     - Model of the diameter of the fluid where it is dispersed (bubbles or
       droplets): the templated ``constant`` (``value`` in m), ``byRegime``,
       or one of the :ref:`fluid diameter models <modules_thermalHydraulics_porousMedium_fluidDiameterModels>`.
   * - ``residualAlpha``
     - N
     - Residual phase fraction, used as a lower limit of the phase fraction in
       the momentum coefficients of the pressure equation and in the
       correction of the turbulence model. Default :math:`10^{-6}`.
   * - ``thermoResidualAlpha``
     - N
     - Normalised phase fraction below which the energy of the fluid is
       brought to its value at the interfacial temperature, by a source in
       the equation or by a cut-off after the solution
       (``enthalpyStabilizationMode`` in ``PIMPLE``, see
       :ref:`twoPhase <twoPhase>`). It stabilises the temperature of a fluid
       that is being produced by phase change, which would otherwise follow
       from the energy of a vanishing phase. It is a fraction of the free
       volume (the structure excluded). Default 0 (no stabilisation).
   * - ``minXLM``, ``maxXLM``
     - N
     - Limits of the Martinelli parameter of the fluid, used by the two-phase
       friction multipliers and the Chen flow enhancement factor. Defaults
       :math:`10^{-4}` and 1/``minXLM``.
   * - ``initialAlpha``
     - N
     - Phase fraction of the fluid by cell zone, as ``<zone> <value>;``
       entries, set at the start of the run.

At start-up, if only one of the files ``alpha.<fluid1>``, ``alpha.<fluid2>``
is in the start time, the other phase fraction is set to 1 minus it; both
are then scaled so that their sum is 1 - ``alpha.structure``.
``writeRestartFields`` is an entry of *controlDict*, not of these
dictionaries (see :ref:`solution control <solutionControlGF>` and
:ref:`twoPhase <twoPhase>`).

An example of dictionary is reported below:

.. code :: cpp

    fluid1 "liquid";
    fluid2 "vapour";

    liquidProperties
    {
        stateOfMatter   liquid;
        residualAlpha   1e-6;
        dispersedDiameterModel
        {
            type    constant;
            value   0.01;
        }
    }

    vapourProperties
    {
        stateOfMatter       gas;
        thermoResidualAlpha 0.1;
        dispersedDiameterModel
        {
            type    constant;
            value   0.01;
        }
    }

.. toctree::
   :maxdepth: 1

   fluidDiameterModels
