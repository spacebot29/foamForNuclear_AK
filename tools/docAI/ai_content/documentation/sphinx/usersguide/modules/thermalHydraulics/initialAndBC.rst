.. _userguide_thermalhydraulics_initialAndBC:


Initial and boundary conditions
-------------------------------

Initial and boundary conditions follow the usual OpenFOAM logic for
one- and two-phase solvers. OpenFOAM provides most of the boundary
conditions required for thermal-hydraulics models. In addition, the
thermal-hydraulics module of foamForNuclear includes a few custom boundary
conditions:

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../cppapi/generated/fvPatchFields/thermalHydraulics/**


.. raw:: html

   <br><br>


Power densities can be provided to the :ref:`onePhase <onePhase>`,
:ref:`onePhaseLegacy <onePhaseLegacy>`, and :ref:`twoPhase <twoPhase>`
solvers directly as fields in the initial time folder. There are two types
of power density:

- ``powerDensityLiquid`` is applied to the liquid.
- ``powerDensityStructure`` is applied to the structure and used by the
  :doc:`../../../../../cppapi/generated/porousMediaModels/phaseModels/structureModels/powerModels/powerModel`
  (see :ref:`structureProperties  <modules_thermalHydraulics_porousMedium_structureProperties>`).

.. note::

    In two-phase simulations with liquid fuel, assign ``powerDensity`` only
    to the liquid phase in the thermal-hydraulics model. The model should
    contain one liquid phase and one gas phase; otherwise, the power will be
    counted twice.


.. note::

    The power densities in the thermal-hydraulic sub-solver are ALWAYS the
    physical values. For instance, when the *nuclearFuelPin* model is used
    for pin-based reactors, ``powerDensity`` refers to the power density
    inside the fuel matrix. For liquid fuel, ``powerDensity`` refers to the
    power density in the liquid. These values are not smeared over the
    entire volume.


.. note::

    When calculating ``powerDensity`` using, for example, Serpent, divide it
    by the fuel fraction before supplying it to GeN-Foam (see
    :ref:`Neutronics <neutronics_the-reactorstate-dictionary>`).