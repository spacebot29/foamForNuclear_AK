.. _userguide_thermalhydraulics_initialAndBC:


Initial and boundary conditions
-------------------------------

Initial and boundary conditions adopt the usual OpenFOAM logic for one- and two-phase solvers.
The onePhase and twoPhase solvers need ``p_rgh`` in the start time; ``p`` is
optional and, when absent, is created from ``p_rgh`` with the boundary types of
``p_rgh``. ``U`` is the interstitial velocity of the fluid (see
:ref:`onePhase <onePhase>`). With onePhase, do not combine
``fixedFluxPressure`` on ``p_rgh`` with ``zeroGradient`` on ``U``: use
``zeroGradient`` for ``p_rgh`` where ``U`` is ``zeroGradient``.

OpenFOAM provides most of the boundary conditions one may need for
thermal-hydraulics models. In addition, a few boundary conditions have been
included in the thermal-hydraulics module of foamForNuclear:

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../cppapi/generated/fvPatchFields/thermalHydraulics/**
   ../../../cppapi/generated/porousMediaModels/fvPatchFields/**


.. raw:: html

   <br><br>


Power densities can be provided to the :ref:`onePhase <onePhase>` and :ref:`twoPhase <twoPhase>` solvers directly as fields in the initial time folder. There are two types of power densities [W/m\ :sup:`3`]:

   - ``powerDensityLiquid`` is given to the liquid
   - ``powerDensityStructure`` is given to the structure and used by the :doc:`../../../cppapi/generated/porousMediaModels/phaseModels/structureModels/powerModels/powerModel` (see :ref:`structureProperties  <modules_thermalHydraulics_porousMedium_structureProperties>`). 

.. note::

    In two-phase simulations with liquid fuel, ``powerDensityLiquid`` is given
    to every fluid whose state of matter is liquid. Use one liquid and one gas:
    with two liquids the power is counted twice.


.. note::

    The power densities in the thermal-hydraulic sub-solver are ALWAYS the
    physical ones: for instance, when the *nuclearFuelPin* model is used for
    pin-based reactors, *powerDensity* refers to the power density inside the
    fuel matrix. For liquid fuel, the *powerDensity* is the power density in the
    liquid. They are not the power densities smeared over the whole volume.

.. note::

    If calculating the powerDensity using e.g. Serpent, one has to divide it by
    the fuel fraction before feeding it to GeN-Foam (see
    :ref:`Neutronics <neutronics_the-reactorstate-dictionary>`)


