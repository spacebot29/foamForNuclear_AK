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


Power can be provided to the :ref:`onePhase <onePhase>` and :ref:`twoPhase <twoPhase>` solvers directly as fields in the initial time folder, or mapped from the neutronics. There are two fields, both a power per unit cell volume [W/m\ :sup:`3`], as every source of the porous-medium equations:

   - ``cellPowerDensityLiquid`` is given to the liquid
   - ``cellPowerDensityStructure`` is given to the structure and used by the :doc:`../../../cppapi/generated/porousMediaModels/phaseModels/structureModels/powerModels/powerModel` (see :ref:`structureProperties  <modules_thermalHydraulics_porousMedium_structureProperties>`). 

Each power model turns it into the power density it needs with its own
geometry: ``nuclearFuelPin`` heats its fuel with it over the fuel fraction of
the pins, :math:`\alpha (r_{fo}^2 - r_{fi}^2)/r_{co}^2`, and
``lumpedNuclearStructure`` its nodes with it over the structure fraction
:math:`\alpha`. The power given is the volume integral of the field (times
``fractionOfPowerFromNeutronics``). A power computed with another code, for
instance Serpent, is given per unit cell volume as it is.

.. note::

    In two-phase simulations with liquid fuel, ``cellPowerDensityLiquid`` is
    given to every fluid whose state of matter is liquid, each with the share
    of its phase fraction in the fluid. The share of a gas phase is not given
    to any fluid.

.. note::

    Earlier versions used ``powerDensityStructure`` and
    ``powerDensityLiquid``, per unit volume of the structure (or of the fuel)
    and of the fluid. A start time with these fields stops the run; multiply
    them by the volume fraction to which they refer and rename them.


