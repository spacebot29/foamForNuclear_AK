Thermal solver
==============

The ``thermalSubSolver`` class handles heat-transfer modelling in the thermo-mechanics
module for solid regions in OFFBEAT and GeN-Foam.

The primary field is the temperature field, ``T``, measured in K. A ``T`` field file
must be present at the start of the simulation to define the internal field and its
boundary conditions.

-------------------------------------------------------------------------------

.. rubric:: Selection in ``solverDict``

Select the thermal solver in ``solverDict`` using the ``thermalSolver`` dictionary.
This dictionary is located in ``constant/`` for OFFBEAT and in
``constant/<regionName>/`` for GeN-Foam:

.. code-block:: cpp

   thermalSolver
   {
       type solidConduction;
       // additional options (if any)
   }

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following thermal solver models:

.. toctree::
   :maxdepth: 1
   :caption: Thermal solver models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/thermalSubSolver/*