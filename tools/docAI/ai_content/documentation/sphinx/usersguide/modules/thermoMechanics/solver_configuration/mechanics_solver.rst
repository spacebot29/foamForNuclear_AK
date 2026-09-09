Mechanics solver
================

The ``mechanicsSubSolver`` class solves the solid-mechanics problem in the
thermo-mechanics module (the OFFBEAT or GeN-Foam solid region), namely, the balance
of linear momentum.

The primary field is the displacement. Depending on the solver formulation, this is
represented by:

* ``D``: total displacement (m)
* ``DD``: incremental displacement (m)

The corresponding displacement-field file must be present at the start of the
simulation to define the internal field and boundary conditions.

-------------------------------------------------------------------------------

.. rubric:: Selection in ``solverDict``

The mechanics solver is selected in ``solverDict`` through the ``mechanicsSolver``
dictionary. This dictionary is located in ``constant/`` for OFFBEAT and in
``constant/<regionName>/`` for GeN-Foam:

.. code-block:: cpp

   mechanicsSolver
   {
       type smallStrain;
       // additional options (if any)
   }

.. note::

   The mechanics solver often benefits from using the
   :doc:`multi-material interface correction <multi_material_correction>`
   to improve accuracy across material boundaries.

-------------------------------------------------------------------------------

.. warning::

   When using an incremental or updated formulation, boundary and initial conditions
   **must** be defined for ``DD`` rather than for ``D``. In these cases, ``D`` does
   not need to be present in the initial time folder because it is reconstructed
   during the simulation. The linear solver settings and residual controls must also
   be provided for ``DD`` in the system solution dictionaries.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following mechanics solvers:

.. toctree::
   :maxdepth: 1
   :caption: Mechanics solver models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/*

-------------------------------------------------------------------------------

The multi-material interface correction (the ``multiMaterialCorrection`` sub-dictionary)
is documented separately:

.. toctree::
   :maxdepth: 1
   :caption: Multi-material interface correction

   multi_material_correction