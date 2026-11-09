Solver configuration
====================

The thermo-mechanical equations and auxiliary physics solved in a simulation
are defined through the ``solverDict`` dictionary.

This file specifies:

* which physics are active,
* which models are selected and their parameters,
* the mapping between mesh regions and the corresponding material
  definitions, including the property models assigned to each region.

Although materials are declared in this dictionary, their behaviour and
available models are documented separately in :doc:`../materials/index`.

-------------------------------------------------------------------------------

.. rubric:: Location of ``solverDict``

The location of the dictionary depends on how the module is used.

* **Standalone (OFFBEAT)**::

    constant/solverDict

* **Multi-physics (GeN-Foam)**::

    constant/<regionName>/solverDict

Apart from the folder path, the structure and keywords are identical.

-------------------------------------------------------------------------------

.. rubric:: General organization

Each physics is configured through its own subdictionary.
Within that block, the entry ``type`` selects the runtime model, while
additional keywords provide the parameters required by that model.

If a physics dictionary is not present, the corresponding physics is
assumed to be deactivated.

.. note::

   At present, the thermal and mechanical solvers cannot be fully disabled.
   If their dictionaries are omitted, the module falls back to a ``constant``
   mode: fields are read (if present) and made available, but no governing equation is solved.

A simplified example is shown below.

.. code-block:: cpp

    thermalSolver
    {
        type solidConduction;
    }

    mechanicsSolver
    {
        type smallStrain;
        forceSummary on;
    }

    burnup
    {
        type Lassmann;
    }

    fissionGasRelease
    {
        type SCIANTIX;
    }

    materials
    {
        fuel
        {
            material UO2;
            conductivityModel UO2Matpro;
        }

        cladding
        {
            material Zircaloy;
        }
    }

-------------------------------------------------------------------------------

.. rubric:: Runtime selection principle

For each physics block, the ``type`` entry corresponds to a model
registered in the library.

At runtime, the framework instantiates the appropriate implementation
based on this keyword.

If a model requires additional inputs, they are specified in the same
dictionary.

-------------------------------------------------------------------------------

.. rubric:: Materials selection

The ``materials`` subdictionary assigns a material definition to each
``cellZone`` of the mesh.

While the mapping is declared in ``solverDict``, the description of
available material types and property models is provided in
:doc:`../materials/index`.

Conceptually:

* solver blocks → define **which equations and global models are active**
* materials → define **how matter behaves locally**

-------------------------------------------------------------------------------

.. rubric:: Output selection

By default every field of the region is written at each write time: about
25 fuel-performance and mechanics fields, even when only the temperature is
solved. The optional entry ``writeFields`` of ``solverDict`` (or of
``thermoMechanicalProperties`` for a GeN-Foam ``extendedThermoMechanics``
region without ``solverDict``) limits the output to the listed fields.
Names and regular expressions are accepted; each region has its own
selection; without the entry nothing changes.

.. code-block:: cpp

    // Thermal wall: write only the temperature and the heat source
    writeFields     (T Q);

The selection is applied after each solution of the region, so it also
covers fields created after start-up. It only removes fields: the mesh, the
``uniform`` data and other non-field objects are written as before.

.. warning::

   A restart reads its state from the fields of the start time, so they must
   be in the list. For example ``T``, and ``Q`` with ``heatSource constant``,
   for a thermal wall; ``D`` and the history fields of the mechanics and of
   the material models when the mechanics is solved. The list for each
   solver and model is on the page of :ref:`fieldWriteSelection`. When in
   doubt, do not restrict the output at the times you may restart from.

-------------------------------------------------------------------------------

The following pages describe the available models for each physics.

.. toctree::
   :maxdepth: 1
   :caption: Physics models

   thermal_solver
   mechanics_solver
   burnup
   heat_source
   fast_flux
   fission_gas_release
   gap_gas
   corrosion
   element_transport/index
   rheology
   slice_mapper
   neutronics_solver
