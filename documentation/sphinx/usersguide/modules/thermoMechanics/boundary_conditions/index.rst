Initial and Boundary Conditions
================================

Setting up **initial and boundary conditions** is crucial to ensure simulations
are physically meaningful and achieve proper convergence. In OFFBEAT, as in all
OpenFOAM applications, these conditions are defined in the field dictionary
files located in the ``0/`` folder (or the starting time folder). Each required
field must have a corresponding file containing the initial and boundary
conditions.

Required Fields
---------------

Most OFFBEAT simulations require initial and boundary conditions for the
following fields:

- **Temperature field** (``T``)
- **Displacement field**, which differs based on the solver:

  - ``D`` for total-field displacement solvers (e.g. ``smallStrain``,
    ``largeStrainTotLag``).
  - ``DD`` for incremental solvers (e.g. ``smallStrainIncrementalUpdated``,
    ``largeStrainUpdLag``).

Additional fields may need to be defined depending on the activated physics.
For instance, neutronics solvers require initial and boundary conditions for
``neutronFlux``, and element transport solvers may involve additional field
definitions.

.. note::

   When restarting a simulation, the code reads all field files and their
   initial/boundary conditions from the latest available time step. However,
   when starting a new simulation, only the mandatory fields (e.g. ``T`` and
   ``D``) are typically required. Defining additional fields is generally
   unnecessary and not recommended.

This guide focuses on the primary fields ``T`` and ``D``. Future updates will
expand coverage to other fields.

-------------------------------------------------------------------------------

Field File Structure
--------------------

An example of a typical field file for ``T`` is provided below:

.. code-block:: cpp

   FoamFile
   {
       version     9.0;
       format      ascii;
       class       volScalarField;
       location    "0";
       object      T;
   }

   dimensions      [0 0 0 1 0 0 0];

   internalField   uniform 293;

   boundaryField
   {
       "wedge.*|.*Front|.*Back"
       {
           type            wedge;
       }

       cladOuter
       {
           type           fixedValue;
           value          uniform 500;
       }

       ".*Top.*|.*Bottom.*"
       {
           type            zeroGradient;
       }
   }

The key sections in the ``T`` field file are:

1. **The header** — contains metadata about the field, including field name
   (``object`` entry), field type (e.g. ``volScalarField``, ``volVectorField``),
   and file location.

2. **``dimensions``** — specifies the field's dimensional units in SI format
   ``[mass length time temperature quantity current luminousIntensity]``. These
   must align with OFFBEAT libraries and solvers.

3. **``internalField``** — defines the field's internal values. Most cases use
   ``uniform`` values (e.g. ``uniform 293`` for temperature, ``uniform (0 0 0)``
   for displacement). Non-uniform fields can be defined using OpenFOAM tools
   like ``topoSet`` or ``codeStream``.

4. **``boundaryField``** — sub-dictionary defining the boundary conditions for
   all patches. Users can simplify setup with wildcards (e.g. ``top.*``) and
   the ``|`` symbol (e.g. ``top.*|bottom.*``) to group patches.

-------------------------------------------------------------------------------

Boundary Conditions
-------------------

OFFBEAT uses boundary condition definitions similar to standard OpenFOAM cases.
For general instructions, consult the relevant OpenFOAM user guide for your
version.

Boundary conditions in OFFBEAT are referred to as ``fvPatchField`` classes in
OpenFOAM terminology. Users can choose from standard OpenFOAM boundary
conditions (e.g. ``fixedValue``, ``zeroGradient``) or use specific conditions
developed in OFFBEAT for fuel performance simulations. These specialised
boundary conditions are detailed in:

- :doc:`temperature/index`
- :doc:`displacement/index`

.. warning::

   For fuel-rod simulations, it is typically required to define the gap gas
   composition and initial pressure in the ``gapGas`` file, located in the
   starting time folder. See the :doc:`../solverDict/gap_gas` documentation for
   details.

.. toctree::
   :hidden:

   temperature/index
   displacement/index
