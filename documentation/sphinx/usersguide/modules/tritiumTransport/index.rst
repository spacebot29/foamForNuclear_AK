.. _usersguide_modules_tritiumTransport:


Tritium transport
=================

The ``tritiumTransport`` module solves the transport of tritium, or of any
other hydrogen isotope, dissolved in a solid or liquid material: diffusion,
thermal diffusion, advection and turbulent diffusion in a flowing medium,
trapping in one or more trap types (including traps created by displacement
damage), radioactive decay, and sources from a given field, from a neutron
flux or from plasma implantation. Structures too small to be meshed, such as
the walls of pipes crossing a coarse mesh or the pebbles of a pebble bed,
exchange tritium with the medium as sub-scale structures.

One region holds one material. The region is declared in ``regionsDict``
with the solver ``tritiumTransport`` and its entries go in
``constant/<region>/tritiumTransportProperties``. The temperature, the
velocity and the neutron flux can be mapped from other regions, and two
materials are joined with the ``tritiumInterface`` boundary condition. A
porous region (purge gas of a pebble bed, coarse flow mesh with tubes)
has its medium fraction of the cell set by its sub-scale structures,
``alpha = 1 - volumeFraction`` (pebbles, tubes and walls), constant in
time; the concentration then refers to the
medium, the velocity mapped from a porous fluid region is its interstitial
one, and the balance stays exact. Each
region writes the tritium balance of every time step to
``postProcessing/<region>/<startTime>/tritiumBalance.dat``.


Solver
------

.. toctree::
   :maxdepth: 1

   ../../../cppapi/generated/modules/tritiumTransport/tritiumTransport


Boundary conditions
-------------------

Conditions on the mobile concentration ``Cm``: equilibrium with a gas,
surface recombination, a surface with its own population of adsorbed atoms,
transfer to a well-mixed medium, and the interface between two materials.

.. toctree::
   :maxdepth: 1

   ../../../cppapi/generated/fvPatchFields/tritiumTransport/sieverts/sievertsFvPatchScalarField
   ../../../cppapi/generated/fvPatchFields/tritiumTransport/recombination/recombinationFvPatchScalarField
   ../../../cppapi/generated/fvPatchFields/tritiumTransport/kineticSurface/kineticSurfaceFvPatchScalarField
   ../../../cppapi/generated/fvPatchFields/tritiumTransport/massTransfer/massTransferFvPatchScalarField
   ../../../cppapi/generated/fvPatchFields/tritiumTransport/tritiumInterface/tritiumInterfaceFvPatchScalarField


Choosing a boundary condition
-----------------------------

Each surface of a material needs the condition that matches what it faces.
Metals and liquid metals follow Sieverts' law (``solubilityLaw sieverts``,
the default); molten salts and water dissolve molecules and follow Henry's
law (``solubilityLaw henry``). Joined materials may follow different laws.

.. list-table::
   :header-rows: 1
   :widths: 40 25 35

   * - The surface faces
     - Condition
     - Notes
   * - A gas at a known pressure, with fast surface reactions (clean metal,
       high temperature)
     - ``sieverts``
     - ``pressure`` a function of time; 0 for vacuum
   * - A gas or vacuum, with the release limited by the surface (low
       temperature, oxidised or contaminated surface)
     - ``recombination``
     - ``Kr0``, ``Er``; ``Kd0``, ``Ed`` for the uptake from the gas
   * - A gas, when the atoms adsorbed on the surface matter (thermal
       desorption, thin implantation zone, slow adsorption)
     - ``kineticSurface``
     - Reports the release into the gas and the atoms on the surface
   * - A closed gas volume (plenum, permeation cell)
     - ``sieverts``, ``recombination`` or ``kineticSurface``
     - Add ``enclosure``: the gas pressure follows the atoms released
   * - A plasma
     - ``recombination`` or ``kineticSurface`` (``ionFlux`` for the
       desorption by the ions)
     - The implanted flux is the entry ``implantation`` of
       ``tritiumTransportProperties``, a source just below the surface
   * - A liquid or a gas not resolved by the mesh (coolant, PbLi, molten
       salt, purge gas)
     - ``massTransfer``
     - Mass transfer coefficient ``h``, bulk concentration ``cBulk``;
       ``bulkSolubility`` for the partition between the two
   * - Another material solved in its own tritium region (armour on a
       structure, layered wall, solid wetted by a meshed liquid)
     - ``tritiumInterface``
     - On both sides of a mapped patch
   * - The inlet of a meshed flowing liquid
     - ``fixedValue``
     - Concentration of the incoming liquid
   * - The outlet of a meshed flowing liquid, an impermeable surface
     - ``zeroGradient``
     - No diffusive flux; advection still carries tritium out of an outlet
   * - A known surface concentration
     - ``fixedValue``
     -

Structures too small to be meshed are not boundary conditions but
sub-scale structures of a cell zone: ``lumpedWall`` or ``radialWall`` for
the walls of pipes, ``pebbleBed`` for the pebbles of a pebble bed (the
tritium produced in the pebbles is the field ``tritiumSource.<zone>``,
given in ``0/<region>`` or mapped from a neutronics region).


Sub-scale structures
--------------------

Walls of channels and pebbles not resolved by the mesh, listed in the
dictionary ``subScaleStructures`` of ``tritiumTransportProperties``.

.. toctree::
   :maxdepth: 1

   ../../../cppapi/generated/modules/tritiumTransport/subScaleStructures/subScaleStructure/subScaleStructure
   ../../../cppapi/generated/modules/tritiumTransport/subScaleStructures/pipeWall/pipeWall
   ../../../cppapi/generated/modules/tritiumTransport/subScaleStructures/lumpedWall/lumpedWall
   ../../../cppapi/generated/modules/tritiumTransport/subScaleStructures/radialWall/radialWall
   ../../../cppapi/generated/modules/tritiumTransport/subScaleStructures/pebbleBed/pebbleBed


Tutorials
---------

:doc:`../../tutorials/featureCases/1D_tritiumPermeation`: permeation through
a wall in six variants (gas equilibrium, recombination, closed gas volume,
kinetic surface, plasma implantation and thermal diffusion).

:doc:`../../tutorials/featureCases/1D_tritiumPebbleBed`: tritium bred in
the pebbles of a pebble bed, released into a purge gas flowing with a given
velocity and carried to the outlet (``pebbleBed``, porous region, Sieverts
pebbles in a Henry gas).
