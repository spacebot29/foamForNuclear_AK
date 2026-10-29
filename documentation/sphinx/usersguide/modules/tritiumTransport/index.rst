.. _usersguide_modules_tritiumTransport:


Tritium transport
=================

The ``tritiumTransport`` module solves the transport of tritium, or of any
other hydrogen isotope, dissolved in a solid or liquid material: diffusion,
thermal diffusion, advection and turbulent diffusion in a flowing medium,
trapping in one or more trap types (including traps created by displacement
damage), radioactive decay, and sources from a given field, from a neutron
flux or from plasma implantation. Structures too small to be meshed, such as
the walls of pipes crossing a coarse mesh, exchange tritium with the medium
as sub-scale structures.

One region holds one material. The region is declared in ``regionsDict``
with the solver ``tritiumTransport`` and its entries go in
``constant/<region>/tritiumTransportProperties``. The temperature, the
velocity and the neutron flux can be mapped from other regions, and two
materials are joined with the ``tritiumInterface`` boundary condition. Each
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


Sub-scale structures
--------------------

Walls of channels not resolved by the mesh, listed in the dictionary
``subScaleStructures`` of ``tritiumTransportProperties``.

.. toctree::
   :maxdepth: 1

   ../../../cppapi/generated/modules/tritiumTransport/subScaleStructures/subScaleStructure/subScaleStructure
   ../../../cppapi/generated/modules/tritiumTransport/subScaleStructures/pipeWall/pipeWall
   ../../../cppapi/generated/modules/tritiumTransport/subScaleStructures/lumpedWall/lumpedWall
   ../../../cppapi/generated/modules/tritiumTransport/subScaleStructures/radialWall/radialWall


Tutorial
--------

:doc:`../../tutorials/featureCases/1D_tritiumPermeation`: permeation through
a wall in six variants (gas equilibrium, recombination, closed gas volume,
kinetic surface, plasma implantation and thermal diffusion).
