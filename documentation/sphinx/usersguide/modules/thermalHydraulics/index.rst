.. _userguide_thermalhydraulics:


Thermal-hydraulics
==================

The thermal-hydraulics module of foamForNuclear computes the flow and the
temperature of the coolant, and of the structures that the mesh does not
resolve, on a mesh region of its own. The porous-medium solvers onePhase and
twoPhase treat clear-fluid and porous zones in one region, with correlations
for the drag and the heat transfer between the fluid and the structure. They
receive the power density from the neutronics and provide the temperatures,
the coolant density and velocity. rhoPimpleFoam is OpenFOAM's rhoPimpleFoam
as a region solver, for clear fluids coupled to solids (``CHTLoop``,
``FSILoop``). The module is based on OpenFOAM®.

The pages on the formulation, the solvers, the numerics and the verification
cover the single-phase solvers onePhase and rhoPimpleFoam; the equations and
the algorithm of twoPhase are on their own page, and so are the power models
of the structure, which onePhase and twoPhase share. The limitations cover all
three solvers.

.. toctree::
   :numbered:
   :maxdepth: 1

   formulation
   formulationTwoPhase
   formulationPowerModels
   thermalHydraulicsSolvers
   initialAndBC
   discretizationSolution
   g
   thermophysicalProperties
   turbulenceProperties
   phaseProperties/index
   verification
   limitations
   changes
