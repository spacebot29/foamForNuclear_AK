.. _userguide_neutronics_coupling:

Coupling with other regions
===========================

The neutronics solver of a region is selected, and coupled to the other
regions, in ``system/regionsDict``. This page gives the neutronics entries of
``regionsDict`` and ``controlDict``; the general mapping options and the
coupling loops are described in
:ref:`Achieving coupled solutions <couplingGF>`.

-------------------------------------------------------------------------------

Solver selection
----------------

.. code-block:: cpp

   regionSolvers
   {
       Level_0
       {
           fluidRegion     onePhase;
           neutroRegion    diffusionNeutronics;
       }
   }

.. list-table::
   :widths: 35 65
   :header-rows: 1

   * - Type name
     - Solver
   * - ``diffusionNeutronics``
     - multigroup diffusion
   * - ``SP3Neutronics``
     - simplified P3
   * - ``SNNeutronics``
     - discrete ordinates
   * - ``adjointDiffusionNeutronics``
     - adjoint multigroup diffusion
   * - ``pointKinetics``
     - point kinetics

The region name is free (``neutroRegion`` in the tutorials). One neutronics
region per case: the regions would share one *reactorState*. Each time step,
GeN-Foam maps the fields between regions and then calls the solvers in the
order of ``regionsDict``; outside a coupling loop the neutronics uses the
fields mapped at the beginning of the step.

-------------------------------------------------------------------------------

Fields exchanged
----------------

.. list-table::
   :widths: 25 15 22 38
   :header-rows: 1

   * - Neutronics field
     - Unit
     - Direction
     - Typical source or target (tutorials)
   * - ``powerDensity``
     - W/m\ :sup:`3`
     - out
     - power per unit volume of fuel: thermo-mechanics or OFFBEAT power
       density (regions that resolve the fuel)
   * - ``cellPowerDensity``
     - W/m\ :sup:`3`
     - out
     - fuel power per unit cell volume: fluid ``cellPowerDensityStructure``
       (solid fuel) or ``cellPowerDensityLiquid`` (liquid fuel)
   * - ``secondaryPowerDensity``
     - W/m\ :sup:`3`
     - out
     - power per unit volume of the secondary material (regions that
       resolve it)
   * - ``secondaryCellPowerDensity``
     - W/m\ :sup:`3`
     - out
     - secondary power per unit cell volume: fluid ``cellPowerDensityLiquid``
       (solid fuel) or ``cellPowerDensityStructure`` (graphite of a
       liquid-fuel reactor)
   * - ``TFuel``
     - K
     - in
     - fluid ``T.fuelAvForNeutronics``; fluid ``T`` for liquid fuel
   * - ``TClad``
     - K
     - in
     - fluid ``T.cladAvForNeutronics``
   * - ``TCool``
     - K
     - in
     - fluid ``T``
   * - ``rhoCool``
     - kg/m\ :sup:`3`
     - in
     - fluid ``thermo:rho``
   * - ``TStruct``, ``TStructMech``
     - K
     - in
     - fluid ``T.passiveStructure``, or thermo-mechanics temperature
   * - ``disp``
     - m
     - in
     - thermo-mechanics ``meshDisp`` (spatial solvers: ``axExp``, ``radExp``
       and mesh deformation)
   * - ``U``, ``alpha``, ``nut``, ``mu``
     - m/s, \-, m\ :sup:`2`/s, kg/(m s)
     - in (liquid fuel)
     - fluid ``U``, ``alpha``, ``nut`` (turbulent fluid only), ``mu``
   * - any field named in ``xsVariables``
     - field unit
     - in
     - any field of another region

``powerDensity`` is the power density in the fuel (the power per unit cell
volume divided by ``fuelFraction``), for regions that resolve the fuel.
``cellPowerDensity`` and ``secondaryCellPowerDensity`` are the power per unit
cell volume, for the porous medium of the thermal-hydraulics, whose power
models divide them by the volume fractions of their own geometry: the heat
they give is the power of the neutronics. Point kinetics rescales the four
fields; it does not compute them, so that a transient starts from the results
of a spatial solver, which writes them (a mapping of a per-cell field that is
not in the start time stops the run). ``nut`` is the turbulent kinematic viscosity
:math:`\nu_t` of the precursor diffusion coefficient
:math:`\nu_t/\mathrm{Sc}_t + \mu/(\rho_\mathrm{cool}\,\mathrm{Sc})`
(:ref:`userguide_neutronics_formulation`); map it only from a turbulent fluid
region (a laminar one has no field ``nut``), as ``2D_MSFR`` and
``1D_MSR_pointKinetics`` do; without a mapping it is 0. Which coupling field
each solver uses is given on the pages :ref:`userguide_neutronics_nuclearData`
(spatial solvers, ``xsVariables``) and
:ref:`userguide_neutronics_pointKinetics` (feedback terms). The correspondence
with the field names of the other modules is in the table of :ref:`couplingGF`.

Example (tutorial ``reactorCases/3D_SmallESFR``):

.. code-block:: cpp

   mappings
   {
       fluidRegion                     // target
       {
           neutroRegion                // source
           {
               sourceFields    ( cellPowerDensity secondaryCellPowerDensity );
               targetFields    ( cellPowerDensityStructure
                                 cellPowerDensityLiquid );
           }
       }
       neutroRegion
       {
           fluidRegion
           {
               sourceFields    ( T thermo:rho T.fuelAvForNeutronics
                                 T.cladAvForNeutronics T.passiveStructure );
               targetFields    ( TCool rhoCool TFuel TClad TStructMech );
           }
           thermoMechanicalRegion
           {
               sourceFields    ( meshDisp );
               targetFields    ( disp );
           }
       }
   }

Every region of ``regionSolvers`` needs an entry in ``mappings``, empty if
nothing is mapped into it (``mappings { neutroRegion {} }`` in the tutorial
``reactorCases/Godiva_SN``); a missing entry stops the run at start-up. The
other mapping options (``mapMethod``, ``sourceCellZones``,
``targetCellZones``, ``enableMappingCache``, ``interpolatedMappings``) are
described in :ref:`couplingGF`. In a co-simulation through an FMU, the
function ``fieldIntegralToFMU`` with ``fieldName powerDensity`` and
``region neutroRegion`` sends the power to the FMU (tutorial
``fmuCases/2D_PKCoupleFMI``).

The mapping blends the source values into the target field, weighted by the
overlap of the cells; cells of the neutronics mesh not covered by the source
mesh keep their previous value. At the first time step that value is the one
of the start time, or the default of the field: 0 K for the temperatures and
:math:`10^{-15}` kg/m\ :sup:`3` for ``rhoCool``. When the neutronics mesh is
larger than the fluid mesh, provide these fields in the start time with
realistic values.

GeN-Foam maps the fields of ``regionsDict`` once at start-up, before the first
time step. ``GeN-Foam -initializeMappedFields`` does the same mapping, writes
the mapped target fields into the start time and exits without solving; run
GeN-Foam again without the option. The tutorials use it to prepare the start
time of a transient, for example
``featureCases/2D_onePhaseAndPointKineticsCoupling/Allrun``:

.. code-block:: bash

   cp dictionaries/transient/regionsDict system/regionsDict
   GeN-Foam -initializeMappedFields     # maps, writes, exits
   GeN-Foam                             # runs the transient

.. note::

   Known defect of the mapping: a target field that does not exist in the
   target region is skipped without a message, so a misspelled target name
   leaves the neutronics field at its default value.

-------------------------------------------------------------------------------

Mesh deformation
----------------

``meshDeformation`` in ``regionsDict`` moves the points of the neutronics mesh
with a displacement field of the region, at every call of the solver:

.. code-block:: cpp

   meshDeformation
   {
       neutroRegion
       {
           displacementField   disp;
       }
   }

The new points are the undeformed points of
``constant/<region>/polyMesh/points`` plus the displacement interpolated from
the cells to the points, also in a run restarted from a time whose mesh is
deformed. Use the field ``disp``, mapped from the thermo-mechanics, so that
the same field also drives ``axExp`` and ``radExp``
(:ref:`userguide_neutronics_nuclearData`). The log prints
``Deforming <region> mesh according to displacement field disp``. The
displacement field must exist in the region: the spatial solvers create
``disp``; point kinetics creates no displacement field, so the deformation is
not available with it, and a ``meshDeformation`` entry for a point-kinetics
region stops the run with an error that names the region and the field. A
``constant/<region>/polyMesh/points`` with another number of points than the
mesh also stops the run.

SN computes the face fluxes :math:`\boldsymbol{\Omega}_d \cdot \mathbf{S}_f`
of its directions again after each move.

.. note::

   Known defect: after a restart the weights of the mappings are computed on
   the mesh written at the restart time, which is deformed (a run from the
   start computes them on the undeformed mesh). To compute them on the
   undeformed mesh, delete ``<restartTime>/<region>/polyMesh`` and, in a
   parallel run, ``processor<N>/<restartTime>/<region>/polyMesh`` before the
   restart, as the tutorial
   ``guidedCases/ESFRWorkshop/3D_Small_PLOF/transient`` does.

-------------------------------------------------------------------------------

Entries of *controlDict*
------------------------

.. list-table::
   :widths: 26 12 14 48
   :header-rows: 1

   * - Keyword
     - Type
     - Default
     - Meaning
   * - ``maxDeltaT``
     - scalar [s]
     - unlimited
     - upper limit of the time step proposed by the neutronics
       (:ref:`userguide_neutronics_numerics`)
   * - ``maxPowerVariation``
     - scalar [-]
     - 0.025
     - target relative power change per time step; transients only: from
       the second time step of a run (start or restart) on, the power change
       over each time step limits the next one
   * - ``adjustTimeStep``, ``deltaT``, ``minDeltaT``, ``useStoredDeltaT``
     - \-
     - \-
     - standard entries of GeN-Foam
   * - ``solveFMI``
     - bool
     - ``false``
     - GeN-Foam: enables the co-simulation with an FMU
       (:doc:`FMU coupling <../../fmu>`)
   * - ``solveNeutronics``, ``solveFluidMechanics``, ``solveEnergy``,
       ``solveThermalMechanics``, ``removeFluidBaffles``
     - bool
     - \-
     - obsolete, read by no code: they belong to GeN-Foam V1 input, and the
       option ``-legacy`` of GeN-Foam, which converted it, stops with an
       error that points to ``system/regionsDict``
   * - ``liquidFuel``
     - bool
     - \-
     - obsolete: the entry, ``true`` or ``false``, stops the run at start-up
       with an error that names ``liquidFuel`` of
       ``constant/<region>/neutronicsProperties``
       (:ref:`userguide_neutronics_neutronicsProperties`)
   * - ``removeBaffles``
     - dictionary ``{ <region> <bool>; }``
     - absent
     - ``true`` for the neutronics region copies the neutronics fields to
       the baffle-free copy of the mesh used by the mapping; no entry for
       the region means ``false``
   * - ``writePrecision``
     - integer
     - \-
     - also sets the precision of *reactorState*; 17 for an exact restart of
       point kinetics
