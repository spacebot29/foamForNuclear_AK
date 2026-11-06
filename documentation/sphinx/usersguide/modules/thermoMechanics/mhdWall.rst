.. _usersguide_thermoMechanics_mhdWall:

Use as a conducting wall of an MHD case
=======================================

In a liquid-metal MHD case the heat conduction (and, if wanted, the
mechanics) of a conducting wall is solved by ``extendedThermoMechanics`` in a
thermal wall region, while the charge conservation of the same wall is solved
by ``electricalConduction`` in a second region on the same mesh (see
:ref:`usersguide_MHD_multiRegion`). A steel wall needs only a small part of
the module. This page lists what such a region needs and what to expect.

.. rubric:: Fields

* ``0/<region>/T`` [K]. Give it: the field is read if present, and without the
  file the temperature silently starts at 300 K with ``calculated``
  conditions.
* The conductivity is registered as ``k``. Coupled temperature conditions use
  ``kappaMethod lookup; kappa k;`` on the wall side, e.g.
  ``compressible::turbulentTemperatureCoupledBaffleMixed`` towards the fluid,
  ``externalWallHeatFluxTemperature`` towards a coolant. Any OpenFOAM
  temperature condition works, as do the OFFBEAT ones (``convectiveHTC``,
  ``fixedHeatFlux``, ``fixedTemperature``, ``radiativeConvectiveSink``).
* Volumetric heating: ``heatSource { type constant; }`` reads the field
  ``0/<region>/Q`` [W/m³] of the start time, or uses zero without it, so a
  restart needs ``Q`` in the restart time. The module has no
  fvOptions: write ``Q`` from an expression with ``setExprFields -region
  <region>``, e.g. the expression of a former ``exprField`` source. A
  source that is uniform in the cell zones of some materials needs no
  field: :ref:`timeDependentVhgr <timeDependentVhgr>` with ``materials
  (<zones>)``, as in the tutorial ``featureCases/2D_HuntFlowHeatedWalls``.

.. rubric:: Materials

* The materials are given per cell zone, and the zones must cover all cells,
  with a material for every zone, including empty zones left by
  ``splitMeshRegions``.
* ``type constant`` takes each property from its sub-dictionary, with the
  model ``constant`` (``value``) or ``polynomial``. A polynomial of the
  temperature, :math:`f(T) = \sum_i a_i\,(T - T_0)^i`, is available for
  ``density``, ``heatCapacity``, ``conductivity``, ``YoungModulus``,
  ``PoissonRatio`` and ``emissivity``: ``coeffs (a0 a1 ...)`` in SI units
  with :math:`T` in K, and ``T0`` [K], default 0; with ``T0 273.15`` a
  correlation written in degrees Celsius is entered as it is. The models are
  described in :doc:`materials/properties/index` and on their class pages:
  :ref:`density <densityPolynomial>`,
  :ref:`heatCapacity <heatCapacityPolynomial>`,
  :ref:`conductivity <conductivityPolynomial>`,
  :ref:`YoungModulus <YoungModulusPolynomial>`,
  :ref:`PoissonRatio <PoissonRatioPolynomial>`,
  :ref:`emissivity <emissivityPolynomial>`. The thermal
  expansion is ``thermalExpansion { type constant; value ...; Tref ...; }``:
  it has no polynomial model (its models return the expansion strain
  relative to ``Tref``).
* The conductivity on a boundary face is evaluated at the temperature of the
  wall cell, :math:`k(T_{cell})`, not at the face temperature.

The snippet below uses generic coefficients, not the data of a real steel.
The scalar keywords of older cases (``material constant;``, ``rho``, ``Cp``,
``E``, ``nu``, ``alpha``, ``Tref``, ``emissivity`` as dimensioned scalars)
still work and give the same values, with a deprecation warning each.

.. code-block:: cpp

   // constant/steelTM/thermoMechanicalProperties
   writeFields     (T Q);                       // optional: see Output
   thermalSolver   { type solidConduction; }    // OFFBEAT heat conduction
   mechanicsSolver { type constant; }           // or smallStrain, ...
   heatSource      { type constant; }           // field Q [W/m3]
   materials
   {
       steel                                    // one entry per cell zone
       {
           type            constant;
           density         { type constant;    value 7750; }
           heatCapacity    { type constant;    value 650; }
           conductivity    { type polynomial;  coeffs (22 0.0105); }  // k = 22 + 0.0105 T
           YoungModulus    { type constant;    value 2e+11; }
           PoissonRatio    { type constant;    value 0.3; }
           thermalExpansion { type constant;   value 1e-5;  Tref 300; }
           emissivity      { type constant;    value 0; }
           constitutiveLaw { type elasticity; }
       }
   }

.. rubric:: Solution controls

``system/<region>/fvSolution`` needs the sub-dictionary ``stressAnalysis``,
with ``relT`` even when the mechanics is not solved:

.. code-block:: cpp

   stressAnalysis
   {
       nCorrectors     1;      // temperature solves per call
       maxOuterIter    1;
       relT            1e-6;
   }

.. rubric:: Behaviour in the coupling loops

* ``correctPhysics()`` solves the temperature and the mechanics;
  ``correctTightlyCoupledPhysics()`` (the further sweeps of
  ``picardLoopNoFluid``) the temperature only.
* The region reports to the loops the largest initial residual of the solves
  of its last call that OFFBEAT's own convergence check does not accept, and
  zero once it accepts them: ``getThermalResidual()`` for the temperature
  (``picardLoopNoFluid``), ``getResidual()`` also for the displacement
  (``picardLoop``). The check is the one OFFBEAT applies to its outer
  iterations (``stressAnalysis``: ``T``, ``relT``, ``absErrT``,
  ``useRelResT``; ``D``, ``relD``, ``absErrD``): it also measures the change
  of the field in the call, relative to its change over the time step or in
  absolute terms. The normalised residual alone would stay O(1) on a nearly
  uniform temperature however converged. The thermal wall therefore holds
  the loop until it has converged by its own settings; a sweep in which the
  temperature changed with the time step always counts as not converged.
  Field relaxation of ``T`` (``relaxationFactors``) or loose linear-solver
  tolerances make it take more sweeps.
* ``CHTLoop`` and ``FSILoop`` use their own interface residuals.
* With the T mapping to the electrical wall, :math:`\sigma(T)` there uses the
  temperature of the previous sweep.

.. rubric:: Output

By default the region writes 24 fuel-performance and mechanics fields and the
``gapGas`` dictionary at every write time, even with ``mechanicsSolver
constant``. On the 67 320-cell
steel wall of the WCLL cell (4 ranks) one write is 11.4 MB in ASCII with 17
digits, or 4.8 MB in binary; most of it is ``gradT``, ``T`` and ``Q``, while
the mechanics fields stay uniform inside the cells.

The entry ``writeFields`` of the region's dictionary limits the output to
the listed fields (names or regular expressions; see *Output selection* in
:doc:`solver_configuration/index` and the class page
:ref:`fieldWriteSelection <fieldWriteSelection>`). With
``writeFields (T Q);`` the same write is 12 files instead of 100, and
4.6 MB (1.9 MB in binary), with identical results.

A restart reads ``T`` and ``Q`` from the start time: keep both in the list,
unless ``Q`` is mapped from another region at every step. ``Q`` is read
once, and is zero if absent. With the mechanics solved, ``D`` (and the
history fields of the material models) must be kept too.
