.. _userguide_neutronics_neutronicsProperties:

The *neutronicsProperties* dictionary
=====================================

``constant/<region>/neutronicsProperties`` sets the mode of the neutronics
solver and the options of the cross-section treatment. It is required by all
solvers: the spatial solvers read it through the class :ref:`XS <XS>`, and
point kinetics requires ``fastNeutrons`` when its Doppler term comes from the
flat keyword ``feedbackCoeffDoppler``. The solver itself is selected in
``system/regionsDict`` (:ref:`userguide_neutronics_coupling`).

All keywords are optional except ``fastNeutrons`` for point kinetics with the
flat Doppler keyword. In the
column "Read by", "spatial" means diffusion, SP3, SN and adjoint, and "PK"
means point kinetics.

.. list-table::
   :widths: 24 10 12 18 36
   :header-rows: 1

   * - Keyword
     - Type
     - Default
     - Read by
     - Meaning
   * - ``eigenvalueNeutronics``
     - bool
     - ``false``
     - all
     - ``true``: eigenvalue calculation (power iterations, one per time
       step); ``false``: transient. Must be ``false`` for PK and ``true``
       for the adjoint (the run stops otherwise).
   * - ``externalSourceNeutronics``
     - bool
     - ``false``
     - diffusion, PK
     - adds the external source (see
       :ref:`userguide_neutronics_externalSource`); use with
       ``eigenvalueNeutronics false`` (diffusion stops with an error in
       eigenvalue mode). Ignored by SP3, SN and adjoint, with a warning at
       start-up.
   * - ``liquidFuel``
     - bool
     - ``false``
     - all
     - precursors transported with the fuel; the solver then needs the mapped
       fields ``U``, ``alpha`` and ``rhoCool``; ``nut`` (turbulent fluid) and
       ``mu`` are mapped (default 0; PK without a mapping of ``mu``: the value
       of ``mu`` in *nuclearData*). A mapping into ``alphat``, the field of
       earlier versions, stops the run at start-up with an error that names
       ``nut``. An entry ``liquidFuel`` in ``system/controlDict``, its
       place until January 2026, stops the run at start-up with an error
       that names this file
   * - ``fastNeutrons``
     - bool
     - required with ``feedbackCoeffDoppler`` (flat keyword), else ``true``
     - PK
     - Doppler law of the point-kinetics term built from the flat keyword
       ``feedbackCoeffDoppler``: ``true`` logarithmic (fast spectrum),
       ``false`` square root (thermal spectrum); a Doppler term of the block
       ``reactivityFeedback`` sets its own ``law``. See
       :ref:`userguide_neutronics_pointKinetics`. The spatial solvers do not
       read it.
   * - ``initPrecursorsLiquidFuel``
     - bool
     - ``false``
     - PK (liquid fuel)
     - compute the equilibrium precursor distribution and
       ``precEquilibriumReactivity`` at the first time step
   * - ``ScNo``
     - scalar
     - 1
     - spatial, PK (liquid fuel)
     - Schmidt number of the molecular part of the precursor diffusion
       coefficient,
       :math:`D_C = \nu_t/\mathrm{Sc}_t + \mu/(\rho_\mathrm{cool}\,\mathrm{Sc})`.
       With 1 the molecular term equals the kinematic viscosity
       :math:`\mu/\rho_\mathrm{cool}`; a physical molecular Schmidt number
       of the precursors in a molten salt is about 1000
   * - ``ScNoTurbulent``
     - scalar
     - 1
     - spatial, PK (liquid fuel)
     - turbulent Schmidt number :math:`\mathrm{Sc}_t` of the precursor
       diffusion coefficient: the turbulent part is the mapped turbulent
       kinematic viscosity ``nut`` divided by it (0 without a mapping of
       ``nut``)
   * - ``fluidRegionName``
     - word
     - ``fluidRegion``
     - all (liquid fuel), PK (GEM)
     - fluid region whose ``alphaPhi`` gives the liquid-fuel precursor flux
       (all solvers) and whose ``phi`` gives the flow of the GEM term built
       from the flat keywords (a GEM term of the block ``reactivityFeedback``
       sets its own ``fluidRegion``). Used only when *nuclearData* has no
       ``fluidRegionName``; when both give a name and the names differ, the
       one of *nuclearData* is used and a warning is printed.
   * - ``legendreMoments``
     - integer
     - 0
     - spatial
     - highest Legendre order :math:`L` of the scattering; *nuclearData* must
       give ``scatteringMatrixP0`` to ``scatteringMatrixP<L>`` in every zone.
       Used by SN only; at most 7 (SN stops with an error above). A negative
       value stops every spatial solver with an error at start-up.
   * - ``isLowMemory``
     - bool
     - ``false``
     - spatial (SN only)
     - does not store the scattering fields; SN builds them when needed.
       SN only: diffusion, SP3 and adjoint read the stored fields and stop
       with an error when it is ``true``. With ``legendreMoments`` of 1 or
       more, SN then takes the anisotropic scattering only for the
       transfers whose cross-section is not 0 in a zone, a state or a
       Legendre order of *nuclearData*, which gives the result of ``false``;
       with ``false`` it takes every transfer.
   * - ``axialOrientation``
     - vector
     - (0 0 1)
     - spatial
     - axial direction used for ``axExp``, ``radExp`` and the motion of
       the control rods (*CRmove*); any non-zero vector, divided by its
       length
   * - ``polyharmonicSplineMode``
     - integer 1-3
     - 1
     - spatial
     - kernel of the cross-section interpolation (see
       :ref:`userguide_neutronics_nuclearData`); another value stops with an
       error at start-up
   * - ``doNotParametrize``
     - list of integers
     - ()
     - spatial
     - energy groups (indices from 0) that keep the reference cross-sections,
       the scattering from these groups included; an index outside 0 to
       ``energyGroups`` - 1 stops with an error at start-up
   * - ``adjustDiscFactors``
     - bool
     - ``false``
     - diffusion, SP3, adjoint
     - recompute the discontinuity factors after each eigenvalue iteration
       from ``integralFlux`` (eigenvalue mode only)
   * - ``groupsWoDF``
     - list of integers
     - ()
     - diffusion, SP3, adjoint
     - energy groups (indices from 0) whose discontinuity factors are not
       adjusted; an index outside 0 to ``energyGroups`` - 1 stops with an
       error at start-up, also with ``adjustDiscFactors false``
   * - ``useGivenDiscFactors``
     - bool
     - ``false``
     - spatial
     - ``true``: start from the ``discFactor`` of *nuclearData*;
       ``false``: start from the adjusted factors written in
       ``<startTime>/uniform/discontinuityFactors`` when the file exists (see
       :ref:`userguide_neutronics_nuclearData`)
   * - ``isReadXS``
     - bool
     - ``false``
     - spatial
     - uses the cross-section fields of the start time (``D<g>``,
       ``nuSigmaEff<g>``, ..., as written by ``isWriteXS``) for the whole
       run, without interpolation (see
       :ref:`userguide_neutronics_nuclearData`); missing files, or
       ``isLowMemory true``, stop with an error at start-up
   * - ``isWriteXS``
     - bool
     - ``false``
     - spatial
     - writes the interpolated cross-section fields at write times
   * - ``model``
     - word
     - none
     - none
     - obsolete, read by no solver (a warning at start-up). Select the solver
       in ``regionsDict``.

Example for an eigenvalue calculation with diffusion:

.. code-block:: cpp

   eigenvalueNeutronics    true;
   liquidFuel              false;
   fastNeutrons            true;     // read by point kinetics in a later transient
   adjustDiscFactors       false;
   axialOrientation        (0 0 1);
   polyharmonicSplineMode  1;

Examples: tutorials ``reactorCases/3D_SmallESFR`` (solid fuel, with a comment
on each keyword), ``reactorCases/2D_MSFR`` (liquid fuel),
``reactorCases/Godiva_SN`` (SN) and ``reactorCases/1D_MSR_pointKinetics``
(point kinetics, liquid fuel). The comments of ``3D_SmallESFR`` and
``2D_MSFR`` on ``fastNeutrons`` say that the keyword selects the temperature
law of the cross-section interpolation; the code uses it only in point
kinetics (table above).
