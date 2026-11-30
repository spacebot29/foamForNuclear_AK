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
       step); ``false``: transient. Must be ``false`` for PK (the run stops
       otherwise).
   * - ``externalSourceNeutronics``
     - bool
     - ``false``
     - diffusion, PK (solid fuel)
     - adds the external source (see
       :ref:`userguide_neutronics_externalSource`); use with
       ``eigenvalueNeutronics false``. Ignored by SP3, SN and adjoint without
       a message. PK with liquid fuel leaves the source out of the power
       equation; it still requires ``externalSourceMode`` and prints the
       source lines in its log.
   * - ``liquidFuel``
     - bool
     - ``false``
     - all
     - precursors transported with the fuel; the solver then needs the mapped
       fields ``U``, ``alpha``, ``alphat`` and ``rhoCool``; ``mu`` is mapped
       (default 0; PK without a mapping of ``mu``: the value of ``mu`` in
       *nuclearData*)
   * - ``fastNeutrons``
     - bool
     - PK: required with ``feedbackCoeffDoppler`` (flat keyword), else
       ``true``; spatial: ``true``
     - PK
     - Doppler law of the point-kinetics term built from the flat keyword
       ``feedbackCoeffDoppler``: ``true`` logarithmic (fast spectrum),
       ``false`` square root (thermal spectrum); a Doppler term of the block
       ``reactivityFeedback`` sets its own ``law``. See
       :ref:`userguide_neutronics_pointKinetics`. The spatial solvers read it
       and do not use it.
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
       coefficient, :math:`D_C = (\alpha_t + \mu/\mathrm{Sc})/\rho_\mathrm{cool}`
   * - ``fluidRegionName``
     - word
     - ``fluidRegion``
     - PK (GEM)
     - fluid region whose ``phi`` gives the flow of the GEM term built from
       the flat keywords (a GEM term of the block ``reactivityFeedback`` sets
       its own ``fluidRegion``). The liquid-fuel precursor flux reads the
       keyword of the same name from *nuclearData*.
   * - ``legendreMoments``
     - integer
     - 0
     - spatial
     - highest Legendre order :math:`L` of the scattering; *nuclearData* must
       give ``scatteringMatrixP0`` to ``scatteringMatrixP<L>`` in every zone.
       Used by SN only; at most 7.
   * - ``isLowMemory``
     - bool
     - ``false``
     - spatial (SN only)
     - does not store the scattering fields; SN builds them when needed.
       Use only with SN; set it to ``true`` for SN with
       ``legendreMoments`` of 1 or more (see the note below).
   * - ``axialOrientation``
     - vector
     - (0 0 1)
     - spatial
     - axial direction used for ``axExp`` and ``radExp``; must be a
       coordinate axis. Control-rod motion always follows the z axis.
   * - ``polyharmonicSplineMode``
     - integer 1-4
     - 1
     - spatial
     - kernel of the cross-section interpolation (see
       :ref:`userguide_neutronics_nuclearData`)
   * - ``doNotParametrize``
     - list of integers
     - ()
     - spatial
     - energy groups (indices from 0) that keep the reference cross-sections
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
       adjusted
   * - ``useGivenDiscFactors``
     - bool
     - ``false``
     - spatial
     - no effect (known defect): the ``discFactor`` of *nuclearData* is
       always used
   * - ``isReadXS``
     - bool
     - ``false``
     - spatial
     - switches the cross-section interpolation off; because of a known
       defect the fields read from the start time are then overwritten by the
       reference cross-sections, which are used everywhere
   * - ``isWriteXS``
     - bool
     - ``false``
     - spatial
     - writes the interpolated cross-section fields at write times
   * - ``model``
     - word
     - none
     - none
     - obsolete: read only by the ``-legacy`` option of GeN-Foam, which does
       not work in this version. Select the solver in ``regionsDict``.

.. note::

   Known defects related to these keywords: ``isLowMemory true`` with
   diffusion, SP3 or adjoint makes the solver read scattering fields that do
   not exist (segmentation fault). With SN and ``isLowMemory false``, the
   anisotropic scattering between groups (``legendreMoments`` 1 or more) uses
   an uninitialised table to decide which transfers to include; the tutorial
   ``Godiva_SN`` uses ``isLowMemory true``, which avoids it.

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
