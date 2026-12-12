.. _neutronics_the-reactorstate-dictionary:

The *reactorState* dictionary
=============================

*reactorState* holds the scalar state of the neutronics: the multiplication
factor, the power and, for point kinetics, the state needed to continue a
transient. It is read from ``<startTime>/uniform/reactorState`` and written to
``<time>/uniform/reactorState`` at every write time. The file is in the time
directory of the case, outside the region directories, so a case has one
*reactorState* and one neutronics region: the solver of a second neutronics
region stops with an error at start-up.

In a parallel run each processor reads and writes its own copy,
``processor<N>/<time>/uniform/reactorState``. ``decomposePar -allRegions`` on
a case with several regions links ``<time>/uniform`` into each processor
directory, or copies it with ``-copyUniform`` (tutorial
``reactorCases/3D_SmallESFR``, ``Allrun_parallel``). A decomposition of the
neutronics region alone does not; copy the directory by hand, as the tutorial
``reactorCases/Godiva_SN`` does in ``Allrun_parallel``:

.. code-block:: bash

   decomposePar -region neutroRegion
   for i in 0 1 2 3; do cp -r 0/uniform processor$i/0; done

Without the file the spatial solvers run with ``keff`` 1 and ``power`` 1 W,
without a message, and point kinetics stops because ``power`` is missing. A
time written by a parallel run in which the neutronics was solved contains the
file in each processor directory. The steady state of ``reactorCases/2D_FFTF``
solves only the fluid region, so its ``Allrun_parallel`` copies
*reactorState* from ``processor<N>/0/uniform`` into the restart time of each
processor directory before the point-kinetics transient.

-------------------------------------------------------------------------------

Entries
-------

"Spatial" means diffusion, SP3, SN and adjoint; "PK" point kinetics.

.. list-table::
   :widths: 22 12 14 9 43
   :header-rows: 1

   * - Entry
     - Type
     - Default
     - Unit
     - Read and written by
   * - ``keff``
     - scalar
     - 1
     - \-
     - Read by the spatial solvers. Eigenvalue mode: initial guess, updated
       and written after every power iteration, limited to [0.1, 5].
       Transient mode: constant that divides the fission source; use the
       value of the eigenvalue run that gave the initial state. Not used by
       PK.
   * - ``power``
     - scalar
     - spatial: 1; PK: required
     - W
     - Total power of the domain (spatial solvers: :math:`\int_V q\,dV`, see
       :ref:`userguide_neutronics_formulation`). Eigenvalue mode: target
       power :math:`P_t` to which the fluxes and power densities are
       normalised at every iteration; written unchanged, so that a restart
       keeps the target (see the note). Transient mode (spatial): not used;
       the computed power is written. PK: initial total power, must be > 0;
       the current power is written at every solve.
   * - ``precursorPowers``
     - list (K)
     - equilibrium
     - W
     - PK: initial precursor powers :math:`C_k`; absent: equilibrium
       :math:`C_k = \beta_k P_f/(\lambda_k \Lambda)`. Must have as many
       entries as ``Beta``. Written at every solve (solid fuel).
   * - ``decayPowerTimeProfile``
     - time profile
     - absent (0)
     - W
     - PK: decay power :math:`P_\mathrm{decay}(t)`, added to the fission
       power; the fission power of a new transient is ``power`` minus the
       decay power at the start time. Not modified by the solver. Format:
       :ref:`timeProfile <timeProfile>`.
   * - ``subcriticalIndex``
     - scalar
     - 0
     - \-
     - PK: :math:`\zeta` in the power equation (also without external
       source: a non-zero value with ``externalSourceNeutronics false``
       gives a warning at start-up); computed from ``ksrc`` when only
       ``ksrc`` is given and the external source is active.
   * - ``ksrc``
     - scalar
     - 1
     - \-
     - PK with external source: source multiplication factor,
       :math:`\zeta = (1-k_\mathrm{src})/k_\mathrm{src}`.
   * - ``TFuelRef``, ``TCladRef``, ``TCoolRef``, ``TStructRef``,
       ``TStructMechRef``, ``TDrivelineRef``
     - scalar
     - current average
     - K
     - PK: reference values of the feedback terms of the flat keywords (the
       entry ``referenceKey`` of a term of the block ``reactivityFeedback``,
       default ``<name>Ref``). Read at the first time step of a run if
       present, otherwise taken from the current flux-weighted averages; then
       written.
   * - ``rhoCoolRef``
     - scalar
     - current average
     - kg/m\ :sup:`3`
     - PK: reference coolant density, as above.
   * - ``precEquilibriumReactivity``
     - scalar
     - 0, with a warning
     - \-
     - PK, liquid fuel: :math:`\rho_\mathrm{eq} = \beta - \beta_\mathrm{LF}`.
       Computed and written when ``initPrecursorsLiquidFuel true``; read
       otherwise.
   * - ``fissionPower``
     - scalar
     - ``power``
     - W
     - PK: written at every solve. Its presence marks a restart state: the
       entries below are then read back instead of recomputed.
   * - ``powerTarget``
     - scalar
     - ``power``
     - W
     - PK with external source: target power of ``powerMonitoring``. Written;
       read on restart.
   * - ``externalSourcePowerRef``
     - scalar
     - :math:`\zeta P_f`
     - W
     - PK with external source: source power of the initial steady state.
       Written; read on restart.
   * - ``externalSourceModulation``
     - scalar
     - 1
     - \-
     - PK with external source: current modulation :math:`m`. Written; read on
       restart.
   * - ``powerRecord``
     - list of (time power)
     - ()
     - s, W
     - PK, ``powerMonitoring``: part of the power history still needed for
       the delayed power. Written; read on restart.
   * - ``GEMReferencePhi``
     - scalar
     - flow at the first solve
     - see notes
     - PK with GEM: reference flow through the face zone of the GEM term
       (``flowFaceZone``; ``GEMFlowFaceZone`` with the flat keywords): the
       sum of the face flux ``phi`` over the zone, in the unit of ``phi``
       (kg/s with rhoPimpleFoam, m3/s with onePhase, onePhaseLegacy,
       twoPhase and compressibleInterFoam). Written; read on restart.

``pTarget``, the name of ``power`` until January 2026, stops the run at
start-up with an error that names ``power``. Earlier versions (from January
2026) ignored it without a message, so that the spatial solvers took 1 W.

``GEMReferenceFlow``, written by earlier versions as the GEM reference flow,
is the sum over the zone of the face flux times the face area (m5/s with a
volumetric ``phi``); this version does not read it. A restart (``fissionPower``
present) with an active GEM term that finds ``GEMReferenceFlow`` without
``GEMReferencePhi`` stops at start-up with an error naming both keys: the old
value cannot be converted, since that needs the face fluxes at the start of
the transient. Restart such a transient from its steady state.

.. note::

   In eigenvalue mode the written fluxes, ``powerDensity``,
   ``secondaryPowerDensity`` and ``power`` correspond to the target
   :math:`P_t`, so a point-kinetics transient started from a written time
   starts at :math:`P_t`, consistently with ``powerDensity``, and an
   eigenvalue run restarted from it keeps the target. The log lines
   ``power:`` and ``pow:`` give the power computed before the normalisation
   of the iteration, :math:`P_t\,k_n/k_{n-1}`, which tends to :math:`P_t` as
   :math:`k_\mathrm{eff}` converges. Earlier versions wrote the ``power`` and
   the power densities before the normalisation (in a 20-step 2D_MSFR test
   :math:`3.4 \times 10^{-4}` above :math:`P_t`), and an eigenvalue run
   restarted from such a time took that ``power`` as its target: set
   ``power`` to the target in a start time written by an earlier version.

-------------------------------------------------------------------------------

Starting and restarting
-----------------------

Spatial solvers: an eigenvalue run needs only ``power`` (and optionally an
initial ``keff``). A transient restarts from a time written by the eigenvalue
run, whose *reactorState* contains the converged ``keff``.

In eigenvalue mode each iteration first scales the fluxes of the previous
iteration to the target power on the current cross sections and cell volumes,
which feedback and mesh deformation change between iterations, then multiplies
``keff`` by the power of the new fluxes divided by the target power: the ratio
of the powers of two successive fluxes on one operator. An eigenvalue run
restarted before convergence therefore continues the uninterrupted run
(3D_SmallESFR restarted after 5 of 15 iterations, with the mesh of the restart
time deleted as described in :ref:`userguide_neutronics_coupling`: ``keff``
within 0.005 pcm of the uninterrupted run with diffusion and 0.0002 pcm with
SN; a 30-cell slab in SP3 with ``albedoSP3`` on both moments restarts with the
same ``keff`` in every digit, where earlier versions, which recomputed the
written face values of the condition, gave -42.7 pcm at the first iteration).
Earlier versions scaled the fluxes on the current cross sections and
volumes only at the first iteration of a run, so that before convergence
``keff`` also contained the change of the power of the previous fluxes between
two iterations: in 3D_SmallESFR up to 136 pcm lower with diffusion and 357 pcm
lower with SN, whose single outer iteration per call accumulates it, and a
restart after 5 iterations differed from the uninterrupted run by 59 pcm
(diffusion) and 55 pcm (SN) at iteration 6. The converged ``keff`` is the
same within what the tolerance of the flux solvers allows: once the group
solves take no iteration, ``keff`` stays where the iteration stands (2D_MSFR
eigenvalue stage: 0.6 pcm between the two versions after 2000 iterations).

Point kinetics: a new transient needs ``power``, the total power of the
domain, consistent with the ``powerDensity`` field of the start time and with
the thermal-hydraulics: ``power`` equals
:math:`\int_V (\varepsilon_f\,\mathtt{powerDensity} +
\varepsilon_2\,\mathtt{secondaryPowerDensity})\,dV`, where
:math:`\varepsilon_f` and :math:`\varepsilon_2` are the ``fuelFraction`` and
``secondaryPowerVolumeFraction`` of the spatial *nuclearData* that produced
the fields (with ``fractionToSecondaryPower`` 0 the second term is 0);
``power`` is therefore smaller than the volume integral of ``powerDensity``
whenever ``fuelFraction`` is below 1 - ``fractionToSecondaryPower``. Keep the
value written by the eigenvalue run, which satisfies this relation. At every
solve the solver adds the restart entries
(``fissionPower`` and those listed above). To continue an interrupted
transient, restart from its last written time. To start a new transient from a
written time, delete ``fissionPower``, ``powerTarget``,
``externalSourcePowerRef``, ``externalSourceModulation``, ``powerRecord`` and
``GEMReferencePhi``, keep ``power``, and delete ``precursorPowers`` for an
equilibrium start and the ``*Ref`` entries to take the current averages as
references. With ``writePrecision 17`` in ``system/controlDict`` a restart
reproduces the point-kinetics state exactly.

Examples. Spatial eigenvalue run:

.. code-block:: cpp

   keff    1.0;
   power   3.0e9;      // W

Point kinetics with decay power (from the tutorial ``reactorCases/2D_FFTF``,
shortened):

.. code-block:: cpp

   power   1.111111e6;     // W, total power at the start
   decayPowerTimeProfile
   {
       type        table;
       startTime   910;      // the table time is t - startTime
       table       table
       (
           ( -12   55667 )
           (  -2   55667 )
           ( ... )
       );
   }

The Python API reads ``keff`` with foamlib
(``pythonapi/foamForNuclear/case/case.py``). The ``Alltest`` scripts of
``2D_MSFR``, ``3D_SmallESFR`` and ``Godiva_SN`` read it with
``foamDictionary <time>/uniform/reactorState -entry keff -value``.
