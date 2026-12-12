.. _neutronics_tipsAndTricks:

Tips and common mistakes
========================

Usual workflow
--------------

1. Steady state: a spatial solver in eigenvalue mode
   (``eigenvalueNeutronics true``), coupled with the thermal-hydraulics (and
   thermo-mechanics), run until :math:`k_\mathrm{eff}` (``keff_ =`` in the
   log) and the temperatures no longer change.
2. Transient: restart from the last written time with
   ``eigenvalueNeutronics false``, either with the same spatial solver (the
   converged ``keff`` of *reactorState* keeps the initial state critical) or
   with ``pointKinetics`` selected in ``regionsDict``. Point kinetics rescales
   the ``powerDensity`` written by the steady state; keep the ``power``
   written in *reactorState* at that time, the target power to which the
   written ``powerDensity`` corresponds. ``power`` is the total power of the
   domain, :math:`\int_V q\,dV`.
   ``powerDensity`` is per unit fuel volume, so with
   the same ``fuelFraction`` in all fuel zones its volume integral is
   ``power``/``fuelFraction`` (1.49 times ``power`` in ``3D_KIWI-B-4E``,
   ``fuelFraction`` 0.672); setting ``power`` to that integral gives a wrong
   initial power.

The ``Allrun`` script of the tutorial
``featureCases/2D_onePhaseAndPointKineticsCoupling`` follows this sequence
(diffusion steady state, then point-kinetics transient).

-------------------------------------------------------------------------------

Inputs that are ignored without a message
-----------------------------------------

.. list-table::
   :widths: 45 55
   :header-rows: 1

   * - Written
     - Read by the code
   * - file ``constant/<region>/CRMove``
     - file ``constant/<region>/CRmove``
   * - ``"adjoint_flux.*"``, ``"adjoint_prec.*"`` in *fvSolution*
     - ``"adjointFlux.*"``, ``"adjointPrec.*"``
   * - a variable of ``xsVariables`` with a misspelled field name
       (``Tfuel``)
     - the field name (``TFuel``); a wrong name creates a field of zeros
   * - a mapping target with a misspelled name
     - the exact field name of the target region

A list under ``pseudoTimeSteps``, ``pseudoTimeStepSize`` or
``pseudoTimeRelaxation`` stops the run; per-group values go in
``pseudoTimeStepsList``, ``pseudoTimeStepSizeList`` and
``pseudoTimeRelaxationList``. Three entries of earlier versions stop the run
at start-up with an error that names the entry to use: ``pTarget`` in
*reactorState* (use ``power``), ``liquidFuel`` in ``system/controlDict``
(use ``liquidFuel`` in *neutronicsProperties*) and ``coolantFeedbackZones``
in *nuclearData* (point kinetics; use ``coolFeedbackZones``, or the ``zones``
of the ``TCool`` and ``rhoCool`` terms of ``reactivityFeedback``). Earlier
versions (from January 2026) ignored the first two without a message: the
spatial solvers took a target power of 1 W (point kinetics stopped on the
missing ``power``) and the fuel type of *neutronicsProperties*. No version
read ``coolantFeedbackZones``: the coolant terms were averaged over the whole
mesh.

These keywords, also read by no code, give a warning at start-up that names
what to use instead:

.. list-table::
   :widths: 45 55
   :header-rows: 1

   * - Written
     - Read by the code
   * - ``model`` (*neutronicsProperties*)
     - the solver of the region in ``regionSolvers`` of ``regionsDict``
   * - ``isExternalSource`` (*externalSource*)
     - ``externalSourceNeutronics true`` (*neutronicsProperties*)
   * - ``externalSourceModulationNameFromFMU`` (*externalSource*)
     - ``externalSourceModulationTimeProfile { type fmi; nameFromFMU <port>;
       initialValue 1; }``
   * - ``externalReactivityNameFromFMU`` (*nuclearData*)
     - a ``timeProfileReactivity`` term of ``reactivityFeedback`` with
       ``timeProfile { type fmi; nameFromFMU <port>; }``
       (``externalReactivityTimeProfile { ... }`` with the flat keywords)
   * - ``ROMAcceleration true`` (*fvSolution*, ``neutronTransport``)
     - nothing: no solver has this acceleration (``false``, written by the
       Python API, gives no warning)

-------------------------------------------------------------------------------

Units
-----

* All inputs are in SI units: cross-sections in 1/m, ``sigmaPow`` in J/m,
  ``IV`` in s/m, ``D`` in m.
* ``defaultPrec`` is in 1/m\ :sup:`3`; ``adjointDefaultPrec`` is in
  1/(m\ :sup:`2` s), the unit of the importance.
* Point-kinetics feedback coefficients are absolute reactivity per unit of the
  averaged quantity (1/K, m\ :sup:`3`/kg); the log prints reactivities in pcm.
* With ``fastNeutrons false`` the Doppler coefficient is in K\ :sup:`-1/2` and
  must be negative for negative feedback.

-------------------------------------------------------------------------------

Checks
------

* Every cell of the neutronics mesh must belong to a zone of the reference
  state of *nuclearData*, and every cellZone must be listed there.
* Fields that are mapped in keep their default where the source mesh does not
  cover the neutronics mesh: 0 K for the temperatures,
  :math:`10^{-15}` kg/m\ :sup:`3` for ``rhoCool``. Visualise ``TFuel`` and
  ``rhoCool`` after the first step.
* In SP3 start ``defaultFlux2`` at 0.
* For SN with many directions and groups, count the files written per time
  step (:math:`8NG` angular fluxes per processor, :math:`4NG` on a 2-D mesh)
  before running on a cluster with a file quota.
* Liquid-fuel point kinetics: compute the precursor equilibrium once
  (``initPrecursorsLiquidFuel true``), then restart the transients with the
  flag ``false``; use ``Gauss upwind`` for ``div(phi_,precStar_)``.
* For a restart that must reproduce point kinetics exactly, set
  ``writePrecision 17``.
* In a parallel run decomposed with ``decomposePar -region <region>``, copy
  ``<startTime>/uniform`` into each processor directory: without
  *reactorState* the spatial solvers run with ``keff`` 1 and ``power`` 1 W
  (:ref:`neutronics_the-reactorstate-dictionary`).
