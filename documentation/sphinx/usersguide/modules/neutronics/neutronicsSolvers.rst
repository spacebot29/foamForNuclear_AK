.. _userguide_neutronics_subsolvers:

Solvers
=======

The neutronics solvers are region solvers of GeN-Foam, selected per region by
their type name in ``system/regionsDict``
(:ref:`userguide_neutronics_coupling`). All derive from the base class
:ref:`neutronics <neutronics>`, which reads *neutronicsProperties*,
*reactorState* and *externalSource*, creates the power-density and coupling
fields and deforms the mesh; each solver implements its own time-step function
(:ref:`userguide_neutronics_numerics`). The four spatial solvers
use the cross-section class :ref:`XS <XS>`; point kinetics does not. The class
pages linked below list the options of each class; this page summarises what
each solver needs and where its limits are.

-------------------------------------------------------------------------------

diffusionNeutronics
-------------------

Multigroup diffusion with discontinuity factors, in eigenvalue or transient
mode (:ref:`Fiorina et al., 2016 <FIORINA2016212>`). Most tutorials and
regression tests use it, and it is the only spatial solver with an external
source.

* Files: *neutronicsProperties*, *nuclearData* (cross-section format);
  optional *reactorState* (defaults ``keff`` 1 and ``power`` 1 W),
  *externalSource* and *CRmove*; field ``defaultFlux`` (required);
  *fvSolution* with ``neutronTransport``.
* Options: liquid fuel, external source, discontinuity factors and their
  adjustment, control-rod motion, ``albedoSP3`` boundary condition,
  ``integralPredictor``, ``implicitPredictor``, ``aitkenAcceleration``.
* Tutorials: ``guidedCases/1_reactorSlab_1D_1Gr_neutronicDiffusion`` and
  ``2_reactorSlabReflected_1D_1Gr_neutronicDiffusion``,
  ``reactorCases/3D_SmallESFR``, ``reactorCases/2D_MSFR``,
  ``reactorCases/3D_NTPfuelAssembly``,
  ``featureCases/2D_externalSourceDiffusion``.

-------------------------------------------------------------------------------

SP3Neutronics
-------------

Simplified P3: two moments per group, so two equations per group instead of
one (:ref:`Fiorina et al., 2017 <FIORINA2017419>`, with an application to the
CROCUS reactor).

* Files: as diffusion, plus the field ``defaultFlux2`` (required), with
  ``albedoSP3`` and ``forSecondMoment true`` on vacuum boundaries. Start
  ``defaultFlux2`` at 0.
* Not available: external source (ignored, with a warning).
* The total cross-section :math:`\Sigma_r + \Sigma^{(0)}_{g \to g}` must be
  positive everywhere: SP3 cannot be used in void zones. A cell where it is
  0 stops the run with an error that names the energy group and the cell
  zones. A negative value, from cross sections extrapolated outside the
  states of nuclearData (for example ``TFuel`` or ``rhoCool`` not mapped
  before the first solve), makes the second-moment diffusion coefficient
  negative and prints a warning, once per group and run.
* With 21 or more energy groups the second moments are named
  ``fluxStar2nd<g>`` instead of ``fluxStar2<g>`` (``fluxStar2<g>`` would be
  the name of ``fluxStar<g+20>``), with a warning at start-up.
* Transients: the fission source is updated within the inner iterations,
  as in diffusion. The inner iterations converge more slowly than in
  diffusion, the more so the closer a reactivity step is to
  :math:`\beta` (one-group slab, step of 0.75 :math:`\beta`: 270 inner
  iterations per time step of 1 ms on average, the first two time steps
  unconverged after 300, against 3 in diffusion), and
  ``implicitPredictor`` gives a wrong starting flux. The first call of a run
  that stops at ``maxNeutronIterations`` with the residual above
  ``neutronIterationResidual`` prints a warning. See
  :ref:`userguide_neutronics_limitations`.
* Tutorial: ``reactorCases/3D_KIWI-B-4E`` (steady state, followed by a
  point-kinetics transient).

-------------------------------------------------------------------------------

SNNeutronics
------------

Discrete ordinates with anisotropic scattering up to Legendre order 7.

* Files: as diffusion, plus *quadratureSet*; field ``defaultFlux`` (required)
  with the ``inletOutlet`` vacuum condition; ``legendreMoments`` and
  optionally ``isLowMemory`` in *neutronicsProperties*.
* Not available: discontinuity factors, external source (ignored, with a
  warning), ``albedoSP3``, ``integralPredictor``, ``implicitPredictor``,
  ``aitkenAcceleration``.
* Eigenvalue mode is the tested use. Transients are not tested and not
  accelerated: in a 5-step SN transient of ``3D_SmallESFR`` every time step
  stopped at the limit of 50 sweeps, with a residual above
  :math:`10^{-3}` for a tolerance of :math:`10^{-6}`.
* Eigenvalue mode: at every time step the fluxes of the previous step are
  normalised to ``power`` on the current cross sections and cell volumes
  before the precursors are computed, as in the other solvers.
* Mesh deformation: the face fluxes of the directions are computed again
  after each move of the mesh (:ref:`userguide_neutronics_coupling`).
* Each direction of each group is a field: :math:`8 N G` fields to solve and to
  write. On a mesh with empty directions (2-D, or 1-D) a direction and its
  mirror about them have the same angular flux, so only the octants with
  positive components along them are solved: :math:`4 N G` fields in 2-D,
  :math:`2 N G` in 1-D, with the same results at round-off once the
  iterations converge (:ref:`userguide_neutronics_quadratureSet`).
* Tutorial: ``reactorCases/Godiva_SN``.

-------------------------------------------------------------------------------

adjointDiffusionNeutronics
--------------------------

Adjoint of the multigroup diffusion operator, for importance functions in
eigenvalue mode.

* Files: the dictionaries of diffusion; fields ``adjointDefaultFlux``
  (required, read in place of ``defaultFlux``, which the adjoint does not
  read) and ``adjointDefaultPrec`` (optional, 1/(m\ :sup:`2` s)).
* Transient mode is not supported: with ``eigenvalueNeutronics false`` the
  solver stops with an error at start-up.
* The solver updates ``keff`` in *reactorState*; ``power`` keeps the value
  read. It
  overwrites ``powerDensity`` and ``secondaryPowerDensity`` with values
  computed from the importance, which have no physical meaning: do not map
  them to other regions.
* Liquid fuel: the adjoint precursor convection uses the scheme entry of
  the forward solvers, ``div(phi_,precStar_)``
  (:ref:`userguide_neutronics_numerics`). In the eigenvalue stage of
  ``2D_MSFR`` (150 iterations from one thermal-hydraulic state, solves to
  :math:`10^{-10}`) :math:`k_\mathrm{eff}` is 0.973009102, against
  0.973009105 from ``diffusionNeutronics`` on the same state.
* No tutorial uses this solver.

-------------------------------------------------------------------------------

pointKinetics
-------------

Point kinetics with reactivity feedback, external source and liquid fuel, in
transient mode only (:ref:`Radman et al., 2022 <RADMAN2022108891>`). It
rescales the power density computed before by a spatial solver. See
:ref:`userguide_neutronics_pointKinetics`.

* Files: *neutronicsProperties* (``fastNeutrons`` with the flat Doppler
  keyword), *nuclearData* (point-kinetics format, reactivity terms in the
  block ``reactivityFeedback``), *reactorState* (``power`` required), optional
  *externalSource*; no flux field is required; liquid fuel adds
  ``neutronTransport`` in *fvSolution* and the scheme ``div(phi_,precStar_)``.
* Tutorials: ``featureCases/2D_onePhaseAndPointKineticsCoupling``,
  ``featureCases/2D_onePhaseAndSubcriticalPointKineticsCoupling``,
  ``verificationAndValidation/validation/thermalHydraulics/2D_FFTF``, ``reactorCases/3D_KIWI-B-4E`` (transient after
  an SP3 steady state), ``reactorCases/1D_MSR_pointKinetics``,
  ``reactorCases/1D_thermalMSR_pointKinetics``, ``fmuCases/2D_PKCoupleFMI``.

-------------------------------------------------------------------------------

Class pages
-----------

.. toctree::
   :maxdepth: 1

   ../../../cppapi/generated/modules/neutronics/diffusion/diffusionNeutronics
   ../../../cppapi/generated/modules/neutronics/SP3/SP3Neutronics
   ../../../cppapi/generated/modules/neutronics/SN/SNNeutronics
   ../../../cppapi/generated/modules/neutronics/adjointDiffusion/adjointDiffusionNeutronics
   ../../../cppapi/generated/modules/neutronics/pointKinetics/pointKineticNeutronics
   ../../../cppapi/generated/modules/neutronics/spatialNeutronics/spatialNeutronics
   ../../../cppapi/generated/modules/neutronics/neutronics
   ../../../cppapi/generated/crossSections/XS/XS/XS
   ../../../cppapi/generated/crossSections/XS/nuclearDataOneEnergy/nuclearDataOneEnergy

Helper classes of the solvers, with the reactivity terms of point kinetics
(their keywords are listed on the solver pages above):

.. toctree::
   :maxdepth: 1

   ../../../cppapi/generated/modules/neutronics/common/delayedNeutronPrecursors/delayedNeutronPrecursors
   ../../../cppapi/generated/modules/neutronics/common/liquidFuelTransport/liquidFuelTransport
   ../../../cppapi/generated/modules/neutronics/SN/SNQuadrature/SNQuadrature
   ../../../cppapi/generated/modules/neutronics/SN/SNScatteringSource/SNScatteringSource
   ../../../cppapi/generated/modules/neutronics/pointKinetics/prkeIntegrator/prkeIntegrator
   ../../../cppapi/generated/modules/neutronics/pointKinetics/externalNeutronSource/externalNeutronSource
   ../../../cppapi/generated/modules/neutronics/pointKinetics/liquidFuelPointKinetics/liquidFuelPointKinetics
   ../../../cppapi/generated/modules/neutronics/pointKinetics/powerFieldScaler/powerFieldScaler
   ../../../cppapi/generated/modules/neutronics/pointKinetics/pointKineticsFeedback/pointKineticsFeedback
   ../../../cppapi/generated/modules/neutronics/pointKinetics/pointKineticsFeedback/reactivityFeedback/reactivityFeedback
   ../../../cppapi/generated/modules/neutronics/pointKinetics/pointKineticsFeedback/fieldAverageFeedback/fieldAverageFeedback
   ../../../cppapi/generated/modules/neutronics/pointKinetics/pointKineticsFeedback/dopplerFeedback/dopplerFeedback
   ../../../cppapi/generated/modules/neutronics/pointKinetics/pointKineticsFeedback/linearFieldFeedback/linearFieldFeedback
   ../../../cppapi/generated/modules/neutronics/pointKinetics/pointKineticsFeedback/drivelineFeedback/drivelineFeedback
   ../../../cppapi/generated/modules/neutronics/pointKinetics/pointKineticsFeedback/GEMFeedback/GEMFeedback
   ../../../cppapi/generated/modules/neutronics/pointKinetics/pointKineticsFeedback/timeProfileReactivity/timeProfileReactivity

The class pages are generated from the YAML file next to the header of each
class in the source code.
