.. _userguide_thermalhydraulics_subsolvers:

.. _userguide_thermalhydraulics_solvers:

Solvers
=======

Thermal-hydraulics calculations are performed by region solvers selected in
``regionSolvers`` of ``system/regionsDict`` (see
:ref:`Achieving coupled solutions <couplingGF>`):

- :ref:`onePhase <onePhase>`: one fluid and one stationary structure, in clear
  fluid and in porous zones;
- :ref:`twoPhase <twoPhase>`: two fluids and one stationary structure;
- :ref:`rhoPimpleFoam <rhoPimpleFoam>`: OpenFOAM's rhoPimpleFoam as a region
  solver, for clear fluids (the only fluid solver of ``FSILoop``).

``onePhase`` and ``twoPhase`` derive from
:ref:`thermalHydraulicsModel <thermalHydraulicsModel>`, which reads the entries
common to both; ``rhoPimpleFoam`` does not. The equations of onePhase are on
the page :ref:`userguide_thermalhydraulics_formulation`, its numerics on
:ref:`userguide_thermalhydraulics_discretizationSolution`; the equations,
numerics and time step of twoPhase on
:ref:`userguide_thermalhydraulics_formulation_twoPhase`. For a case
prepared for an earlier version, read :ref:`userguide_thermalhydraulics_changes`.

-------------------------------------------------------------------------------

How GeN-Foam calls a region solver
----------------------------------

At each time step GeN-Foam advances the time, maps the coupling fields
between the regions, and calls ``correctPhysics`` of each solver of
``Level_0`` once, in the order of *regionsDict* (a loop calls its own
solvers; see :ref:`couplingGF`). After all the regions, it asks each solver
for its largest time step (``maxDeltaT``) and, with ``adjustTimeStep true``,
takes the smallest one (see `Time step`_). The functions of a thermal-hydraulics
solver used by the loops are:

.. list-table::
   :widths: 28 36 36
   :header-rows: 1

   * - Function
     - onePhase
     - rhoPimpleFoam
   * - ``correctPhysics``
     - one time step of the PIMPLE algorithm below
     - one time step of rhoPimpleFoam
   * - ``correctTightlyCoupledPhysics``
     - regime maps, drag and heat-transfer coefficients, then the energy
       equation (if ``solveEnergy``); no flow solution
     - the energy equation (if ``solveEnergy``)
   * - ``getResidual``
     - largest initial residual of the ``p_rgh`` and energy solves of the
       last ``correctPhysics``, over all its outer iterations (plus those of
       later ``correctTightlyCoupledPhysics`` calls)
     - largest initial residual of the pressure and energy solves since the
       last ``correctPhysics`` began
   * - ``getThermalResidual``
     - largest initial residual of the energy solves of the last call
     - as ``getResidual``

``picardLoop`` repeats ``correctPhysics`` of its solvers until the largest
``getResidual`` is below ``maxResidual``. ``picardLoopNoFluid`` calls
``correctPhysics`` once and then repeats ``correctTightlyCoupledPhysics``,
with ``getThermalResidual``. ``CHTLoop`` accepts onePhase and rhoPimpleFoam
as the fluid solver; it makes the temperature and the heat flux continuous
at the interface with the fluid conductivity ``kappaEff`` (option
``fluidKappa``); with ``includeFluidMechanicsInLoop false`` (default
true) its iterations after the first call ``correctTightlyCoupledPhysics``
of the fluid. ``FSILoop`` accepts only
rhoPimpleFoam (see `rhoPimpleFoam`_).

Since the residual of onePhase includes the first outer iteration of the
time step, a ``picardLoop`` with onePhase converges only when the first
initial residuals of a time step are below ``maxResidual``, that is when the
coupling no longer changes the solution.

-------------------------------------------------------------------------------

onePhase
--------

onePhase solves the mass, momentum and energy balances of one fluid in
clear-fluid and porous cells (see :ref:`userguide_thermalhydraulics_formulation`)
with a PIMPLE algorithm controlled by
:doc:`customPimpleControl <../../../cppapi/generated/solutionControl/customPimpleControl/customPimpleControl>`.
Its momentum and pressure algorithm derives from that of OpenFOAM's
reactingTwoPhaseEulerFoam (no momentum predictor, the
``faceMomentum`` variant as the ``faceCentered`` mode), its buoyancy and
closed-domain treatment from buoyantPimpleFoam.

One time step (``onePhase::correctPhysics``):

#. The switches ``solveFluidMechanics`` and ``solveEnergy`` are read from
   ``PIMPLE`` (they can be changed during a run).
#. Outer loop (``customPimpleControl::loop``), at most ``nOuterCorrectors``
   iterations, ended earlier by ``residualControl``. In each iteration:

   #. If either switch is true, the models are corrected
      (``onePhase::correctModels``): the regime maps, then ``FSPair``:
      :math:`Re`, the directional :math:`Re_i`, the drag tensor
      :math:`\mathbf{K}_d` (with its field relaxation) and the
      heat-transfer coefficient :math:`H` (with its field relaxation), with
      the velocity and temperature of the previous iteration.
   #. If ``solveFluidMechanics`` (``onePhase::correctFluidMechanics``):

      #. the turbulence model is corrected;
      #. the momentum matrix is assembled and relaxed (``UEqn_1p.H``); it is
         not solved;
      #. pressure correctors (``pEqn_1p.H``, or ``pEqnf_1p.H`` in the mode
         ``faceCentered``), at most ``nCorrectors``: each builds the face
         fluxes predicted from the momentum matrix with the buoyancy and
         pump fluxes, solves the ``p_rgh`` equation
         (``nNonOrthogonalCorrectors`` + 1 times), corrects the fluxes,
         reconstructs the velocity, and updates :math:`p` (limited by
         ``pMin``), the closed-domain pressure level, :math:`\rho` and
         :math:`p_{rgh}` (see :ref:`userguide_thermalhydraulics_discretizationSolution`);
      #. the continuity error is updated and printed; at the final outer
         iteration its cumulative value is added up.
   #. If ``solveEnergy`` (``onePhase::correctEnergy``): the energy equation
      is assembled with the semi-implicit heat exchange with the structure,
      relaxed and solved (``EEqn_1p.H``); the thermophysical model updates
      :math:`T`, :math:`\rho` and the properties; the structure (power
      models, passive structure, heat exchangers) is updated with the fluid
      temperature from before the solve; :math:`\kappa`, :math:`c_p`,
      :math:`\mu`, :math:`Pr` and ``kappaEff`` are updated.

#. After the time step GeN-Foam calls ``onePhase::maxDeltaT`` (Courant
   number) and writes the fields at write times, including the restart
   state (see :ref:`userguide_thermalhydraulics_discretizationSolution`).

The structure and the fluid are thus coupled within each outer iteration:
:math:`H` and the structure temperatures lag by one energy solve, and more
outer iterations reduce the lag. With ``solveFluidMechanics false`` the flow
is frozen (the continuity error keeps the value computed at start-up); with
both switches false the loop runs without solving anything.

-------------------------------------------------------------------------------

rhoPimpleFoam
-------------

The region solver ``rhoPimpleFoam`` (folder
*applications/modules/thermalHydraulics/onePhaseRhoPimpleFoam*) runs the
algorithm of OpenFOAM's rhoPimpleFoam of v2606, unchanged in v2612: the
same files for the continuity, momentum, energy and pressure equations
(``rhoEqn.H``, ``UEqn.H``, ``EEqn.H``, ``pEqn.H``, ``pcEqn.H``), with the
thermophysical model of *thermophysicalProperties*, OpenFOAM's compressible
turbulence models, ``MRFProperties``, ``fvOptions``, the pressure limits
of ``pressureControl`` (``pMin``, ``pMax``, ``pMinFactor``, ``pMaxFactor``)
and the density limits ``rhoMin`` and ``rhoMax``. It uses no *phaseProperties*, porous zones or
gravity; as in OpenFOAM's rhoPimpleFoam, the momentum equation has no
gravity term and ``g`` is not read. The solved pressure is the pressure of
the thermophysical model, so that the density follows the pressure.

What the wrapper adds or changes:

* ``solveEnergy`` (required entry of ``PIMPLE``): solve the energy equation,
  also in ``correctTightlyCoupledPhysics``;
* the field ``stressTensor`` [Pa], computed at the end of each
  ``correctPhysics`` as :math:`-\boldsymbol{\sigma}_\mathrm{dev} - p\,\mathbf{I}`
  with :math:`\boldsymbol{\sigma}_\mathrm{dev}` = ``devRhoReff`` of the
  turbulence model: ``FSILoop`` applies it as the traction on the solid;
* the field ``kappaEff`` [W/(m K)], the effective conductivity of the
  thermophysical model with the turbulent diffusivity, updated after each
  energy solve, for ``CHTLoop`` and ``FSILoop``;
* the residual reported to the loops (see the table above);
* ``removeBaffles``, as onePhase.

Differences from the OpenFOAM application: ``correctPhi`` defaults to false;
the mesh does not move by itself (``mesh.controlledUpdate()`` is not
called): it moves only under ``FSILoop``, which deforms it before calling
the solver, and ``moveMeshOuterCorrectors`` and ``correctPhi`` act on that
motion; ``checkMeshCourantNo`` is read without effect; local time stepping
(``localEuler``) is not available; the time step is set by GeN-Foam from
``maxCo`` and ``maxDeltaT`` (see `Time step`_), without the initial
reduction of the first time step to ``maxCo``; the cumulative continuity
error restarts from zero at every run.

With ``FSILoop`` (the only fluid solver it accepts), each iteration of the
loop calls ``correctPhysics`` of rhoPimpleFoam, passes the traction
(``stressTensor``) and the temperature of the interface to the solid
(weighted with ``kappaEff``, option ``fluidKappa``, or with a heat-transfer
coefficient, option ``useHTC``), solves the solid, and moves the fluid mesh
with the displacement of the interface. The loop repeats until the
interface residual is below ``maxResidual``, with at least
``minIterations`` and at most ``maxIterations`` iterations (see
:ref:`FSILoop <FSILoop>`). The tutorial ``featureCases/2D_HronTurekFSI3``
uses this coupling.

-------------------------------------------------------------------------------

twoPhase
--------

twoPhase solves a mass, a momentum and an energy balance for each of two
fluids, with one pressure ``p_rgh``, in clear-fluid and porous cells. Its
pressure-velocity algorithm derives from that of OpenFOAM's
reactingTwoPhaseEulerFoam (no momentum predictor, partial elimination of the
interphase drag, the ``faceMomentum`` variant as the ``faceCentered``
mode); the phase fractions are solved by MULES (explicit, with sub-cycles)
or by an implicit upwind scheme. The equations as coded, the steps of a time
step, the pressure equation in each mode and the time-step control are on
the page :ref:`userguide_thermalhydraulics_formulation_twoPhase`; the inputs
on the class page :ref:`twoPhase <twoPhase>`; the models of
*phaseProperties* on
:ref:`modules_thermalHydraulics_porousMedium_physicsModelsTwoPhase` and
:ref:`modules_thermalHydraulics_porousMedium_twoPhaseSpecific`.

For the loops, ``correctPhysics`` runs one time step,
``correctTightlyCoupledPhysics`` corrects the models and solves the energy
equations (if ``solveEnergy``), ``getResidual`` returns the largest initial
residual of the ``p_rgh`` and energy solves since the last
``correctPhysics`` began and ``getThermalResidual`` that of the energy
solves. twoPhase can be used in ``picardLoop`` and ``picardLoopNoFluid``;
``CHTLoop`` and ``FSILoop`` do not accept it.

-------------------------------------------------------------------------------

.. _userguide_thermalhydraulics_timeStep:

Time step
---------

With ``adjustTimeStep true`` in *controlDict*, each solver proposes a time
step. onePhase and rhoPimpleFoam use their Courant number
:math:`Co = \tfrac{1}{2}\,\Delta t \max_P \left(\sum_f |\phi_f| /
V_P\right)`, with the volume flux of the fluid :math:`\phi_\alpha/\alpha` in
onePhase (the interstitial velocity) and :math:`\phi/\rho` in
rhoPimpleFoam:

.. math::

   \Delta t_\mathrm{new} = \min\left( \Delta t\,
   \min\left( \frac{Co_\mathrm{max}}{Co},\
   1 + 0.1\,\frac{Co_\mathrm{max}}{Co},\ 1.2 \right),\
   \Delta t_\mathrm{max} \right)

with :math:`Co_\mathrm{max}` = ``maxCo`` (default 1) and
:math:`\Delta t_\mathrm{max}` = ``maxDeltaT`` (default no limit), as in
OpenFOAM's ``setDeltaT.H``. GeN-Foam takes the smallest proposal of all the
solvers, limits it from below by ``minDeltaT`` (default :math:`10^{-300}`
s, ``VSMALL``) and from above by 1.2 times the previous time step. The
Courant number is computed at the end of the time step, so that it limits
the next one. twoPhase uses another formula, with ``maxCoTwoPhase``,
``marginToPhaseChange``, ``maxDeltaTMaxRelInc`` (growth of at most 10 % by
default), the Courant number of the relative velocity and its own default
``minDeltaT`` of :math:`10^{-69}` s (see
:ref:`userguide_thermalhydraulics_formulation_twoPhase`). The first time step
is the smaller of ``deltaT`` and the time
step stored in the start time (or the stored one with ``useStoredDeltaT
true``), without a check of the Courant number.

-------------------------------------------------------------------------------

Class pages
-----------

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../cppapi/generated/modules/thermalHydraulics/**



.. raw:: html

   <br><br>


.. See refs:
    :ref:`RADMAN2021111178 <RADMAN2021111178>`
    :ref:`RADMAN2021111422 <RADMAN2021111422>`
