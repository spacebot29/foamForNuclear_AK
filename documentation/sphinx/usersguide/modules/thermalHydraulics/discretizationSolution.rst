.. _userguide_thermalhydraulics_discretizationSolution:

Numerics: discretization and solution
=====================================

Discretization and solution are set, as in any OpenFOAM solver, in the
*fvSchemes* and *fvSolution* dictionaries of *system/<region>*. This page
describes how onePhase discretizes and solves the equations of
:ref:`userguide_thermalhydraulics_formulation` within the time step of
:ref:`userguide_thermalhydraulics_solvers`, and which entries it reads.
rhoPimpleFoam reads the entries of OpenFOAM's rhoPimpleFoam and
``solveEnergy`` (required) in ``PIMPLE``; the discretization of twoPhase is
described on :ref:`userguide_thermalhydraulics_formulation_twoPhase` and
its entries on :ref:`twoPhase <twoPhase>`. The momentum modes and the
velocity reconstruction below apply to twoPhase too, per fluid.

-------------------------------------------------------------------------------

Momentum modes
--------------

``momentumMode`` in ``PIMPLE`` (default ``cellCentered``) selects how the
face fluxes of the pressure equation are predicted from the momentum
equation and how the velocity is obtained from them. In all modes the
momentum matrix is assembled and not solved; :math:`A` and :math:`H` denote
its diagonal and its off-diagonal part with the explicit sources, as in
OpenFOAM, and :math:`\mathbf{F} = -gh\,\nabla\rho_b + \mathbf{S}_p` the
buoyancy and pump terms, which enter through the face fluxes only.

``cellCentered``
  The momentum matrix includes the time derivative (scheme
  ``ddt(alpha,rho,U)``, for instance ``Euler`` or ``backward``). With
  :math:`\mathbf{H}/A` the cell velocity predicted without pressure, the
  predicted flux is (``pEqn_1p.H``, ``calcPhiSbyA_1p.H``)

  .. math::

     \phi^*_\alpha = \alpha_f \left[ \left(\frac{\mathbf{H}}{A}\right)_f
     \cdot \mathbf{S}_f + c_\mathrm{ddt}
     + \left(\frac{\alpha}{A}\right)_f \mathbf{F}_f \cdot \mathbf{S}_f
     \right]

  with :math:`c_\mathrm{ddt}` the time-step-consistent correction below.
  After the pressure solve, the cell velocity is
  :math:`\mathbf{U} = \mathbf{H}/A + R\left[ (\alpha/A)_f\,(-\nabla
  p_{rgh} + \mathbf{F})_f \cdot \mathbf{S}_f \right]`, with :math:`R` the
  reconstruction of a cell vector from face fluxes (``fvc::reconstruct``).
  This is the algorithm of OpenFOAM's pressure-based solvers.

``cellCenteredFaceReconstruction``
  The fluxes of ``cellCentered``; the velocity is reconstructed from the
  corrected fluxes with the blend of ``porousInterfaceSharpness`` (see
  `Velocity reconstruction`_).

``faceCentered``
  The time derivative is moved from the cell momentum matrix to the face
  flux, as in the ``faceMomentum`` option of OpenFOAM's
  reactingTwoPhaseEulerFoam (``pEqnf_1p.H``):

  .. math::

     \phi^*_\alpha = \alpha_f\, r_f \left[ \frac{(\alpha\rho)^0_f}{\Delta t}\,
     \phi^0 + \mathbf{H}_f \cdot \mathbf{S}_f \right]
     + \alpha_f^2\, r_f\, \mathbf{F}_f \cdot \mathbf{S}_f,
     \qquad
     r_f = \frac{1}{A_f + (\alpha\rho)_f/\Delta t}

  with :math:`\phi^0` the fluid flux ``phi.fluid`` of the previous time
  step. The time derivative of the face flux is first-order implicit
  (Euler) whatever the ddt scheme of *fvSchemes*, which this mode does not
  use for the momentum; with ``steadyState`` the term still acts, with the
  time step as a pseudo time step. The velocity is reconstructed from the
  corrected fluxes (see `Velocity reconstruction`_). There is no ddtCorr
  term and no field relaxation of ``p_rgh`` in this mode.

The face-based velocity of ``faceCentered`` removes the oscillations of the
velocity along the flow at sharp changes of the fluid fraction or of the
drag, which the cell-centred interpolation of :math:`\alpha/A` produces in
``cellCentered``. 40 of the 44 tutorial input files that set
``momentumMode`` select ``faceCentered``, 3 ``cellCentered`` and 1
``cellCenteredFaceReconstruction``. ``cellCentered`` is the choice for
second-order time integration (``backward``) in clear fluid, since
``faceCentered`` is first order in time.

Where the fluid fraction or the drag changes between two cells, the pressure
drop over the face between them is first order in the cell size in all
modes. Over the two half cells the momentum equation gives
:math:`j\,\Delta x\,(K_P/\alpha_P^2 + K_N/\alpha_N^2)/2`, with :math:`j` the
superficial velocity. ``faceCentered`` uses :math:`(K_P + K_N)/2/\alpha_f^2`;
the cell-centred modes use the mean of :math:`\alpha/A`, which follows the
cell of lower drag, so that most of the drag of the half cell on the
higher-drag side is lost. For a porous zone of fluid fraction
:math:`\alpha_p` between clear-fluid zones and resolved by :math:`N` cells
along the flow, the drop is low by about
:math:`(1 - \alpha_p^2/\alpha_f^2)/N` with ``faceCentered``, with
:math:`\alpha_f = (1 + \alpha_p)/2`, and by :math:`1/N` with the cell-centred
modes: 3.4 % and 5 % for :math:`\alpha_p = 0.4` and :math:`N = 20`. On a 1-D
channel of ten porous zones (fluid fraction 0.4 to 1, drag 3.4e5 to 1.2e8),
the drop is low by 20 % with ``faceCentered`` and by 97 % with the
cell-centred modes at one cell per zone, and by 0.5 % and 2.8 % at 32 cells
per zone. In the cell-centred modes, a fixed-velocity inlet with
``fixedFluxPressure`` on a face of a porous cell also loses the drag of the
inlet half cell and gives about half the velocity in the inlet cell;
``fixedFluxExtrapolatedPressure`` on that inlet avoids both. For pressure
drops across porous zones use ``faceCentered`` with several cells per zone,
and ``porousInterfaceSharpness 1`` where the drag depends on the velocity
and the flow is one-dimensional.

-------------------------------------------------------------------------------

Pressure equation
-----------------

Each pressure corrector (``pEqn_1p.H`` or ``pEqnf_1p.H``, at most
``nCorrectors`` per outer iteration) first sets
:math:`p_{rgh} = p - \rho\, gh`, sets the fluid flux of the ``fixedValue``
flux patches to :math:`\mathbf{U}_b \cdot \mathbf{S}_b`
(``correctBoundaryFlux_1p.H``) and builds :math:`\phi^*_\alpha`. It then
solves, ``nNonOrthogonalCorrectors`` + 1 times (``solveP_rgh_1p.H``,
``calcrAUfSetSnGradCalcComp_1p.H``),

.. math::

   \underbrace{\frac{\dot{m}_\mathrm{err}}{\rho}
   - \left( \frac{\partial \alpha}{\partial t} + \nabla \cdot \phi_\alpha
   \right) + \frac{\alpha\,\psi}{\rho}\,\delta_t p_{rgh}}_{\text{compressibility}}
   + \nabla \cdot \phi^*_\alpha
   - \nabla \cdot \left( D_p\, \nabla p_{rgh} \right) = 0

with :math:`D_p = \alpha_f (\alpha/A)_f` in the cell-centred modes and
:math:`\alpha_f^2 r_f` in ``faceCentered``. :math:`\dot{m}_\mathrm{err}`
and :math:`\phi_\alpha` are those of the start of the corrector, and
:math:`\delta_t p_{rgh}` is the implicit time derivative minus its explicit
value (``correction(fvm::ddt(p_rgh))``), so that only the change of
:math:`p_{rgh}` within the corrector contributes. The compressibility part
is that of OpenFOAM's reactingTwoPhaseEulerFoam (``pEqnComp``): at
convergence it is the continuity equation of the fluid divided by
:math:`\rho`, with the change of density linearised through :math:`\psi`.
It vanishes for an incompressible fluid at constant :math:`\alpha`. Its
value at the solution, ``dgdt`` = :math:`-\,` ``pEqnComp`` :math:`\cdot\,
p_{rgh}`, is stored and written with the restart fields, and not used
otherwise by onePhase.

The ``fixedFluxPressure`` patches of ``p_rgh`` get the gradient that makes
the boundary flux equal :math:`\alpha_f \phi_b`. At the last non-orthogonal
corrector the flux becomes
:math:`\phi_\alpha = \phi^*_\alpha - D_p\, \nabla p_{rgh} \cdot
\mathbf{S}_f`, the fluid flux :math:`\phi = \phi_\alpha / \alpha_f`,
``p_rgh`` is relaxed with its field relaxation factor (cell-centred modes
only), and the velocity and :math:`|\mathbf{U}|` are updated. The
``p_rghFinal`` solver settings are used at the last non-orthogonal corrector
of the last pressure corrector (``nCorrectors``) of every outer iteration,
or only of the final outer iteration with ``finalOnLastPimpleIterOnly
true`` (OpenFOAM's ``pimpleControl``); when the correctors stop early
(``correctUntilConvergence``), they are not used.

Junction patches
~~~~~~~~~~~~~~~~

The pipe junctions (``discontinuousCyclicAMI`` patches, with
``conditionalCyclicAMI`` on ``U`` and ``pressureJumpAMI`` on ``p_rgh``)
couple only the fields read from the case. The fields built by the solver
(:math:`\alpha`, :math:`1/A`, :math:`\mathbf{H}/A`) take on each side the
value of the cell next to the face. Each pair of faces therefore gets one
coefficient and one predicted flux, those of the two half-cells in series
(``junctionFluxes_1p.H``):

.. math::

   \frac{1}{G} = \frac{1 - w}{G_s} + \frac{w}{G_n}, \qquad
   \phi^*_\alpha = G \left[ (1 - w)\,\frac{\phi^*_{\alpha,s}}{G_s}
   + w\,\frac{\phi^*_{\alpha,n}}{G_n} \right]

with :math:`G = D_p\,|\mathbf{S}_f|`, :math:`w = d_n/(d_s + d_n)` the
interpolation weight of the side (:math:`d` the distances of the two cell
centres from the face), and the subscripts :math:`s` and :math:`n` for the
values of this side and of the other side, :math:`\phi^*_{\alpha,n}` taken
in the direction of this side. In steady one-dimensional flow this is the
exact flux through the two half-cells. The faces of the two patches are
paired through the AMI interpolation, also when the two sides are on
different processors. Since :math:`G` and :math:`\phi^*_\alpha` scale with
the face area, the faces must match one to one (each face overlapping one
face of the other patch), as in the one-dimensional pipe networks; the run
stops otherwise. The flux that leaves one side then enters the other, and
the pressure matrix is symmetric. In the
mode ``cellCentered`` the velocity of a cell next to a junction takes from
the junction face the difference between the flux and the predicted flux of
its own side, divided by its fluid fraction, as it does from its internal
faces.

ddtCorr
~~~~~~~

In the modes ``cellCentered`` and ``cellCenteredFaceReconstruction``, the
predicted flux of :math:`\mathbf{H}/A` gets the time-step-consistent
correction of OpenFOAM's Euler multiphase solvers
(``MomentumTransferPhaseSystem::ddtCorrByAs``; ``ddtCorr_1p.H``):

.. math::

   c_\mathrm{ddt} = w_f \left( \phi^0 - \mathbf{U}^0_f \cdot \mathbf{S}_f
   \right) \left( \frac{\alpha^0 \rho^0}{A} \right)_f \frac{1}{\Delta t}

It makes the face flux of a converged time step independent of the time
step size, as the ddtCorr of single-phase OpenFOAM solvers does; without
it, transient results in clear fluid change with :math:`\Delta t`. It acts
on the face flux: in ``cellCentered`` the cell velocity of a converged time
step still depends on the time step where the momentum diagonal varies
between neighbouring cells (see :ref:`userguide_thermalhydraulics_limitations`).
The
weight :math:`w_f` is 1 where the face interpolate of the cell average of
the face fluid fractions is at least 0.99 (clear fluid, at least about one
cell away from a porous zone) and 0 elsewhere, and on every boundary patch
other than processor and cyclic patches: it is zero on non-coupled patches
and on the AMI-type couplings (cyclicAMI and the discontinuousCyclicAMI pipe
junctions, where the velocity is discontinuous by design). The coefficient
:math:`1/\Delta t` is that of the Euler scheme whatever the ddt scheme, as in
OpenFOAM's Euler multiphase solvers; with ``backward`` the correction is
therefore not the exact time-step-consistent term of that scheme. The
correction is not applied when the ddt scheme of ``ddt(alpha,rho,U)`` is
``steadyState``. twoPhase applies the same correction to the flux of each
fluid in its cell-centred modes, with the face phase fraction of that fluid
in the weight (``ddtCorr_2p.H``).

Velocity reconstruction
~~~~~~~~~~~~~~~~~~~~~~~

In the modes ``cellCenteredFaceReconstruction`` and ``faceCentered``, the
velocity is reconstructed from the corrected fluxes
(``reconstructU_1p.H``):

.. math::

   \mathbf{U} = w\, \frac{R(\phi_\alpha)}{\alpha} + (1 - w)\, R(\phi)

with :math:`w` = ``porousInterfaceSharpness`` (default 0). With
:math:`w = 0` the interstitial flux is reconstructed: at an interface
between zones of different fluid fraction the velocity change is spread over
the cells on both sides. With :math:`w = 1` the volume flux is
reconstructed and divided by the fluid fraction of the cell, which keeps the
velocity change at the interface, but can produce oscillations across the
flow where the drag changes sharply. One tutorial sets 0.5.

Pressure update and closed domains
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

After the solve (``updatePP_rghRho_1p.H``):

#. :math:`p = \max(p_{rgh} + \rho\, gh,\ p_\mathrm{min})`, with
   :math:`p_\mathrm{min}` = ``pMin`` (required entry of ``PIMPLE``);
#. in a closed domain (no fixed-value boundary of ``p_rgh``), at the last
   corrector or when the correctors stop early, the pressure level is set:

   * fluids whose :math:`\psi` averages below :math:`10^{-8}`
     s\ :sup:`2`/m\ :sup:`2` over the domain (constant density,
     Boussinesq): the pressure equation fixes :math:`p_{rgh}` at
     ``pRefCell`` (or the cell of ``pRefPoint``) to ``pRefValue``, and
     :math:`p` is shifted uniformly so that :math:`p` = ``pRefValue`` in
     that cell, as in buoyantPimpleFoam;
   * compressible fluids: the pressure equation keeps :math:`p_{rgh}` at
     the reference cell at its present value, and :math:`p` is shifted by

     .. math::

        \Delta p = \frac{M_0 - \int \alpha \left( \rho + \psi\,
        (p_{rgh} - p_{rgh}^{\,0}) \right) dV}{\int \alpha \psi \, dV}

     with :math:`M_0` the fluid mass at the start of the run (or the one
     stored in *uniform/initialFluidMass* on a restart) and
     :math:`p_{rgh}^{\,0}` the value before the solve. The log prints the
     relative mass defect. ``pRefValue`` is not used;

   :math:`p` is limited by ``pMin`` again;
#. :math:`\rho \leftarrow \rho + \psi\,(p_{rgh} - p_{rgh}^{\,0} + \Delta p)`
   and :math:`p_{rgh} = p - \rho\, gh`.

``pRefCell``, ``pRefPoint`` and ``pRefValue`` are needed only in a closed
domain or with ``forcePRef true`` (OpenFOAM's ``setRefCell``). Applying the
closed-domain shift at every corrector makes the corrector loop unstable,
hence its place at the last one. Without a ``p`` file in the start time,
:math:`p` is created from ``p_rgh`` with the boundary types of ``p_rgh``,
and the first corrector sets :math:`p_{rgh} = p - \rho\, gh`: the
``p_rgh`` given is taken as :math:`p`.

-------------------------------------------------------------------------------

Energy equation
---------------

The energy equation (``EEqn_1p.H``) is assembled with the convection and
diffusion of :math:`h` (or :math:`e`) implicit, the pressure work, kinetic
energy, gravity work and power density explicit, and the heat exchange with
the structure semi-implicit (see
:ref:`userguide_thermalhydraulics_formulation`). It is relaxed with the
equation relaxation factor of ``h`` (or ``e``), constrained by the
fvOptions, solved with the solver of ``h`` (``hFinal`` at the final outer
iteration), and the solution is relaxed with the field relaxation factor of
``h``, if one is given. The thermophysical model then updates :math:`T`,
:math:`\rho` and the properties, and the structure is updated with the fluid
temperature of before the solve. The log prints the average, minimum and
maximum of :math:`T`.

-------------------------------------------------------------------------------

Entries of *fvSolution*
-----------------------

``PIMPLE`` entries of onePhase:

* required: ``solveFluidMechanics``, ``solveEnergy``, ``pMin``; in a
  closed domain also ``pRefCell`` (or ``pRefPoint``) and ``pRefValue``;
* optional, read by the solver: ``momentumMode``,
  ``porousInterfaceSharpness``, ``forcePRef``, ``minMagU``, ``minKdFS``
  (see :ref:`onePhase <onePhase>` and
  :ref:`thermalHydraulicsModel <thermalHydraulicsModel>`);
* the entries of
  :doc:`customPimpleControl <../../../cppapi/generated/solutionControl/customPimpleControl/customPimpleControl>`:
  ``nOuterCorrectors``, ``minNOuterCorrectors``, ``nCorrectors``,
  ``nNonOrthogonalCorrectors``, ``correctUntilConvergence`` and
  ``residualControl``.

``momentumPredictor``, ``transonic``, ``consistent`` and
``oscillationLimiterFraction`` (twoPhase) are not read by onePhase.

``solvers``: ``p_rgh`` and ``p_rghFinal``; ``h`` (or ``e``) and its
``Final``; the fields of the turbulence model (for instance ``k``,
``epsilon``). There is no solver for ``U``.

``relaxationFactors``: the equation factor of ``U`` relaxes the momentum
matrix before the fluxes are built; the field factor of ``p_rgh`` acts in
the cell-centred modes; the equation and field factors of ``h`` (or ``e``)
act on the energy; field factors ``Kd`` and ``htc`` relax the drag tensor
and the heat-transfer coefficient between outer iterations. In twoPhase
the equation factor of ``U.<fluid>`` relaxes the momentum matrices only
when it is below 1, the field factor of
``p_rgh`` acts in every mode, and the field factors of ``alpha.<fluid>``
and ``phi.<fluid>`` relax the phase fractions and fluxes; a regular
expression such as ``"alpha.*"`` also matches the name with ``Final`` and
acts in the final outer iteration.

-------------------------------------------------------------------------------

Entries of *fvSchemes*
----------------------

With ``default none`` in ``divSchemes``, onePhase needs
``div(alphaRhoPhi,U)``, ``div(alphaRhoPhiNu,U)``, ``div(alphaRhoPhi,he)``
(the literal name ``he``, for ``h`` and ``e``), ``div(alphaRhoPhi,K)``
(unless ``includeKineticEnergy false``) and, with ``e``, ``div(alphaPhi,p)``,
besides the entries of the turbulence model. ``ddt(alpha,rho,U)`` is used in
the cell-centred modes only. The Laplacian, interpolation and
surface-normal-gradient schemes follow the usual OpenFOAM entries.

-------------------------------------------------------------------------------

Convergence
-----------

Within a time step, the outer loop ends after ``nOuterCorrectors``
iterations or when ``residualControl`` of ``PIMPLE`` is met (see
:doc:`customPimpleControl <../../../cppapi/generated/solutionControl/customPimpleControl/customPimpleControl>`).
The fields that can be checked are those solved: ``p_rgh``, ``h`` (or
``e``) and the turbulence fields. With ``correctUntilConvergence true``, the
pressure correctors of an outer iteration stop after a corrector whose first
``p_rgh`` solve needed no iteration of the linear solver.

The residual that onePhase reports to the multi-region loops is described
in :ref:`userguide_thermalhydraulics_solvers`. The continuity error printed
at each corrector ("Instantaneous relative continuity error", 1/s) and at
the final outer iteration ("Cumulative continuity error", kg/m\ :sup:`3`)
measures the convergence of the mass balance.

The time step is set as described in
:ref:`userguide_thermalhydraulics_timeStep`.

-------------------------------------------------------------------------------

Restart
-------

With ``writeRestartFields true`` in *controlDict* (the default), onePhase
writes at each write time the fields that the temperature and velocity do
not give back: the face fluxes ``phi.fluid``, ``alphaPhi`` and
``alphaRhoPhi``, ``alphaRhoMagU``, ``dgdt``, the energy field, the
continuity error ``contErr``, *uniform/cumulativeContErr* and, for closed
compressible domains, *uniform/initialFluidMass*. A run started from such a
time reads them back if the stored energy matches the temperature read (to
the 6th significant digit), and continues the interrupted run exactly when
the fields were written with ``writePrecision 17`` and ``timePrecision 17``
(or in binary format) and ``useStoredDeltaT true`` is set. A changed
temperature or thermophysical model gives a warning and a start as from a
time without these fields. The details are on the page of
:ref:`onePhase <onePhase>`.
