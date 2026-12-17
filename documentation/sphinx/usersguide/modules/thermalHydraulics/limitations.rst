.. _userguide_thermalhydraulics_limitations:

Limitations and known defects
=============================

The first section lists the limits of the single-phase solvers (onePhase
and rhoPimpleFoam) and of their models. The second lists defects of the
code of this version, found by reading it; none of them is exercised by a
tutorial. The pages that document an affected input describe the code as it
is.

-------------------------------------------------------------------------------

Model limits
------------

* No local time stepping: neither onePhase nor rhoPimpleFoam creates the
  field ``rDeltaT``, so that the ddt scheme ``localEuler`` stops the run.
* onePhase has no momentum predictor (``momentumPredictor`` is not read).
* In the mode ``faceCentered`` the time derivative of the face flux is first
  order (implicit Euler) whatever the ddt scheme.
* In the mode ``cellCentered`` the steady state depends on the time step
  where the momentum diagonal varies between neighbouring cells (wall and
  boundary cells): the cell velocity is
  :math:`\mathbf{H}/A` minus the reconstruction of the face pressure fluxes
  weighted by :math:`(\alpha/A)_f`, the form of OpenFOAM's Euler multiphase
  solvers, which leaves a term in :math:`(1/A)_f - 1/A`. In a clear-fluid
  channel at Re 100 the steady pressure drop changes by 0.3 % and the
  velocity by 2 % of the inlet velocity (wall cells near the inlet) between
  time steps of 1 and 0.1 s (verification case ``channelStartUp``). The
  other two modes do not have this term.
* In the cell-centred modes the drag on a face between a zone without drag
  and one with drag gets the weight :math:`(A'+c)/(2(A'+c)+K_d)` instead of
  1/2, with :math:`A'` the convection and viscous diagonal and
  :math:`c = \alpha\rho/\Delta t`: the drag is first order in space there
  and depends on the time step. In a one-dimensional pump loop the flow is
  1.27 % high with ``cellCenteredFaceReconstruction`` (verification case
  ``pumpAndHeatExchanger``).
* An equation relaxation factor of 1 for ``U`` (for instance ``".*" 1``)
  still calls ``fvMatrix::relax``, which makes the momentum matrix
  diagonally dominant: in a cell where the convection diagonal is zero, as
  an inflow cell with a ``zeroGradient`` velocity, this adds a term first
  order in the time step to transients (zero at steady state). For
  transients give no equation relaxation factor for ``U``.
* The time-step-consistent flux correction (ddtCorr) is applied only in
  clear fluid (face fluid fraction of at least 0.99) and not in the mode
  ``faceCentered``: in porous zones, transient results of the cell-centred
  modes depend on the time step. It is not applied on the AMI-type couplings
  (cyclicAMI, discontinuousCyclicAMI), and its coefficient is that of the
  Euler scheme also with ``backward``.
* onePhase does not support mesh motion: the fluxes are not made relative to
  the motion of the mesh, so that a ``meshDeformation`` of a onePhase region
  breaks the mass balance. rhoPimpleFoam moves only under ``FSILoop``.
* The structure has a volume fraction and a hydraulic diameter constant in
  time; it exchanges heat only with the fluid of its cell (no conduction
  between cells); each zone has at most one power model and one passive
  structure.
* The drag and heat-transfer correlations do not check their range of
  validity; the Reynolds number is only limited from below
  (``residualFluidStructureRe``). The directional drag uses the magnitude of
  the velocity and the scalar ``Dh`` in its prefactor.
* Not exercised by any tutorial: the internal energy ``e`` as energy
  variable of onePhase, closed domains with a compressible fluid,
  ``implicitWallHeatFlux``, the boundary condition ``pressureTank``.
* The first time step of a run is not reduced to ``maxCo``: it is the
  smaller of ``deltaT`` and the stored time step.
* Pipe junctions (``discontinuousCyclicAMI``): the faces of the two
  patches must match one to one; a T-junction patch (``connectedPatches`` or
  ``correctFluxAndAreas`` of ``conditionalCyclicAMI``) and a patch with a
  pump (``pumpCoeffs`` of ``pressureJumpAMI``) must have one face; in
  parallel, each cell next to a ``correctFluxAndAreas`` patch must be on the
  same processor as all its neighbours; ``correctFluxAndAreas`` is not
  available in the mode ``faceCentered``, which does not apply its flux
  factor; the jump entries of ``pressureJumpAMI`` (``pumpCoeffs``,
  ``pSource``, ``sourceTable``, ``lossCoeff``, ``pumpVelocityTable``) are
  given on the owner patch only. The run stops at start-up otherwise.
* rhoPimpleFoam: no gravity term (as OpenFOAM's rhoPimpleFoam); the
  cumulative continuity error restarts from zero at each run.

-------------------------------------------------------------------------------

Known defects of the present code
---------------------------------

* Pipe junctions are handled by onePhase only. The two-phase solver does not
  give the two sides of a ``discontinuousCyclicAMI`` junction the same flux
  (see :ref:`Junction patches <userguide_thermalhydraulics_discretizationSolution>`)
  and does not apply the flux factor of ``conditionalCyclicAMI``.
* Boussinesq equation of state in onePhase: :math:`p = p_{rgh} + \rho_0\,
  gh` uses the constant ``rho0`` while the buoyancy flux uses the variable
  density, so that the written ``p`` differs from the hydrostatic pressure
  by :math:`gh\,(\rho - \rho_0)` (for instance 2 kPa for a density change
  of 2 % over a head of 10 m); the flow is not affected
  (``updatePP_rghRho_1p.H:2``).
* rhoPimpleFoam: ``dpdt`` keeps its value of the start time when ``dpdt`` is
  false in *thermophysicalProperties* (non-zero only if the start time holds
  ``p_0``); the energy variable is not checked to be ``h`` or ``e``
  (``rhoPimpleFoam.C``, constructor).
