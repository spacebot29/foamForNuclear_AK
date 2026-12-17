.. _userguide_thermalhydraulics_limitations:

Limitations and known defects
=============================

The first two sections list the limits of the single-phase solvers
(onePhase and rhoPimpleFoam) and of their models, and defects of their code
found by reading it; none of these defects is exercised by a tutorial. The
last two sections do the same for twoPhase and its models; several of its
defects act in the tutorials. The pages that document an affected input
describe the code as it is.

-------------------------------------------------------------------------------

Model limits of the single-phase solvers
----------------------------------------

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

Known defects of the single-phase solvers
-----------------------------------------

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

-------------------------------------------------------------------------------

Model limits of twoPhase
------------------------

* There is no momentum transfer by phase change (the terms are commented
  out in ``UEqns_2p.H``): the momentum carried by the mass that changes
  phase stays with the fluid that loses the mass instead of going to the
  fluid that receives it. The momentum of the mixture is conserved; the
  error in each fluid grows with the slip and acts in every case with phase
  change.
* No lift, wall-lubrication or turbulent-dispersion forces; no momentum
  predictor; no local time stepping, MRF or mesh motion.
* Closed domains (no fixed-value boundary of ``p_rgh``): the pressure
  equation fixes ``p_rgh`` at ``pRefCell`` to ``pRefValue`` at every
  corrector, also for compressible fluids, where it acts as a mass source,
  and there is no correction of the pressure level or of the mass as in
  onePhase. Use a fixed-value ``p_rgh`` boundary.
* With the internal energy ``e`` the pressure work is that of the enthalpy
  form, :math:`-\alpha_k\,\partial p/\partial t`.
* The cell-centred modes have no time-step-consistent flux correction
  (ddtCorr), and their ``HbyA`` lacks the source that matches the
  residual-fraction term of the diagonal, so that the velocity of a fluid
  with :math:`\alpha_k <` ``residualAlpha`` is pulled towards zero. In
  ``cellCentered`` the field ``alphaRhoMagU.<fluid>`` is not updated after
  the velocity, so that a regime map that uses it lags. Use
  ``faceCentered``.
* MULES (``solvers/alpha/solver MULES``): the bounded part of the limited
  flux is computed from the mixture (superficial) flux, so that in porous
  zones a phase-fraction front is transported partly at the superficial
  velocity where the limiter acts; next to walls, symmetry planes and
  outlets the local bounds of the limiter are widened to [0, fluid
  fraction].
* A field relaxation factor given as a regular expression (``"alpha.*"``,
  ``"phi.*"``) also matches the names with ``Final``, so that the phase
  fractions and fluxes are relaxed in the final outer iteration too and do
  not satisfy their equations exactly at the end of the time step. Give
  ``alpha.<fluid>Final 1`` and ``phi.<fluid>Final 1`` explicitly.
* The momentum matrices are not relaxed: the equation factor of
  ``U.<fluid>`` has no effect.
* The face-flux correction of ``discontinuousCyclicAMI`` junctions
  (onePhase) is not applied.
* Not exercised by any tutorial: the cell-centred modes,
  ``partialEliminationMode none`` and ``explicit``,
  ``porousInterfaceSharpness``, closed domains, the internal energy ``e``,
  parallel runs, ``implicitWallHeatFlux``, the continuity-error mode
  ``Sp``, the phase-change modes other than ``conductionLimited``,
  ``forcedConstant``, and the turbulence models ``LaheyKEpsilon`` and
  ``mixtureKEpsilon``.

-------------------------------------------------------------------------------

Known defects of twoPhase and of the two-phase models
-----------------------------------------------------

Solver:

* ``partialEliminationMode implicitWithDmdt`` is accepted but gives no
  coupling between the fluids: each fluid is dragged towards rest by
  :math:`K_d`. Do not use it.
* In a parallel run with ``maxCoTwoPhase`` and ``marginToPhaseChange``, the
  temperature test is made on each processor, so that the processors can
  propose different time steps (``twoPhase.C``, ``maxDeltaT``).
* The Courant number of the relative velocity is divided by the fluid
  fraction although the phase fluxes are already interstitial: in porous
  zones it is :math:`1/\alpha` too large (2 at :math:`\alpha = 0.5`), which
  reduces the time step and increases the number of sub-cycles.
* ``minAlphaSp 0`` with ``implicitUpwind`` is replaced by
  :math:`10^{-69}` and makes almost every negative source implicit, the
  opposite of its meaning with ``MULES``.
* ``oscillationLimiterFraction`` is read and has no effect.
* A cell where the structure fraction is 1, or where both phase fractions
  and their old values are 0, gives a division by zero in the MULES
  solution.
* ``enthalpyStabilizationMode cutoff`` limits the energy of both fluids
  from below to 100 J/kg in every cell: with a sensible enthalpy that is
  zero at the reference temperature of the thermophysical model (298.15 K
  by default), temperatures below about that value cannot be reached. Use
  ``source`` for cold fluids.

Models:

* Two-phase friction multipliers: where the multiplier fluid vanishes, the
  wall friction of both fluids goes to zero (as the square of its
  normalised fraction); there is no switch to the friction of the other
  fluid alone, so that near dryout the wall friction is much lower than
  that of the vapour alone (about 100 times at a liquid fraction of
  :math:`10^{-3}`). ``KottowskiSavatteri``, ``Kaiser74``, ``Kaiser88`` and
  ``ChenKalish`` jump to 1 where the multiplier fluid fills 99.99 % of the
  free volume (from 1.6, 1.6, 0.91 and 5.3); ``Kaiser88`` is below 1 for
  :math:`X > 26.6`.
* If a field relaxation factor acts on the fluid-structure drag
  (``"Kd.*"``) with a multiplier, the drag of the multiplier fluid is
  relaxed towards the two-phase drag of the previous iteration; ``minKdFS``
  limits the drag before the multiplier, not the final drag.
* With the contact partition ``constant 1`` for the liquid and none for the
  vapour (the default ``complementary``, as in the tutorials), the vapour
  receives no wall heat and no wall friction: the vapour model of
  ``multiRegimeBoilingVapourTRACE`` then has no effect after the critical
  heat flux.
* ``CachardLiquid`` and ``CachardVapour`` use the pressure in Pa in place of
  the rod pitch, a rod diameter fixed at 0.01 m and the vapour diameter as
  hydraulic diameter: after the critical heat flux the vapour coefficient
  is below 10\ :sup:`-6` W/(m\ :sup:`2` K) and that of the liquid is the
  radiation term alone (69 instead of about 620 W/(m\ :sup:`2` K) at 7 MPa,
  void 0.3).
* ``lookUpTableCHF``: the bundle factor uses :math:`\exp(-|x_e|^3/2)` and
  no upper limit instead of :math:`\min(1, \ldots\exp(-x_e^{1/3}/2))`, so
  that the critical heat flux is 15 to 38 % high for :math:`P/D` = 1.33;
  the cost grows with the square of the number of cells.
* Multi-regime boiling: with the liquid hotter than the wall above the
  onset of boiling the nucleate-boiling flux is the cube root of a negative
  number (NaN); ``multiRegimeBoilingTRACE`` and ``multiRegimeBoiling`` set
  any negative wall-to-liquid temperature difference to -10\ :sup:`-3` K
  there; the film-condensation blend between void fractions 0.8 and 0.9 has
  a weight of -8 to -7; ``multiRegimeBoiling`` with
  ``heatFluxSuperposition false`` computes the wall boiling with the
  coefficient of the previous cell. The wall boiling of the TRACE models
  is divided by :math:`|L|`, so that fluid 1 must be the liquid.
  ``multiRegimeBoilingVapourTRACE`` stops the run at start-up unless the
  liquid is fluid 1.
* A ``byRegime`` fluid-structure heat transfer with multi-regime boiling
  sub-models keeps the wall mass transfer of the last sub-model evaluated,
  not the regime-weighted one.
* ``Shah`` takes the wall superheat from the fluid temperature, so that it
  boils below saturation; its critical pressure (35 MPa) differs from the
  measured one of sodium (25.64 MPa); the interpolation of its constants
  adds up to 6 % to :math:`C p_r^m` between reduced pressures
  5\ :math:`\times`\ 10\ :sup:`-4` and 1.5\ :math:`\times`\ 10\ :sup:`-3`,
  that is up to 20 % to the coefficient in the default wall-temperature
  form (6 % with ``useExplicitHeatFlux``).
* ``SchillerNaumann`` has no factor of the dispersed-phase fraction, so that
  its drag is larger than the usual form by the inverse of the normalised
  dispersed fraction (10 times at 10 % void). ``Bestion`` limits the
  profile-slip factor from above at 0.05 where TRACE limits it from below,
  so that its drag is at least 20 times lower than that of
  ``BestionTRACE``.
* ``GroeneveldStewart`` uses the local saturation temperature above 9 MPa
  (16-21 K low between 12 and 18 MPa) and has no subcooling term.
* ``Chen`` (suppression factor) uses a mixture Reynolds number instead of
  :math:`Re_l F^{1.25}`; ``annular`` interfacial area drops by half at
  ``cutoffAlpha``; ``LaheyKEpsilon`` and ``mixtureKEpsilon`` recover the drag
  coefficient of the sphere from :math:`K_d` with a formula that does not
  give it with the convention of twoPhase.
* ``heatTransferModels/"<fluid1>.<fluid2>"``: the coefficient of fluid 2 is
  built only when that of fluid 1 is given; a fluid-2 entry alone is
  ignored, a fluid-1 entry alone stops the run.
* ``heatDriven`` with ``mode mixedDriven`` ignores ``drivingPhase`` and
  always uses fluid 2 as the driving fluid. ``forcedConstant`` gives no mass
  transfer after the first outer iteration.
* Phase change: in cells with :math:`|\dot{m}| \le 10^{-2}`
  kg/(m\ :sup:`3` s) the latent heat of the wall boiling is not taken from
  the liquid; the energy source coefficients are divided by the energy of
  each fluid and become unbounded where it is zero (sensible enthalpy at
  the reference temperature); the mass removed by
  ``massTransferSafetyFactor`` is not reported.
* ``NoKazimi`` interfacial heat transfer divides by
  :math:`\tilde{\alpha}(1-\tilde{\alpha})` of the fluid of its side, so that
  the run stops with a floating point exception in any cell where that
  fluid fills the free volume (single-phase cells, which every case has at
  the start); it also uses :math:`c_p` in place of the Prandtl number.
* Do not set a field relaxation factor for ``Kd.<fluid1>.<fluid2>`` without
  a fluid-fluid drag model: the previous iteration of the field is then not
  stored before its relaxation.
