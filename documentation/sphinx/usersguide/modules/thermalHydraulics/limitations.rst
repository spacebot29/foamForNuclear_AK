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
  structure. The limits and defects of the power models, which onePhase and
  twoPhase share, are listed on their page
  (:ref:`userguide_thermalhydraulics_powerModels_limitations`).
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

* twoPhase gives the liquid power (``cellPowerDensityLiquid``) only to the
  liquid phases, each with the share of its phase fraction in the fluid: the
  share of a gas phase is not given to any fluid.
* ``nuclearFuelFMU`` (built with ``--fmi``): the class ``NuclearFuelFMU`` of
  the Python API is commented out, and the Python tutorial
  ``fmuCases/3D_CoreNuclearFuel`` that uses it gives ``initPowerDensity``,
  which now stops the run; ``latticeMap`` reads the rows of ``lattice`` along
  x; the factor that rescales the two inputs to the power of the neutronics
  is reset to 1, not limited, when it falls outside 1/1.5 to 1.5. With one
  input (heat flux or stored power), the interpolation error of the input
  goes into the other: with the Gaussian interpolation and cells between the
  sampling points, the power given to the fluid differs from that of the
  pins at the steady state (0.02 % in the test case with the recommended
  epsilon); kriging and the polyharmonic spline reproduce a constant. The difference grows with epsilon above the recommended value
  (with three pins, +20 % at 7 times and -52 % at 22 times it), and a
  warning is printed above 10 times it. Each sampling line sends the power
  of the cells it crosses, not that of the zone, so that with one input and
  a power that varies in x-y the difference also goes into the stored
  power. Kriging with the gaussian variogram reproduces the sampling values
  only to about 3e-4 and depends on the decomposition. A surface temperature
  outside 0 to 10000 K is set to 10 or 10000 K with a warning; the run does
  not stop. At a restart, the values received used in the first time step
  are those of the exchange before the written time (one exchange earlier
  than in the continuous run), and an FMU restarts from its own state. The
  relaxation is applied once per time step, which is once per exchange only
  when the function object of the FMUs is executed every time step. With
  ``axialPowerInterpolationMethod step`` the average sent drops the last
  sample (5.6 % below the trapezoidal average for a linear profile over 10
  points). A pin on a face between cells takes the cell on its +x, +y, +z
  side, not an average of the cells around it.
* Pipe junctions are handled by onePhase only: the two-phase solver, which
  does not give the two sides of a ``discontinuousCyclicAMI`` junction the
  same flux (see :ref:`Junction patches
  <userguide_thermalhydraulics_discretizationSolution>`) nor apply the flux
  factor of ``conditionalCyclicAMI``, stops at start-up on a mesh with such
  patches.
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

* No lift, wall-lubrication or turbulent-dispersion forces; no momentum
  predictor; no local time stepping, MRF or mesh motion.
* Closed domains with a compressible fluid: no correction keeps the fluid
  mass, and the liquid loses volume as the vapour expands. In a closed
  column of 1 m with an incompressible liquid and a vapour fraction of 0.3
  in its lower half (vapour as a perfect gas, verification case
  ``closedColumnTwoPhase``), the fluid mass is 1.2e-3 lower after 0.5 s and
  1.3e-3 lower after 2 s. A uniform pressure correction of the mass, as in
  onePhase, is not applied: with an incompressible liquid it turns the
  volume errors of the liquid into pressure changes of the vapour (in that
  column the pressure rose to 4.1e7 Pa within 0.5 s).
* The time-step-consistent flux correction (ddtCorr) of the cell-centred
  modes is applied to each fluid only where its face phase fraction is at
  least 0.99 (clear fluid where that fluid is nearly alone): elsewhere,
  transient results of these modes depend on the time step. It is not
  applied on the AMI-type couplings, and its coefficient is that of the
  Euler scheme also with ``backward``. In ``cellCentered`` the field
  ``alphaRhoMagU.<fluid>`` is not updated after the velocity, so that a
  regime map that uses it lags. Use ``faceCentered``.
* MULES (``solvers/alpha/solver MULES``): the bounded part of the limited
  flux is computed from the mixture (superficial) flux, so that in porous
  zones a phase-fraction front is transported partly at the superficial
  velocity where the limiter acts. The effect is small: a void front
  advected without slip through 0.6 m (120 cells) of a channel with a
  structure fraction of 0.5 arrives within 0.8 of a cell of its exact
  position, as in clear fluid (0.6 of a cell), with the limiter active
  (``linear`` scheme), and within half a cell with ``vanLeer``. Next to
  walls, symmetry planes and outlets the local bounds of the limiter are
  widened to [0, fluid fraction].
* A field relaxation factor given as a regular expression (``"alpha.*"``,
  ``"phi.*"``) also matches the names with ``Final``, so that the phase
  fractions and fluxes are relaxed in the final outer iteration too and do
  not satisfy their equations exactly at the end of the time step. Give
  ``alpha.<fluid>Final 1`` and ``phi.<fluid>Final 1`` explicitly.
* The face-flux correction of ``discontinuousCyclicAMI`` junctions
  (onePhase) is not applied.
* Not exercised by any tutorial (the tests of
  :ref:`userguide_thermalhydraulics_verification` run the cell-centred
  modes, ``partialEliminationMode none`` and ``explicit``,
  ``porousInterfaceSharpness``, closed domains, the internal energy ``e``,
  parallel runs and the continuity-error mode ``Sp``):
  ``implicitWallHeatFlux``, the phase-change modes other than
  ``conductionLimited``, ``forcedConstant``, and the turbulence models
  ``LaheyKEpsilon`` and ``mixtureKEpsilon``.

-------------------------------------------------------------------------------

Known defects of twoPhase and of the two-phase models
-----------------------------------------------------

Solver:

* Boiling with flow reversal at full power: the tutorial ``2D_KNS37-L22``
  (sodium boiling in a 37-pin bundle) runs to its end time of 18 s, since
  its heaters go off at its trip at 12.475 s. With the heaters kept on, as
  they were before the power-off correction of ``heatedPin``, the axial
  liquid flow reverses in most of the boiling region (up to 300 of 406
  cells), the liquid temperature exceeds 1400 K from 14 s, some 250 K above
  saturation, and the run stops with a floating point exception at 16.3 s
  (in the Nusselt term of the nucleate boiling). A maximum two-phase Courant
  number of 0.4 or 0.3 and 20 outer iterations do not avoid the stop.
  Earlier versions finished that run because they gave the reverse flow the
  friction of Re = 10 (about 65 times too high with ``Rehme``), which
  damped the reversals.
* ``minAlphaSp 0`` with ``implicitUpwind`` is replaced by
  :math:`10^{-69}` and makes almost every negative source implicit, the
  opposite of its meaning with ``MULES``.
* ``oscillationLimiterFraction`` is read and has no effect.
* A cell where the structure fraction is 1, or where both phase fractions
  and their old values are 0, gives a division by zero in the MULES
  solution.
* ``enthalpyStabilizationMode cutoff`` limits the energy of both fluids
  from below to ``enthalpyCutoff`` (default 100 J/kg) in every cell: with a
  sensible enthalpy that is zero at the reference temperature of the
  thermophysical model (298.15 K by default), temperatures below about that
  value cannot be reached with the default. For cold fluids give a lower
  ``enthalpyCutoff`` (for water at 280 K, about -80 kJ/kg) or use
  ``source``.

Models:

* Two-phase friction multipliers: ``KottowskiSavatteri``, ``Kaiser74``,
  ``Kaiser88`` and ``ChenKalish`` clamp :math:`X` to [0.07, 30], so that
  below :math:`X` = 0.07 (sodium near 1 bar: quality above about 0.25)
  :math:`\phi^2` stays at its value there (509 for ``KottowskiSavatteri``)
  and the two-phase friction falls below that of the vapour alone until
  ``dryoutModel`` takes over; they jump to 1 where the multiplier fluid
  fills 99.99 % of the free volume (from 1.6, 1.6, 0.91 and 5.3);
  ``Kaiser88`` is below 1 for :math:`X > 26.6`.
* If a field relaxation factor acts on the fluid-structure drag
  (``"Kd.*"``) with a multiplier, the drag of the multiplier fluid is
  relaxed towards the two-phase drag of the previous iteration; ``minKdFS``
  limits the drag before the multiplier, not the final drag.
* With the contact partition ``constant 1`` for the liquid and none for the
  vapour (the default ``complementary``, as in the tutorials), the vapour
  receives no wall heat and no wall friction: the vapour model of
  ``multiRegimeBoilingVapourTRACE`` then has no effect after the critical
  heat flux.
* ``CachardLiquid`` and ``CachardVapour`` (inverted annular film boiling)
  are used at every void fraction after the critical heat flux (TRACE uses
  them up to 0.6 and interpolates to dispersed flow film boiling up to
  0.9). Where the vapour fraction is zero the film thickness is zero and
  the phase term vanishes, so that the liquid receives the radiation term
  alone and the wall produces no vapour: in ``1D_CHF/imposedPower`` at
  90 s, cells with subcooled liquid and no vapour have a wall at 2670 K and
  a coefficient of about 1130 W/(m\ :sup:`2` K), while TRACE's coefficient
  grows without bound as the film vanishes.
* ``lookUpTableCHF`` computes a field over the whole mesh for each cell
  evaluated, so that its cost grows with the square of the number of cells.
* Multi-regime boiling: above the onset of boiling,
  ``multiRegimeBoilingTRACE`` and ``multiRegimeBoiling`` set any negative
  wall-to-liquid temperature difference to -10\ :sup:`-3` K; the
  film-condensation blend between void fractions 0.8 and 0.9 has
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
  boils below saturation; its critical pressure of sodium (35 MPa, the
  estimate of 350 :math:`\pm` 70 bar in Kottowski and Savatteri, 1984,
  Table 1) differs from the measured one (25.64 MPa); which value Shah used
  to fit his constants has not been checked; the interpolation of its constants
  adds up to 6 % to :math:`C p_r^m` between reduced pressures
  5\ :math:`\times`\ 10\ :sup:`-4` and 1.5\ :math:`\times`\ 10\ :sup:`-3`,
  that is up to 20 % to the coefficient in the default wall-temperature
  form (6 % with ``useExplicitHeatFlux``).
* ``Bestion`` limits the profile-slip factor from above by
  ``maxProfileSlip`` (default 20), which TRACE does not limit (it grows
  without bound as the relative velocity vanishes).
* ``GroeneveldStewart`` has no subcooling term (TRACE eq. 6-129, 6-130), so
  that the minimum film-boiling temperature does not rise with the liquid
  subcooling.
* ``Chen`` (suppression factor) uses a mixture Reynolds number instead of
  :math:`Re_l F^{1.25}`; ``annular`` interfacial area drops by half at
  ``cutoffAlpha``; ``LaheyKEpsilon`` and ``mixtureKEpsilon`` recover the drag
  coefficient of the sphere from :math:`K_d` with a formula that does not
  give it with the convention of twoPhase.
* ``heatDriven`` with ``mode mixedDriven`` ignores ``drivingPhase`` and
  always uses fluid 2 as the driving fluid. ``forcedConstant`` gives no mass
  transfer after the first outer iteration.
* Phase change: in cells with :math:`|\dot{m}| \le 10^{-2}`
  kg/(m\ :sup:`3` s) the latent heat of the wall boiling is not taken from
  the liquid; the energy source coefficients are divided by the energy of
  each fluid and become unbounded where it is zero (sensible enthalpy at
  the reference temperature); the mass removed by
  ``massTransferSafetyFactor`` is not reported.
* Onset of boiling: in the first boiling cell the vapour fraction comes from
  the mass transfer of the previous pressure solution, while the energy
  equation adds :math:`\dot{m} h_v(T_i)` with the current one. Where
  :math:`|\dot{m}| > 10^{-2}` kg/(m\ :sup:`3` s) the interfacial
  coefficients are set to zero, so that with no vapour and no structure heat
  to the vapour the vapour energy equation has no diagonal; in the
  verification channel without relaxation the run stops with a floating
  point exception in the solution of ``h.vapour`` or with a negative vapour
  temperature within 0.33 s. A relaxation factor of ``dmdt`` (0.01 there)
  and ``massTransferSafetyFactor`` get past it. With the inputs of the PSBT
  tutorials a cell can also stay in a second state after its onset: in run
  1.2422 of the validation case ``PSBT_testSeries1`` the outlet cell, the
  first to boil, keeps an evaporation rate of about 4100 kg/(m\ :sup:`3` s),
  36 times that of the cell upstream, with subcooled liquid, to the end of
  the run; whether it does depends on the start of the run (it does with
  this version, and did not before the correction of the first time step
  of ``fixedPower``).
* ``enthalpyStabilizationMode cutoff``: the energy of a vanishing fluid is
  reset to its value at :math:`T_i` after the solution, and the structure
  then exchanges heat with the reset temperature, so that the heat given by
  the structure to that fluid is lost (10.5 % of the power in the
  verification channel with a vapour threshold of :math:`10^{-2}`).
