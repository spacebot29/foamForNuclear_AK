.. _userguide_thermalhydraulics_verification:

Verification
============

This page lists the tests of the thermal-hydraulics (onePhase,
rhoPimpleFoam and twoPhase) that come with the code: the verification cases, which compare the solver with
references computed from the inputs of the runs, the validation cases, which
compare it with measurements, and the unit tests. What has no test is listed
at the end.

-------------------------------------------------------------------------------

Verification cases
------------------

The cases are in
``tutorials/verificationAndValidation/verification/thermalHydraulics``. Each
case builds a small case, runs GeN-Foam, and compares the results with
references computed by its ``check.py`` from the inputs of the runs. The
scripts use the Python standard library only. Run them with

.. code-block:: bash

   cd tutorials/verificationAndValidation
   ./Allrun verification/thermalHydraulics                # every case
   ./Allrun verification/thermalHydraulics/correlations   # one case
   ./Allclean

Each case writes ``log.Allrun`` with its table of checks; ``summary.txt``
lists the cases, and the exit status of ``Allrun`` is the number of failed
cases. ``tutorials/Alltest`` does not run them. The tolerances were set
before the runs, except those of ``cellCentered`` in
``porousChannelPressureDrop``, those of the cell-centred modes in
``channelStartUp``, and those of ``interfacialHeatTransfer``,
``phaseChange0D`` and ``boilingChannelEnergyBalance``, fixed from a first
measurement (see their sections). In ``channelStartUp`` the values of
``cellCentered``, whose steady state depends on the time step, are printed
and not checked (see :ref:`userguide_thermalhydraulics_limitations`).

.. list-table::
   :widths: 18 37 45
   :header-rows: 1

   * - Case
     - Reference
     - Result
   * - ``correlations``
     - the eight drag correlations and the two single-phase heat-transfer
       correlations evaluated from their published formulas; the
       definitions of :math:`Re`, :math:`\mathbf{K}_d` and :math:`H` of
       :ref:`userguide_thermalhydraulics_formulation`, isotropic and
       directional
     - :math:`Re`, :math:`\mathbf{K}_d` and :math:`H` equal to the
       references in every cell within :math:`3.2 \times 10^{-14}`
       (isotropic runs) and :math:`7.1 \times 10^{-12}` (directional runs),
       tolerance :math:`10^{-10}`; 60 checks, 7 s on one core
   * - ``porousChannelPressureDrop``
     - pressure drop of a uniform porous channel from the drag law,
       :math:`\Delta p = f(Re)\,(L/D_h)\,\rho U^2/2` with the interstitial
       velocity; :math:`f = 64/Re` at :math:`Re` = 100 and Blasius at
       :math:`Re = 2 \times 10^4`, 10 and 40 cells, the three momentum
       modes
     - ``faceCentered`` and ``cellCenteredFaceReconstruction``: pressure
       drop, pressure gradient and cell velocities within
       :math:`1.3 \times 10^{-10}`, tolerance :math:`10^{-9}`;
       ``cellCentered``: within :math:`1.7 \times 10^{-6}` (pressure drop)
       and :math:`1.1 \times 10^{-4}` (velocity of the end cells), an effect
       of the viscous term; 60 checks, 21 s
   * - ``heatedChannelEnergyBalance``
     - outlet temperature from the global energy balance,
       :math:`T_\mathrm{out} = T_\mathrm{in} + P/(\dot{m}\,c_p)`, and
       structure temperature from its balance,
       :math:`T_s - T = \alpha_s q'''/(a H)`, with a ``fixedPower``
       structure; the three momentum modes
     - temperature rise within :math:`3.0 \times 10^{-14}`
       (:math:`7.0 \times 10^{-12}` in ``cellCentered``),
       :math:`T_s - T`, heat flux and :math:`H` within
       :math:`4.3 \times 10^{-14}` in every cell, tolerance
       :math:`10^{-10}`; 21 checks, 2 s
   * - ``closedBox``
     - closed porous box heated by two walls: fluid mass equal to the
       initial one (compressible fluid), :math:`p` = ``pRefValue`` in
       ``pRefCell`` (incompressible fluids)
     - mass within :math:`2.8 \times 10^{-10}` (tolerance
       :math:`10^{-6}`), and within :math:`1.1 \times 10^{-15}` of a
       stored mass lowered by 1 % (tolerance :math:`10^{-10}`); :math:`p`
       in ``pRefCell`` equal to ``pRefValue`` to round-off; 12 checks, 4 s
   * - ``structureHeatUp``
     - temperature of a ``fixedPower`` structure heated with a fluid at a
       fixed temperature: the implicit-Euler solution of the lumped
       model, :math:`T_s^n = T_{ss} + (T_s^0 - T_{ss})(1 + \Delta t/\tau)^{-n}`,
       and the exact solution; heat-up without heat transfer, with one and
       three outer iterations; a power density that follows a
       ``powerTimeProfile`` table, in a run straight through and in a run
       restarted during the profile: the implicit-Euler recursion with
       :math:`q'''_n = q'''_0 P(t_n)/P(0)`
     - within :math:`2.3 \times 10^{-15}` of the implicit-Euler solution
       (relative to the rise, tolerance :math:`10^{-12}`); observed order
       0.971 and 0.985 against the exact solution; with the profile, equal
       to the recursion (difference 0) with the power density within
       :math:`7.1 \times 10^{-16}` of :math:`q'''_0 P(t)/P(0)`, and the
       restarted run identical to the run straight through; 42 checks, 7 s
   * - ``fixedTemperatureRestart``
     - surface temperature of a ``fixedTemperature`` structure that follows
       a ``temperatureTimeProfile`` ramp, in a run straight through, in a
       run restarted during the ramp, and with a profile value before the
       start time
     - equal to the profile at every written time in the three runs
       (difference 0, tolerance :math:`10^{-12}` relative); 6 checks, 5 s
   * - ``fuelPin``
     - ``nuclearFuelPin`` heated with a fluid at a fixed temperature: the
       energy balance of each time step with the stored energy computed
       from the exact ring areas of the radial nodes; the steady
       temperatures against the analytic solution, on two radial meshes,
       for solid and hollow fuel, and against the closed-form solution of
       the discrete equations; the gap conductance given as a table of the
       fuel power density
     - balance within :math:`3.2 \times 10^{-14}` of the energy produced
       in a step (tolerance :math:`10^{-10}`); outer cladding temperature,
       gap and fuel drops of the solid fuel exact to round-off; cladding
       drop within :math:`1.4 \times 10^{-4}` of the analytic drop,
       observed order 2.00; hollow fuel: nodes within
       :math:`1.0 \times 10^{-14}` of the discrete solution, largest error
       against the analytic profile 0.109 and 0.0272 K, observed order
       1.996; gap drop with the conductance of the table within
       :math:`2.4 \times 10^{-16}`; 17 checks, 8 s
   * - ``heatedPinSteady``
     - steady state of a ``heatedPin`` (solid pin, uniform power density)
       heated with a fluid at a fixed temperature: the analytic profile
       :math:`T(r) = T_f + q''' R/(2H) + q'''(R^2 - r^2)/(4k)` on 6 and 11
       radial nodes, the written average temperature against its closed
       form and against the area average of the analytic profile, the heat
       given to the fluid against the power of the pins
     - nodes within :math:`1.4 \times 10^{-14}` of the analytic profile
       (relative to :math:`T(0) - T_f`, tolerance :math:`10^{-10}`; the
       finite volumes are exact at the nodes in this case), surface
       temperature within :math:`1.1 \times 10^{-12}` K; ``Tav.heatedPin``
       within :math:`1.7 \times 10^{-14}` of its closed form, 1.6 and 0.4 K
       below the area average, observed order 2.000; heat to the fluid
       within :math:`1.6 \times 10^{-14}` of the power; 15 checks, 2 s
   * - ``lumpedStructure``
     - ``lumpedNuclearStructure`` (``kappaMatrix`` 0) heated with a fluid at
       a fixed temperature: one node against the implicit-Euler solution of
       the lumped model and the exact solution; steady temperatures of one
       and three nodes against the closed form of the conductances in
       series; energy balance of each time step with three nodes; the power
       printed by the model
     - within :math:`4.0 \times 10^{-15}` of the implicit-Euler solution
       (relative to the rise, tolerance :math:`10^{-12}`); observed order
       0.971 and 0.985 against the exact solution; steady temperatures
       within :math:`1.2 \times 10^{-13}` K of the closed form (tolerance
       :math:`10^{-10}` K); balance within :math:`1.6 \times 10^{-14}` of
       the energy produced in a step (tolerance :math:`10^{-10}`); printed
       power within :math:`2.6 \times 10^{-16}`; 44 checks, 11 s
   * - ``pebbleSteady``
     - ``nuclearSteadyStatePebble`` heated with a fluid at a fixed
       temperature, two zones (pebble and particle geometries of
       ``3D_gFHR`` and ``3D_HTR-10``) and four volume fractions: the
       written pebble and particle temperatures, effective conductivity,
       densities and heat flux against the closed forms of steady
       spherical conduction computed from the inputs; the Maxwell-Eucken
       conductivity with one particle per pebble and with
       :math:`k_p = k_g`; the volumetric area seen by a fluid that heats up
     - temperatures within :math:`3.5 \times 10^{-13}` K in every cell
       (tolerance :math:`10^{-9}` K); :math:`k_{eff}`, heat flux,
       :math:`a\,q'' = f q` and densities within
       :math:`1.5 \times 10^{-15}` (tolerance :math:`10^{-12}`);
       :math:`k_{eff}/k_g - 1` equal to :math:`3\beta\phi` within
       :math:`1.2 \times 10^{-5}` of it at
       :math:`\phi = 2.4 \times 10^{-5}`, and 0 at :math:`k_p = k_g`;
       :math:`a = 3\alpha/r_s` from the fluid energy within
       :math:`6.5 \times 10^{-13}`; 31 checks, 5 s
   * - ``channelStartUp``
     - start-up of a clear-fluid channel: the steady state must not depend
       on the time step (runs with 0.1 and 1 s), and the transient
       pressure drop must converge as the time step falls; the three
       momentum modes
     - ``faceCentered``: steady states equal within
       :math:`7.5 \times 10^{-9}`; ``cellCenteredFaceReconstruction``:
       within :math:`1.7 \times 10^{-4}` (pressure drop) and
       :math:`6.5 \times 10^{-4}` (velocity); ``cellCentered``: differ
       by :math:`3.1 \times 10^{-3}` and :math:`2.0 \times 10^{-2}`
       (printed, not checked); 12 checks, 27 s
   * - ``pumpAndHeatExchanger``
     - one-dimensional loop: velocity from the balance of the pump
       momentum source and the drag, pressure rise of the pump zone
       :math:`S L_p`, heat removed by a ``fixedTemperature`` cooler equal to
       the power of a ``fixedPower`` heater; two channels coupled by a
       heat exchanger: heat taken from the primary equal to that given to
       the secondary, temperatures from the discrete energy equations
     - velocity within :math:`1.9 \times 10^{-12}`, pressure rise, cooler
       heat and heat-exchanger balances within :math:`10^{-12}`, cell
       temperatures within :math:`6.8 \times 10^{-15}` of the inlet
       difference (tolerance :math:`10^{-10}`); 22 checks, 3 s
   * - ``powerOffCriterion``
     - ``fieldValueThreshold`` on the fluid temperature with a delay: the
       power of a ``fixedPower`` structure goes off when the delay has
       elapsed with the criterion met without interruption, stays off,
       and keeps its state across restarts; ``timeThreshold`` switches
       off a ``heatedPin``
     - power off at 1.11 s as expected (not at the first crossing),
       structure temperature equal to the expected sequence at the 40
       written times, the same power-off after a restart within the delay
       and none after a restart with the power off; ``heatedPin`` off at
       0.51 s, 550 K from then on; 23 checks, 3 s
   * - ``rhoPimpleChannel``
     - laminar plane channel with the region solver ``rhoPimpleFoam``:
       gradient of the written pressure against the discrete Poiseuille
       solution :math:`G_N = 12\mu U/(h^2 + 2\Delta y^2)`, momentum
       balance :math:`G h = 2\tau_w` with :math:`\tau_w` from the written
       velocity, velocity profile; 10 and 20 cells across
     - within :math:`2.0 \times 10^{-11}` (tolerance :math:`10^{-8}`);
       observed order 1.979 against the Poiseuille gradient, as the
       closed form gives; 7 checks, 2 s
   * - ``twoTankOscillation``
     - two ``pressureTank`` patches joined by a horizontal pipe (U-tube
       oscillation): the discrete scheme of onePhase with one outer
       iteration, the period
       :math:`T_0 = 2\pi\big/\sqrt{|\mathbf{g}| A_p (1/A_1 + 1/A_2)/L}`,
       the decay rate and period of the damped oscillator with a linear
       drag, the total liquid mass, the static pressure at the openings and
       a restart
     - level difference within :math:`1.0 \times 10^{-10}` of the scheme
       (tolerance :math:`10^{-7}`); period :math:`1.228 \times 10^{-4}`
       and :math:`3.067 \times 10^{-5}` below :math:`T_0` with
       :math:`\Delta t` = 0.02 and 0.01 s, as the scheme gives, observed
       order 2.001; with the drag, decay rate :math:`1.6 \times 10^{-3}`
       below :math:`\gamma` and period :math:`7.7 \times 10^{-4}` above
       :math:`T_d`, as the scheme gives; mass to
       :math:`3.5 \times 10^{-15}`; restart identical to the uninterrupted
       run; 17 checks, 4 s
   * - ``pipeJunction``
     - two porous pipes (fluid fractions 0.8 and 0.4, hydraulic diameters
       0.1 and 0.01 m) joined by a ``discontinuousCyclicAMI`` pair, with
       ``conditionalCyclicAMI`` and ``pressureJumpAMI``: the same mass flow
       on both sides, the interstitial velocity :math:`j/\alpha` of each
       pipe, the pressure gradient of each pipe from the drag law, the
       pressure difference across the junction from the two half-cells and
       the jump; the three momentum modes
     - mass flows of the two sides equal to :math:`10^{-12}` (tolerance
       :math:`10^{-12}`); the other quantities within
       :math:`6.6 \times 10^{-11}` (``cellCenteredFaceReconstruction``,
       ``faceCentered``) and :math:`1.9 \times 10^{-7}` (``cellCentered``)
       of the references (tolerance :math:`10^{-6}`); 21 checks, 3 s
   * - ``voidFrontAdvection`` (twoPhase)
     - vapour entering a 1-D channel full of liquid, without slip, clear in
       its first 0.2 m and porous (structure fraction 0.5) after: the front
       at :math:`x = t` in the clear part and
       :math:`x = 0.2 + 2\,(t - 0.2)` m in the porous part; the vapour
       volume equal to the volume that entered; MULES in the porous channel
       and in a clear control, implicit upwind in the porous channel
     - front within 0.64 of a cell (MULES, porous), 0.21 (MULES, clear)
       and 0.23 (implicit upwind) at every written time, tolerance one
       cell, set after the runs for the limitations page; vapour volume
       within :math:`7.4 \times 10^{-8}` (tolerance :math:`10^{-6}`) while
       no vapour has left; 28 checks, 6 s
   * - ``closedColumnTwoPhase`` (twoPhase)
     - closed vertical column, vapour fraction 0.3 in the lower half
       rising through a liquid of constant density: :math:`p` =
       ``pRefValue`` in ``pRefCell`` and the vapour volume kept
       (incompressible vapour); with a perfect-gas vapour, a physical
       pressure and the vapour rising, and the fluid mass
     - :math:`p` in ``pRefCell`` equal to ``pRefValue`` to round-off; vapour
       volume within :math:`6.3 \times 10^{-7}` (tolerance
       :math:`10^{-6}`, :math:`10^{-8}` before the first run); compressible
       run: mean :math:`p` within 2.8 % of its initial value, vapour
       centroid up by 2.8 cm, fluid mass 1.3e-3 lower after 2 s (a known
       loss, see the section); 17 checks, 3 s
   * - ``interfacialHeatTransfer`` (twoPhase)
     - two fluids at rest exchanging heat through constant :math:`a_i H_k`,
       no phase change: the map of one outer iteration,
       :math:`T_k^{n+1} = (C_k T_k^n/\Delta t + a_i H_k T_i^n)/(C_k/\Delta t + a_i H_k)`;
       with converged outer iterations :math:`C_l T_l + C_v T_v` constant
       and :math:`T_v - T_l` by implicit Euler; the exact solution
     - within :math:`1.1 \times 10^{-14}` of the map (relative to
       :math:`|T_{v,0} - T_{l,0}|`, tolerance :math:`10^{-12}`); energy kept
       within :math:`1.0 \times 10^{-13}` of the energy exchanged to
       equilibrium (tolerance :math:`10^{-10}`); observed orders 0.986 and
       0.993; 13 checks, 5 s
   * - ``phaseChange0D`` (twoPhase)
     - evaporation of a superheated liquid in a closed volume,
       ``heatDriven`` ``conductionLimited`` with constant :math:`T_s`,
       :math:`L`, :math:`a_i` and :math:`H_k`: the map of a converged time
       step, the conservation of energy with ``adjust true``, the energy lost
       with ``adjust false``, the closed form; fluids swapped, enthalpy
       reference shifted, mass transfer rate through
       :math:`10^{-2}` kg/(m\ :sup:`3` s)
     - :math:`T_l - T_s` and :math:`\alpha_l` within
       :math:`2.3 \times 10^{-14}` of the map, energy within
       :math:`3.2 \times 10^{-14}` of the initial superheat (tolerance
       :math:`10^{-12}`); without the adjustment the energy falls by 4.65 %
       of the superheat, equal to :math:`\sum \dot{m} c_l (T_l - T_s)\Delta t`
       within :math:`1.3 \times 10^{-13}`; observed orders 0.995 and 0.997;
       70 checks, 13 s
   * - ``boilingChannelEnergyBalance`` (twoPhase)
     - steady boiling channel with a ``fixedPower`` structure and constant
       models: enthalpy carried out minus enthalpy brought in (sensible plus
       formation) equal to the power, vapour outflow equal to the integral of
       :math:`\dot{m}`, mass flows, :math:`\dot{m}` in each cell against
       ``heatDriven`` ``conductionLimited`` with the adjusted latent heat,
       structure balance; the energy error of ``adjust false``; liquid alone
       at the inlet, and the settings of the PSBT tutorials
     - energy within :math:`8.9 \times 10^{-13}\,P`, mass, vapour,
       :math:`\dot{m}` and structure within :math:`2.6 \times 10^{-13}`
       (tolerance :math:`10^{-10}`); ``adjust false``:
       :math:`-8.5 \times 10^{-3}\,P`, as the formula gives; liquid alone at
       the inlet: energy within :math:`3.6 \times 10^{-13}\,P` with
       condensation blocked in the cells without vapour; cutoff:
       :math:`0.105\,P` lost (see the section); 35 checks, 24 s
   * - ``twoPhaseCorrelations`` (twoPhase)
     - the interfacial drag, area and heat-transfer models, the phase
       change with the TRACE, Browning-Potter and Fink-Leibowitz
       properties, the Gorenflo and Shah wall coefficients and the seven
       friction multipliers (nine runs: LockhartMartinelli and LottesFlinn
       with both dryout models), evaluated on
       prescribed fields from their published forms, or from the forms of
       the class descriptors where the code departs from them on purpose
     - every written coefficient equal to its reference in every cell
       within :math:`1.6 \times 10^{-15}` (tolerance :math:`10^{-10}`);
       Browning-Potter fit within 0.605 K of the Fink-Leibowitz vapour
       pressure between 900 and 1400 K; 220 checks, 10 s

-------------------------------------------------------------------------------

Fluid-structure correlations
----------------------------

``verification/thermalHydraulics/correlations`` runs onePhase on a channel
of 1 m along :math:`x` with ten cells, empty sides (one-dimensional). Each
cell is a cell zone (``r0`` to ``r9``) with its own ``Dh`` and
``volumeFraction`` (0 to 0.6), so that with the inlet velocity of 2 m/s
the Reynolds number of the definition goes through 4, 100, 300, 1000, 2000,
3000, 4500, :math:`1.2 \times 10^4`, :math:`6 \times 10^4` and
:math:`2 \times 10^5`. The fluid has constant properties
(:math:`\rho` = 850 kg/m\ :sup:`3`, :math:`\mu` = 8.5 mPa s,
:math:`c_p` = 1500 J/(kg K), :math:`Pr` = 6). The flow is solved to a
steady state with ``faceCentered`` momentum, 10 time steps of
:math:`10^4` s and linear solvers to round-off; the energy equation is not
solved, so that the fluid stays at 600 K. Zones ``r5`` to ``r9`` have a
``fixedTemperature`` power model at 700 K, for the temperature-ratio factor
of ``NusseltReynoldsPrandtlPower``.

``check.py`` reads the written fields ``U``, ``Re``, ``Kd``, ``htc``, ``T``
and ``alpha.structure``, the fluid properties, the ``Dh`` of each zone and
the model inputs, and computes in each cell

.. math::

   Re = \max\left(\frac{|\mathbf{U}|\,D_h}{\nu}, Re_\mathrm{min}\right),
   \qquad
   \mathbf{K}_d = \frac{(1-\alpha_s)\,\rho\,|\mathbf{U}|}{2 D_h}\,f(Re)\,
   \mathbf{I},
   \qquad
   H = \frac{\kappa}{D_h}\,Nu(Re, Pr)

with :math:`Re_\mathrm{min}` = ``residualFluidStructureRe`` = 10 (zone
``r0`` is below it), :math:`\kappa = c_p \mu / Pr`, :math:`f` the Darcy
friction factor and :math:`Nu` the Nusselt number of the published
correlation, written in ``check.py`` from the references below (not from
the C++ classes). For ``NusseltAndWall``,
:math:`H = h\,h_\mathrm{add}/(h + h_\mathrm{add})`. Each of the eight runs
uses one drag correlation and one heat-transfer model:

.. list-table::
   :widths: 30 34 36
   :header-rows: 1

   * - Drag model: published form
     - Heat-transfer model
     - Largest relative difference over the cells: Re, Kd, H
   * - ``Churchill``: Churchill, Chem. Eng. 84(24) (1977) 91, relative
       roughness :math:`10^{-3}`
     - Dittus-Boelter, :math:`0.023\,Re^{0.8} Pr^{0.4}`
     - :math:`2.9, 2.3, 2.3 \times 10^{-14}`
   * - ``Colebrook``: run with Filonenko's smooth-tube factor
       :math:`(1.82 \log_{10} Re - 1.64)^{-2}`
     - Skupinski et al. (1965), :math:`4.82 + 0.0185\,Pe^{0.827}`
       (``expRe`` = ``expPr``: Peclet form)
     - :math:`2.6, 2.1, 2.1 \times 10^{-14}`
   * - ``ReynoldsPower``: run with Drew, Koo and McAdams (1932), Darcy
       :math:`0.0056 + 0.5\,Re^{-0.32}`
     - laminar tube flow, uniform heat flux, :math:`Nu = 48/11`
       (``coeff 0``)
     - :math:`3.2, 2.5 \times 10^{-14}`, :math:`2.8 \times 10^{-16}`
   * - ``Engel``: Engel, Markley and Bishop, Nucl. Sci. Eng. 69 (1979)
       290, with the corrigenda of 74 (1980) 226 and 82 (1982) 367:
       :math:`99/Re`, :math:`0.48\,Re^{-0.25}`, transition 400 to 5000
     - Dittus-Boelter times :math:`(T_w/T)^{-0.5}` (``expTc``), applied
       only in the zones with a power model
     - :math:`2.5, 1.9, 2.0 \times 10^{-14}`
   * - ``modifiedEngel``: Bubelis and Schikorr, FZKA 7446 (2008):
       :math:`110/Re`, :math:`0.37\,Re^{-0.25}`
     - ``NusseltAndWall``: Dittus-Boelter, :math:`h_\mathrm{add}` = 5000
       W/(m\ :sup:`2` K)
     - :math:`3.1, 1.8, 1.5 \times 10^{-14}`
   * - ``Rehme``: Rehme, Nucl. Technol. 17 (1973) 15, as given by
       Bubelis and Schikorr (2008, 2016); bundle of ``2D_FFTF``
     - ``NusseltAndWall``: Lyon (1951), :math:`7 + 0.025\,Pe^{0.8}`,
       :math:`h_\mathrm{add} = 2 \times 10^4` W/(m\ :sup:`2` K)
     - :math:`2.3, 1.9, 1.5 \times 10^{-14}`
   * - ``NoKazimi``: Wilson and Kazimi, MIT-EL 80-010 (1980); No and
       Kazimi, MIT-EL 83-003 (1983); transition 400 to 2600, ``pinPitch``
       given
     - ``NusseltAndWall``: laminar, uniform wall temperature,
       :math:`Nu` = 3.657, :math:`h_\mathrm{add}` = 1000 W/(m\ :sup:`2` K)
     - :math:`1.4, 1.1 \times 10^{-14}`, :math:`2.7 \times 10^{-16}`
   * - ``BaxiDalleDonne``: Bubelis and Schikorr, KIT Scientific Working
       Papers 46 (2016) eq. 15-17, without the factor
       :math:`T_w/T_b`; ``pinPitch`` by default
       :math:`D + 1.0444 D_w`
     - Seban and Shimazaki (1951), :math:`5 + 0.025\,Pe^{0.8}`
     - :math:`3.1, 2.3, 2.4 \times 10^{-14}`

For ``Engel``, ``modifiedEngel``, ``NoKazimi`` and ``BaxiDalleDonne``,
``check.py`` also checks that at least one cell lies in each of the
laminar, transition and turbulent ranges (3, 2 to 4 and 3 to 5 cells). The
velocity changes by less than :math:`6.7 \times 10^{-14}` (relative) over
the last five time steps.

Two more runs test the directional drag on the same channel: the local
frame of every zone is rotated by 30 degrees about :math:`z`
(``localX`` = (cos 30, sin 30, 0), ``localZ`` = (0 0 1)),
``localDhAnisotropy`` is (0.5 3 2), and the zone dictionary gives
``Engel`` on ``localX``, ``ReynoldsPower`` (:math:`0.96\,Re^{-0.145}`) on
``localY`` and ``Churchill`` on ``localZ``. ``Kd`` is relaxed with the
factor 0.7 in every outer iteration (``"Kd.*"``; a factor for ``Kd`` alone
does not act on the final outer iteration, which uses ``KdFinal``), over
20 time steps of 3 outer iterations. The flow is along :math:`+x` in one
run, so that the velocity along ``localY`` is negative, and along
:math:`-x` in the other, so that the velocity along ``localX`` is negative.
``check.py`` computes in each cell, with :math:`\mathbf{R}` the matrix of
the local axes as columns and :math:`a_k` the components of
``localDhAnisotropy``,

.. math::

   \mathbf{U}_l = \mathbf{R}^T \mathbf{U}, \quad
   Re_k = \max\left(\frac{|U_{l,k}|\,a_k D_h}{\nu}, Re_\mathrm{min}\right),
   \quad
   \mathbf{K}_d = \frac{(1-\alpha_s)\,\rho\,|\mathbf{U}|}{2 D_h}\,
   \mathbf{R}\,\mathrm{diag}\big(f_x(Re_x), f_y(Re_y), f_z(Re_z)\big)\,
   \mathbf{R}^T

and compares the nine components of the written ``Kd`` after 10 and 20
time steps: the largest difference is :math:`7.8 \times 10^{-15}` of the
largest component with the flow along :math:`+x` and
:math:`5.5 \times 10^{-12}` along :math:`-x`. In the second run the cells
of low drag are at :math:`4.9 \times 10^{7}` Pa instead of
:math:`10^5` Pa, and the velocity changes by about :math:`10^{-11}` from one
time step to the next, against :math:`10^{-14}` in the other runs (round-off
of the pressure solution). The written ``Re`` keeps the isotropic
definition. After the first time step
``Kd`` still differs from its definition by 1.9 % and 2.5 % (the
relaxation acts). Three other definitions differ from the written ``Kd`` by
more than :math:`10^{-3}`, so that the check tells them apart: the signed
velocity component in :math:`Re_k` (6.2 % and 99 %), :math:`a_k D_h` also
in the factor before :math:`f` (100 %), and no ``localDhAnisotropy``
(13 % and 12 %). The directional Reynolds numbers are not written (field
``lRe``), so they are tested through ``Kd``.

-------------------------------------------------------------------------------

Pressure drop of a porous channel
---------------------------------

``verification/thermalHydraulics/porousChannelPressureDrop`` runs onePhase
on a channel of 1 m along :math:`x` with empty sides, one cell zone with a
structure volume fraction :math:`\alpha_s` = 0.6 and :math:`D_h` = 5 mm,
``ReynoldsPower`` drag and constant fluid properties (:math:`\rho` = 1000
kg/m\ :sup:`3`, :math:`\mu` = 1 mPa s, ``rhoConst``). The velocity is fixed
on the inlet, with ``fixedFluxExtrapolatedPressure`` on ``p_rgh`` (see
:ref:`userguide_thermalhydraulics_discretizationSolution`), and the pressure
on the outlet; flow and pressure only, 20 time steps of :math:`10^4` s to
the steady state. In a steady flow with uniform :math:`\alpha = 1 -
\alpha_s` and constant properties, continuity gives a uniform interstitial
velocity :math:`U = U_s/\alpha`, with :math:`U_s` the superficial velocity;
convection and viscous stress vanish, and the momentum equation of
:ref:`userguide_thermalhydraulics_formulation` reduces to
:math:`K_d U = -\alpha\, dp/dx`, with
:math:`K_d = \alpha \rho U f(Re)/(2 D_h)`:

.. math::

   \frac{\Delta p}{L} = G = \frac{f(Re)}{D_h}\,\frac{\rho U^2}{2},
   \qquad Re = \frac{\rho U D_h}{\mu}

The runs use :math:`f = 64/Re` at :math:`U_s` = 0.008 m/s (:math:`Re` =
100, :math:`G` = 25.6 Pa/m) and :math:`f = 0.316\,Re^{-0.25}` at
:math:`U_s` = 1.6 m/s (:math:`Re = 2 \times 10^4`, :math:`G` = 42.5 kPa/m),
each with 10 and 40 cells and the three momentum modes. ``check.py``
compares the pressure drop between the inlet and outlet patches, the
gradient between the first and the last cell centres, and the velocity of
every cell with the analytical solution.

With :math:`U` and :math:`K_d` uniform, the face flux of the pressure
equation reduces to :math:`K_d U = -\alpha\,(p_N - p_P)/\Delta x` on every
face, the inlet and outlet faces included. ``faceCentered`` and
``cellCenteredFaceReconstruction`` reproduce the analytical solution to
round-off: largest difference :math:`1.3 \times 10^{-10}` in the laminar
runs (25.6 Pa on :math:`10^5` Pa) and :math:`9.4 \times 10^{-14}` in the
turbulent runs, tolerance :math:`10^{-9}`. In ``cellCentered`` the cell
velocity is :math:`\mathbf{H}/A` plus the reconstruction of the face
pressure fluxes, and the viscous term gives the end cells a diagonal
coefficient :math:`A` different from that of the other cells by
:math:`\delta A = \alpha\rho\nu/\Delta x^2` (fixed velocity on the inlet,
``zeroGradient`` on the outlet). The velocity of the end cells then differs
from :math:`U` by about :math:`(K_d/A)(\delta A/A)/2`: measured
:math:`1.4 \times 10^{-5}` and :math:`1.1 \times 10^{-4}` in the laminar
runs (10 and 40 cells), :math:`8.3 \times 10^{-8}` and
:math:`1.2 \times 10^{-7}` in the turbulent runs; the pressure drop changes
by :math:`2.2 \times 10^{-7}`, :math:`1.7 \times 10^{-6}`,
:math:`3.1 \times 10^{-8}` and :math:`4.4 \times 10^{-8}`. The tolerances
of ``cellCentered`` are :math:`10^{-9} + (K_d/A)(\delta A/A)` for the
velocity and :math:`10^{-9} + (\delta A/A)(\Delta x/L)` for the pressure
drop and gradient, from 4 to 55 times the differences; they were set after
the first runs had shown the effect.

The runs of the two cell-centred modes are repeated with
``fixedFluxPressure`` on the inlet. There ``constrainHbyA`` sets
:math:`\mathbf{H}/A` on the patch to the inlet velocity, the pressure
gradient on the inlet is zero and :math:`p` on the inlet patch is that of
the first cell, so that the pressure drop of the inlet half cell is lost. In
``cellCenteredFaceReconstruction`` the pressure drop is
:math:`G\,(L - \Delta x/2)` within :math:`6.3 \times 10^{-11}` (5 % and
1.25 % below :math:`G L` at 10 and 40 cells), with the gradient and the
velocities equal to the analytical ones. In ``cellCentered`` the inlet face
also brings no pressure flux to the reconstruction: the velocity of the
first cell is low by 42 % and 28 % in the laminar runs and by 8.2 % and
2.5 % in the turbulent runs, close to :math:`K_d/(2A)` (43 %, 31 %, 10 %
and 3.1 %), and the pressure drop is low by 4.3 %, 0.77 %, 1.7 % and
0.13 %.

-------------------------------------------------------------------------------

Energy balance of a heated channel
----------------------------------

``verification/thermalHydraulics/heatedChannelEnergyBalance`` runs onePhase
with the energy equation on a channel of 1 m along :math:`x`, 20 cells,
empty sides, with three zones: entry (0 to 0.25 m), heater (0.25 to 0.75 m)
and exit, all with :math:`\alpha_s` = 0.6 and :math:`D_h` = 5 mm. The heater
has a ``fixedPower`` structure with :math:`q'''` = :math:`10^8`
W/m\ :sup:`3` of structure and :math:`a` = 400 m\ :sup:`2`/m\ :sup:`3`. The
fluid has constant properties (:math:`\rho` = 1000 kg/m\ :sup:`3`,
:math:`c_p` = 4000 J/(kg K), :math:`\mu` = 1 mPa s, :math:`Pr` = 7,
``rhoConst``, ``hConst``) and enters at 1 m/s (interstitial) and 500 K;
the heat transfer follows Dittus-Boelter; 20 time steps of :math:`10^4` s,
the three momentum modes. At the steady state the balance of the
``fixedPower`` structure gives, in each heater cell,

.. math::

   T_s - T = \frac{\alpha_s\,q'''}{a H}, \qquad a\,q_w = \alpha_s\,q'''

with :math:`q_w` the field ``heatFlux.structure`` and :math:`T_s` the field
``T.fixedPower``. Integrating the energy equation over the channel, with no
heat through the sides, none by conduction through the outlet
(``zeroGradient``) and none through the inlet (the heat conducted back from
the heater falls by the cell Peclet number, :math:`3.5 \times 10^5`, in each
cell of the entry), gives

.. math::

   \dot{m}\,c_p\,(T_\mathrm{out} - T_\mathrm{in}) = P
   = \sum_\mathrm{heater} \alpha_s\,q'''\,V

with :math:`\dot{m} = \rho \alpha U_\mathrm{in} A` = 4 kg/s,
:math:`P = 3 \times 10^5` W, :math:`T_\mathrm{out} - T_\mathrm{in}` =
18.75 K and :math:`T_s - T` = 28.78 K. ``check.py`` also compares
:math:`H` with Dittus-Boelter evaluated from the written velocity, the
mass flow through the outlet with :math:`\dot{m}`, the power printed by
``fixedPower`` with :math:`P`, and the conductive heat flux through the
inlet face with :math:`P`. The temperature rise is within
:math:`3.0 \times 10^{-14}` of the balance in ``faceCentered`` and
``cellCenteredFaceReconstruction`` and within :math:`7.0 \times 10^{-12}`
in ``cellCentered``, where the velocity of the end cells differs from the
inlet velocity by :math:`5 \times 10^{-7}` (see above) and the kinetic
energy carried out by about :math:`10^{-11}` of :math:`P`. :math:`T_s - T`,
:math:`a\,q_w` and :math:`H` are within :math:`4.3 \times 10^{-14}` in
every heater cell; tolerance :math:`10^{-10}`.

-------------------------------------------------------------------------------

Closed box: fluid mass and pressure level
-----------------------------------------

``verification/thermalHydraulics/closedBox`` runs onePhase in a square box
of 0.1 m, 10 x 10 cells, two-dimensional, walls only, one porous zone
(:math:`\alpha_s` = 0.6, :math:`f = 64/Re`), gravity -9.81 m/s\ :sup:`2`
along :math:`y`, fluid at rest at 350 K and :math:`10^5` Pa, walls at 450 K
and 330 K, the others adiabatic, ``cellCentered``, 30 time steps of 0.1 s
with 20 outer iterations. In a closed domain onePhase corrects the pressure
at the last pressure corrector of each outer iteration
(``updatePP_rghRho_1p.H``): with a compressible fluid, :math:`p` and
:math:`\rho` change uniformly by :math:`(M_0 - M)/\int \alpha\psi\,dV`, with
:math:`M_0` the initial fluid mass :math:`\int \alpha\rho\,dV`; with an
incompressible fluid, :math:`p` changes uniformly so that it equals
``pRefValue`` in ``pRefCell``.

* Air as a perfect gas: the fluid mass from the written fields,
  :math:`\sum \alpha\,p/(RT)\,V`, equals :math:`M_0` within
  :math:`2.8 \times 10^{-10}` at 1, 2 and 3 s (tolerance :math:`10^{-6}`),
  while the mean pressure rises by 3.5 %. The energy solve follows the
  pressure correction in each outer iteration and changes :math:`\rho` at
  fixed :math:`p`, so that the mass at the end of a time step differs from
  :math:`M_0` by the change of the last energy solve, which falls with the
  number of outer iterations: with 3 outer iterations instead of 20 it is
  :math:`10^{-4}` to :math:`2.5 \times 10^{-5}` in this box.
* The same run continued from 3 s with the energy equation off and the
  stored fluid mass (``uniform/initialFluidMass``, read by a continued run)
  lowered by 1 %: the mass equals the new value within
  :math:`1.1 \times 10^{-15}` at 4 s (tolerance :math:`10^{-10}`), with the
  mean pressure 1.0 % lower. Before the correction listed in
  :ref:`userguide_thermalhydraulics_changes`, the shift was 0.4 of the one
  needed (:math:`\int \psi\,dV` in the denominator) and was not added to
  :math:`\rho`: without the energy equation, :math:`p` fell by 0.4 % at
  every outer iteration while :math:`\rho` kept the mass of the start.
* A liquid of constant density and one with :math:`\psi` below
  :math:`2.9 \times 10^{-9}` s\ :sup:`2`/m\ :sup:`2` (``perfectFluid``,
  under the threshold of :math:`10^{-8}`, so that the incompressible branch
  is taken): :math:`p` in ``pRefCell`` (centre at :math:`y` = 0.095 m)
  equals ``pRefValue`` to round-off (tolerance :math:`10^{-6}` Pa), while
  ``p_rgh`` there is 931.95 Pa above it; before the correction listed in
  :ref:`userguide_thermalhydraulics_changes`, :math:`p` in ``pRefCell`` was
  932 Pa below ``pRefValue``. With the constant density the
  fluid stays at rest and :math:`p` is hydrostatic within
  :math:`4 \times 10^{-10}` Pa.

-------------------------------------------------------------------------------

Heat-up of a structure
----------------------

``verification/thermalHydraulics/structureHeatUp`` runs onePhase on a
channel of 1 m along :math:`x`, four cells, walls at both ends, empty sides,
with one zone of structure volume fraction :math:`\alpha_s` = 0.6 and a
``fixedPower`` structure: :math:`q'''` = :math:`4 \times 10^8`
W/m\ :sup:`3` of structure, :math:`a` = 400 m\ :sup:`2`/m\ :sup:`3`,
:math:`\rho c_p` = :math:`4 \times 10^6` J/(m\ :sup:`3` K), initial
temperature 500 K, and the heat-transfer model ``constant`` with
:math:`H` = 6000 W/(m\ :sup:`2` K). The flow is not solved
(``solveFluidMechanics false``, fluid at rest); the energy equation is
solved, and an fvOptions constraint (``scalarFixedValueConstraint`` on
``h``) holds the fluid at :math:`T_f` = 500 K. ``fixedPower`` updates the
structure temperature after each energy solve by one implicit-Euler step of

.. math::

   \alpha_s \rho c_p \frac{dT_s}{dt} = \alpha_s q''' - a H (T_s - T^*)

with :math:`T^*` the fluid temperature before the energy solve, here
:math:`T_f` in every outer iteration, so that every cell is the same lumped
model, with :math:`\tau = \alpha_s \rho c_p/(a H)` = 1 s and
:math:`T_{ss} = T_f + \alpha_s q'''/(a H)` = 600 K. After :math:`n` time
steps :math:`\Delta t`,

.. math::

   T_s^n = T_{ss} + (T_s^0 - T_{ss})\left(1 + \frac{\Delta t}{\tau}\right)^{-n}

Three runs to 2 s with :math:`\Delta t` = 0.1, 0.05 and 0.025 s give
:math:`T_s` within :math:`2.3 \times 10^{-15}` of this solution at 0.5,
1, 1.5 and 2 s (relative to :math:`T_{ss} - T_s^0`, tolerance
:math:`10^{-12}`). Against the exact solution
:math:`T_{ss} + (T_s^0 - T_{ss})\,e^{-t/\tau}` the error at :math:`t = \tau`
is :math:`-1.766`, :math:`-0.901` and :math:`-0.455` K, observed orders
0.971 and 0.985 (tolerance 0.05 on the order 1). ``check.py`` also compares
the written heat flux ``heatFlux.structure`` with :math:`H (T_s - T_f)`
(within :math:`2.6 \times 10^{-15}`), the fluid temperature with
:math:`T_f` and the power printed by ``fixedPower`` with
:math:`\alpha_s q''' V`. A fourth run without heat transfer
(:math:`H` = 0, fluid not constrained) gives
:math:`T_s = T_s^0 + q''' t/(\rho c_p)`, 100 K/s, exactly, while the
fluid temperature changes by less than :math:`10^{-12}` K. A fifth run, the
same with three outer iterations per time step, gives the same rise, since
the structure is updated from the temperature of the start of the step in
every outer iteration.

Two more runs test the time profile of the power density: a
``powerTimeProfile`` of type ``table``, interpolated linearly, with the
factors :math:`P` = 2 at 0 and 0.5 s, 4 at 1 s, 3 at 1.25 s and 1 at 2 s;
:math:`\Delta t` = 0.1 s, to 2 s, written at every step. At each time step
``fixedPower`` sets

.. math::

   q'''(t) = q'''(t - \Delta t)\,\frac{P(t)}{P(t - \Delta t)}

from the power density of the start of the step, so that
:math:`q'''_n = q'''_0 P(t_n)/P(0)`, with :math:`q'''_0` the input
``powerDensity``: :math:`4 \times 10^8` W/m\ :sup:`3` to 0.5 s,
:math:`8 \times 10^8` W/m\ :sup:`3` at 1 s and :math:`2 \times 10^8`
W/m\ :sup:`3` at 2 s. :math:`P(0)` is 2, so that the check tells this
scaling from :math:`q''' = q'''_0 P(t)`, which gives twice the power.
``check.py`` computes the implicit-Euler recursion

.. math::

   T_s^n = \frac{a H T_f + \alpha_s q'''_n + (C/\Delta t)\,T_s^{n-1}}
   {C/\Delta t + a H}, \qquad C = \alpha_s \rho c_p

(553.97 K at 0.7 s, 594.79 K at 2 s). The run straight through
(``run/profile``) gives :math:`T_s` equal to it at the 20 written times
(difference 0, tolerance :math:`10^{-12}` of :math:`T_{ss} - T_s^0`),
``powerDensity.fixedPower`` within :math:`7.1 \times 10^{-16}` of
:math:`q'''_n`, and the power printed at 2 s,
:math:`\alpha_s q''' V = 1.2 \times 10^6` W, within
:math:`1.9 \times 10^{-16}`. The second run (``run/profileRestart``) stops
at 0.7 s, during the rise of the profile, and restarts from its written
time: its first time step ends at 0.8 s, and :math:`T_s` and the power
density at the 13 written times from 0.8 to 2 s are identical to those of
the run straight through (tolerance :math:`10^{-12}` relative; the fields
are written with 17 digits) and equal to the recursion. At the restart the
model reads :math:`q'''` from ``powerDensity.fixedPower`` of the start
time; restarted from a time folder without that field (tried once, not part
of the case), it starts again from the input ``powerDensity`` and ends at
572.17 K instead of 594.79 K. All 42 checks pass.

-------------------------------------------------------------------------------

Restart of a fixedTemperature structure
---------------------------------------

``verification/thermalHydraulics/fixedTemperatureRestart`` runs the channel
of ``heatedChannelEnergyBalance`` with a ``fixedTemperature`` structure in
the zone ``heater``: ``T`` 600 K and a ``temperatureTimeProfile``
table that rises linearly from 600 K at 0 s to 700 K at 10 s, with time
steps of 1 s and a write at every step. The model advances the surface
temperature at each time step by

.. math::

   T(t) = T(t - \Delta t)\,\frac{P(t)}{P(t - \Delta t)}

with :math:`P` the profile, so that :math:`T(t) = P(t)` when :math:`T(0) =
P(0)`. One run goes straight to 10 s; the second stops at 5 s and
restarts from its written time; the third goes straight to 10 s with a
profile that also has 500 K at -1 s. In the three, ``T.fixedTemperature``
in the cells of the zone equals :math:`P(t)` at every written time from 1
to 10 s (difference 0, tolerance :math:`10^{-12}` relative). Earlier
versions applied the ratio once more at the construction of the model: to
the temperature read at the restart, so that the restarted run ended at
710.94 K, and, in the third run, by :math:`P(0)/P(-1\,\mathrm{s})` = 1.2,
so that the temperature was 732 K at 1 s instead of 610 K.

-------------------------------------------------------------------------------

Fuel pin
--------

``verification/thermalHydraulics/fuelPin`` runs the channel of
``structureHeatUp`` (fluid at rest, held at :math:`T_f` = 500 K, :math:`H`
= 6000 W/(m\ :sup:`2` K)) with a :ref:`nuclearFuelPin <nuclearFuelPin>`
structure: solid fuel of radius :math:`r_{fo}` = 4.5 mm, gap to
:math:`r_{ci}` = 4.65 mm, cladding to :math:`r_{co}` = 5.25 mm,
:math:`q'''` = :math:`3 \times 10^8` W/m\ :sup:`3` of fuel, constant
conductivities :math:`k_f` = 2 and :math:`k_c` = 20.2 W/(m K), gap
conductance :math:`h_g` = 5000 W/(m\ :sup:`2` K), initial temperature
500 K. ``nuclearFuelPin`` advances the temperature of its radial nodes (on
the surfaces of the fuel and of the cladding and equally spaced between
them) by one implicit-Euler step of the radial heat equation in finite
volumes after each energy solve: each node holds the ring between the
midpoints to its neighbours, with the heat capacity
:math:`(\rho c_p) A_i` and, in the fuel, the power :math:`q''' A_i` per
unit length. With 16 fuel and 4 cladding nodes the spacings are 0.3 and
0.2 mm, so that the rings of the fuel and of the cladding differ.

* ``run/transient`` (time step 0.1 s, to 2 s, written at every step): at
  each step, the energy stored in the pin, :math:`\sum_i (\rho c_p)_i A_i
  (T_i^n - T_i^{n-1})` with the node temperatures written in
  ``Trad.nuclearFuelPin`` and the ring areas :math:`A_i` computed by
  ``check.py`` from the radii, equals :math:`\Delta t\,(q''' \pi r_{fo}^2
  - 2\pi r_{co} H (T_{co}^n - T_f))` within :math:`3.2 \times 10^{-14}` of
  the energy produced in a step (tolerance :math:`10^{-10}`). The balance
  holds only if the code uses these areas.
* ``run/steady`` (time step 2 s, to 600 s, about 55 time constants of the
  slowest radial mode) and ``run/steadyFine`` (31 and 7 nodes, half the
  spacings): :math:`T_{co} = T_f + q'/(2\pi r_{co} H)` to
  :math:`4 \times 10^{-12}` K, the gap drop :math:`q'/(2\pi r_{fo} h_g)`
  and the fuel drop :math:`q''' r_{fo}^2/(4 k_f)` to round-off, which the
  finite volumes give exactly for solid fuel. The cladding drop
  :math:`q' \ln(r_{co}/r_{ci})/(2\pi k_c)` is approximated to second
  order: within :math:`-1.368 \times 10^{-4}` and
  :math:`-3.421 \times 10^{-5}` of the analytic drop, observed order
  2.00, and equal to the discrete drop
  :math:`q' \sum_j \Delta r_c/(2\pi k_c (r_j + \Delta r_c/2))` to
  round-off.
* ``run/hollow`` (16 and 4 nodes, fuel spacing 0.2 mm) and
  ``run/hollowFine`` (31 and 7 nodes): hollow fuel with inner radius
  :math:`r_{fi}` = 1.5 mm and no heat through the inner surface, the
  innermost node holding the half ring from :math:`r_{fi}`;
  ``cellPowerDensity`` is lowered so that the fuel keeps
  :math:`q''' = 3 \times 10^8` W/m\ :sup:`3` (:math:`2.9999995 \times 10^8`
  after ``foamDictionary`` has written the value with 6 digits; ``check.py``
  uses the inputs of each run); time step 2 s, to 600 s, largest change of
  a node between 450 and 600 s :math:`2.3 \times 10^{-13}` K. At the
  steady state the face at :math:`r_{i+1/2} = r_{fi} + (i + 1/2)\Delta r_f`
  carries the power of the rings inside it, so that the discrete equations
  give in closed form

  .. math::

     T_i - T_{i+1} = \frac{q''' (r_{i+1/2}^2 - r_{fi}^2)\,\Delta r_f}
     {2 k_f\, r_{i+1/2}}

  in the fuel, with the gap and cladding drops and :math:`T_{co}` as
  above. Every node equals this closed form within
  :math:`1.0 \times 10^{-14}` of :math:`T_{fi} - T_f` (711.7 K; tolerance
  :math:`10^{-10}`). The analytic solution

  .. math::

     T(r) = T_{fo} + \frac{q'''}{4 k_f}\left(r_{fo}^2 - r^2
     - 2 r_{fi}^2 \ln\frac{r_{fo}}{r}\right)

  differs from the closed form by the midpoint rule applied to the integral
  of :math:`r_{fi}^2/r`, a second-order error: the largest nodal error, at
  the inner fuel node, is 0.10851 K with 16 and 4 nodes and 0.02720 K with
  31 and 7, observed order 1.9962, as the closed form gives (tolerance 0.05
  on the order 2). The fuel drop is 489.720 K, against 489.609 K for the
  analytic solution, with 16 nodes.
* ``run/gapTable``: ``run/steady`` with the gap conductance given as the
  table ``gapHPowerDensity table ((0 1000) (2e8 3000) (4e8 8000));``
  instead of ``gapH``. The model evaluates the table by linear
  interpolation at the fuel power density (W/m\ :sup:`3` of fuel: the
  power per unit cell volume times ``fractionOfPowerFromNeutronics`` over
  :math:`\alpha (r_{fo}^2 - r_{fi}^2)/r_{co}^2`), which gives 5500
  W/(m\ :sup:`2` K) at :math:`3 \times 10^8` W/m\ :sup:`3`, against 2322
  W/(m\ :sup:`2` K) at the power per unit cell volume. The gap drop equals
  :math:`q'/(2\pi r_{fo} h_g)` with the value of the table, 122.727 K,
  within :math:`2.4 \times 10^{-16}` (relative tolerance
  :math:`10^{-10}`), and every node equals the closed form above within
  :math:`6.1 \times 10^{-15}` of the drop.

All 17 checks pass. Before the correction of the cladding ring areas listed
in :ref:`userguide_thermalhydraulics_changes`, the energy balance of a step
is off by 3.3 % of the energy produced in it; the steady temperatures do
not change.

-------------------------------------------------------------------------------

Steady heated pin
-----------------

``verification/thermalHydraulics/heatedPinSteady`` runs the channel of
``structureHeatUp`` (fluid at rest, held at :math:`T_f` = 500 K, :math:`H`
= 6000 W/(m\ :sup:`2` K)) with a :ref:`heatedPin <heatedPin>` structure:
solid pins of radius :math:`R` = 4 mm in a volume fraction
:math:`\alpha` = 0.6, uniform power density :math:`q'''` =
:math:`2 \times 10^8` W/m\ :sup:`3` of pin, constant conductivity
:math:`k` = 10 W/(m K), :math:`\rho c_p` = :math:`4 \times 10^6`
J/(m\ :sup:`3` K), initial temperature 500 K. ``heatedPin`` advances the
temperature of :math:`N` radial nodes (on the axis, on the surface and
equally spaced between them) by one implicit-Euler step of the radial heat
equation in finite volumes after each energy solve, with the same rings as
the fuel of ``nuclearFuelPin``, the heat :math:`2\pi R H (T_{N-1} - T^*)`
per unit length through the surface, and the heated area
:math:`a = 2\alpha/R` per unit cell volume. Two runs, with 6 nodes
(spacing 0.8 mm) and 11 nodes (0.4 mm), time step 2 s, to 200 s; the
largest change of a node between 150 and 200 s is
:math:`1.2 \times 10^{-13}` K.

At the steady state the face at :math:`r_{i+1/2}` carries
:math:`q''' \pi r_{i+1/2}^2`, so that
:math:`T_i - T_{i+1} = q''' r_{i+1/2} \Delta r/(2k)`, whose sum from node
:math:`i` to the surface is :math:`q''' (R^2 - r_i^2)/(4k)`, and the
surface node gives the power to the fluid. The finite volumes give the
analytic profile

.. math::

   T(r) = T_f + \frac{q''' R}{2H} + \frac{q''' (R^2 - r^2)}{4k}

exactly at the nodes, whatever their number: the nodes are within
:math:`4.7 \times 10^{-15}` (6 nodes) and :math:`1.4 \times 10^{-14}`
(11 nodes) of it, relative to :math:`T(0) - T_f` = 146.7 K (tolerance
:math:`10^{-10}`). The surface temperature, written as ``To.heatedPin`` and
passed to the fluid as ``T.activeStructure`` (written by a
``writeObjects`` function object), is within :math:`1.1 \times 10^{-12}` K
of 566.67 K. The heated area passed to the fluid,
``volumetricArea.activeStructure``, is :math:`2\alpha/R` = 300
m\ :sup:`2`/m\ :sup:`3`, and the heat given to the fluid, the sum over the
cells of :math:`a` ``heatFlux.structure`` :math:`V`, equals the power of
the pins :math:`\alpha q''' V = 1.2 \times 10^6` W within
:math:`1.6 \times 10^{-14}` (tolerance :math:`10^{-10}`).

The average temperature ``Tav.heatedPin`` is the trapezoidal rule in
:math:`r` of :math:`\int T r\,dr / \int r\,dr` over the nodes (weights
:math:`r_j \Delta r`, halved at the two ends), not the average over the
ring areas of the finite volumes. With the nodes on the analytic profile it
is

.. math::

   T_\mathrm{av} = T(R) + \frac{q''' R^2}{8k} - \frac{q''' \Delta r^2}{8k}

which the runs give within :math:`1.7 \times 10^{-14}` (relative to
:math:`T_\mathrm{av} - T_f`, tolerance :math:`10^{-10}`): 1.6 K and
0.4 K below the area average of the analytic profile, 606.67 K, observed
order 2.000 (tolerance 0.05). The average over the ring areas of the same
nodes would be 0.8 and 0.2 K below it. All 15 checks pass.

-------------------------------------------------------------------------------

Lumped structure
----------------

``verification/thermalHydraulics/lumpedStructure`` runs the channel of
``structureHeatUp`` (fluid at rest, held at :math:`T_f` = 500 K, structure
volume fraction :math:`\alpha` = 0.6, :math:`a` = 400 m\ :sup:`2`/m\ :sup:`3`,
:math:`H` = 6000 W/(m\ :sup:`2` K)) with a :ref:`lumpedNuclearStructure
<lumpedNuclearStructure>` structure, ``kappaMatrix`` 0 (the diffusion of the
matrix temperature between cells is not tested), initial temperature 500 K.
After each energy solve the model advances the temperatures :math:`T_i` of
its :math:`N` nodes by one implicit-Euler step of, per unit volume of
structure,

.. math::

   C_i \frac{dT_i}{dt} = q f_i + H_i (T_{i-1} - T_i) - H_{i+1} (T_i - T_{i+1})

with :math:`C_i` the ``volumeFractions`` times the ``rhoCp`` of the node,
:math:`q = Q f_N/\alpha` (:math:`Q` the ``cellPowerDensity``, :math:`f_N`
the ``fractionOfPowerFromNeutronics``), :math:`f_i` the ``powerFractions``
and :math:`H_i` the ``heatConductances``. Node 0 has no :math:`H_0` term; the
last node exchanges :math:`G\,(T_{N-1} - T^*)` with the fluid, with
:math:`G = H_N H_c/(H_N + H_c)` and :math:`H_c = H a/\alpha`. The model then
sets :math:`T_\mathrm{max} = T_0 + q f_0/H_0` and
:math:`T_\mathrm{surface} = (H_N T_{N-1} + H_c T^*)/(H_N + H_c)`, the
temperature given to the fluid.

* One node: :math:`Q` = :math:`2.4 \times 10^8` W/m\ :sup:`3` of cell,
  :math:`C` = :math:`2 \times 10^6` J/(m\ :sup:`3` K), :math:`H_0` =
  :math:`8 \times 10^6` and :math:`H_1` = :math:`4 \times 10^6`
  W/(m\ :sup:`3` K) per m\ :sup:`3` of structure, so that :math:`G` =
  :math:`2 \times 10^6` W/(m\ :sup:`3` K), :math:`\tau = C/G` = 1 s and
  :math:`T_{ss} = T_f + q/G` = 700 K. Three runs to 2 s with
  :math:`\Delta t` = 0.1, 0.05 and 0.025 s give the node temperature within
  :math:`4.0 \times 10^{-15}` of
  :math:`T^n = T_{ss} + (T^0 - T_{ss})(1 + \Delta t/\tau)^{-n}` (relative to
  :math:`T_{ss} - T^0`, tolerance :math:`10^{-12}`), and
  :math:`T_\mathrm{surface}` and :math:`T_\mathrm{max}` computed from it to
  the same tolerance. Against the exact solution the error at
  :math:`t = \tau` is :math:`-3.533`, :math:`-1.802` and :math:`-0.910` K,
  observed orders 0.971 and 0.985 (tolerance 0.05 on the order 1). A run
  with :math:`\Delta t` = 5 s to 200 s gives the steady 700 K (node), 600 K
  (surface) and 750 K (maximum) to round-off (tolerance :math:`10^{-10}` K).
* Three nodes: :math:`H_i` = (5, 3, 6, 12) :math:`\times 10^6`
  W/(m\ :sup:`3` K), ``rhoCp`` (3, 2.5, 4) :math:`\times 10^6`
  J/(m\ :sup:`3` K), ``volumeFractions`` (0.6, 0.25, 0.15),
  ``powerFractions`` (0.7, 0.2, 0.1), :math:`f_N` = 0.75, ``nodeFuel`` 0,
  ``nodeClad`` 1, so that :math:`q` = :math:`3 \times 10^8` W/m\ :sup:`3` of
  structure and the slowest time constant is 1.80 s. At steady state
  (:math:`\Delta t` = 5 s, to 200 s) the node temperatures equal the closed
  form of the conductances in series,
  :math:`T_{N-1} = T_f + q \sum_j f_j/G` and
  :math:`T_{i-1} = T_i + q \sum_{j<i} f_j/H_i`, that is 715, 645 and 600 K,
  with :math:`T_\mathrm{max}` = 757 K and :math:`T_\mathrm{surface}` = 575 K,
  within :math:`1.2 \times 10^{-13}` K (tolerance :math:`10^{-10}` K); the
  heat flux ``heatFlux.structure`` equals :math:`Q f_N \sum_j f_j/a` =
  :math:`4.5 \times 10^5` W/m\ :sup:`2` within :math:`1.1 \times 10^{-15}`,
  and ``T.fuelAvForNeutronics`` and ``T.cladAvForNeutronics`` equal nodes 0
  and 1. In a transient run (:math:`\Delta t` = 0.1 s, to 2 s, written at
  every step) the energy stored at each step,
  :math:`\alpha \sum_i C_i (T_i^n - T_i^{n-1})` with the written node
  temperatures (``T.lumpedNuclearStructure``), equals
  :math:`\Delta t\,(Q f_N \sum_i f_i - a q_w^n)`, with :math:`q_w` the
  written ``heatFlux.structure``, within :math:`1.6 \times 10^{-14}` of the
  energy produced in a step (tolerance :math:`10^{-10}`). The balance holds
  only if the node equations, the surface temperature and the heat flux
  given to the fluid use the same conductances, heat capacities and power.
  The node temperatures are within :math:`2.2 \times 10^{-15}` (relative to
  the steady rise of node 0) of the implicit-Euler solution of the
  three-node system computed by ``check.py``, and the same run with three
  outer iterations per time step gives the same temperatures (difference
  0).

The power printed by the model (``Total power in lumpedNuclearStructure``)
equals :math:`Q f_N \sum_i f_i V`, :math:`2.4 \times 10^6` W with one node
and :math:`1.8 \times 10^6` W with three, within
:math:`2.6 \times 10^{-16}` at every call, and the fluid temperature stays
within :math:`5.7 \times 10^{-14}` K of :math:`T_f`. All 44 checks pass.
Not tested: ``kappaMatrix`` with ``nodeMatrix``, the power-off criterion and
restarts.

-------------------------------------------------------------------------------

Pebble bed
----------

``verification/thermalHydraulics/pebbleSteady`` runs the channel of
``structureHeatUp`` (fluid at rest, held at :math:`T_f` = 900 K by the
fvOptions constraint) with two zones of two cells and a
:ref:`nuclearSteadyStatePebble <nuclearSteadyStatePebble>` structure in
each. ``pebbleA`` has the pebble and particle geometry of ``3D_gFHR``
(graphite core to :math:`r_c` = 13.8 mm, fuelled zone to :math:`r_m` =
18 mm, graphite shell to :math:`r_s` = 20 mm, :math:`N` = 9022 TRISO
particles of outer radius 427.5 µm), :math:`q = 2 \times 10^7`
W/m\ :sup:`3` of cell and :math:`H` = 4000 W/(m\ :sup:`2` K).
``pebbleB`` has that of ``3D_HTR-10`` (no core, :math:`r_m` = 25 mm,
:math:`r_s` = 30 mm, 8335 particles of 455 µm), :math:`q = 4 \times 10^6`
W/m\ :sup:`3` times ``fractionOfPowerFromNeutronics`` :math:`f` = 0.9 and
:math:`H` = 2500 W/(m\ :sup:`2` K). The structure volume fractions
:math:`\alpha` of the four cells are 0.60, 0.56, 0.61 and 0.57
(``alpha.structure`` read from the start time), so that the four pebbles
produce four different powers. The conductivities are constant and the
densities linear in the temperature.

The model has no heat capacity. After each energy solve it computes in
each cell, from the fluid temperature :math:`T^*` before the solve,

.. math::

   Q = \frac{f q}{\alpha}\,\frac{4}{3}\pi r_s^3, \qquad
   q'' = \frac{Q}{4\pi r_s^2}, \qquad
   T_{pS} = T^* + \frac{q''}{H}

with the volumetric area :math:`a = 3\alpha/r_s`, so that
:math:`a\,q'' = f q`. The graphite shell, without source, gives
:math:`T_{mout} = T_{pS} + Q/(4\pi k_g)\,(1/r_m - 1/r_s)`. The fuelled
zone, with the uniform source :math:`q_m = Q/(\frac{4}{3}\pi(r_m^3 -
r_c^3))`, no heat flux at :math:`r_c` and the conductivity
:math:`k_{eff}`, has

.. math::

   T_m(r) = T_{mout} + \frac{q_m}{6 k_{eff}}\,(r_m^2 - r^2)
          - \frac{q_m r_c^3}{3 k_{eff}}\left(\frac{1}{r} - \frac{1}{r_m}\right)

whose volume average is :math:`T_{mav}`. Each particle produces
:math:`Q/N`; its outer surface is at :math:`T_{mav}`, the four coatings in
series give the kernel surface temperature :math:`T_{fS}`, and the kernel,
with a uniform source :math:`q_f`, gives :math:`T_{fmax} = T_{fS} + q_f
r_f^2/(6 k_f)` and :math:`T_{fav} = T_{fS} + q_f r_f^2/(15 k_f)`. The
conductivity of the fuelled zone is the Maxwell-Eucken form

.. math::

   k_{eff} = k_g\,\frac{1 + 2\beta\phi}{1 - \beta\phi}, \qquad
   \beta = \frac{k_p - k_g}{k_p + 2 k_g}, \qquad
   \phi = \frac{N r_{PyCout}^3}{r_m^3 - r_c^3}

with :math:`k_p` the conductivity of a uniform shell from :math:`r_f` to
:math:`r_{PyCout}` that has the radial resistance of the four coatings,
:math:`(1/r_f - 1/r_{PyCout})/\sum_i (1/r_{i,in} - 1/r_{i,out})/k_i`; the
kernel does not enter :math:`k_p`. ``check.py`` computes these quantities
from the inputs of each run, the volume averages by Gauss-Legendre
quadrature of :math:`T(r)\,r^2` (exact for these integrands) instead of the
closed forms of the code, and the Maxwell-Eucken form in its usual
algebraic form.

* ``run/steady`` (two time steps of 1 s): the six temperatures written
  (``TpS``, ``Tmout``, ``Tmav``, ``TfS``, ``Tfav``, ``Tfmax``, from 923.6 to
  1026.8 K) equal the references within :math:`1.2 \times 10^{-13}` K in
  every cell (tolerance :math:`10^{-9}` K) and do not change between 1 and
  2 s. ``keffmatrix`` (29.587 and 27.896 W/(m K) at :math:`\phi` = 0.220
  and 0.050) is within :math:`1.3 \times 10^{-16}`, ``surfaceHeatFlux``
  within :math:`1.4 \times 10^{-16}`, and ``surfaceHeatFlux`` times
  :math:`3\alpha/r_s` equals :math:`f q` within
  :math:`2.6 \times 10^{-16}` (tolerance :math:`10^{-12}`).
  ``heatFlux.structure`` equals :math:`H (T_{pS} - T_f)` within
  :math:`1.5 \times 10^{-15}` (tolerance :math:`10^{-10}`). The six
  densities, each evaluated at its own temperature (fuel at
  :math:`T_{fav}`, coatings at :math:`(T_{fS} + T_{mav})/2`, graphite at
  :math:`T_{mav}`, coolant at :math:`T^*`), are within
  :math:`1.8 \times 10^{-16}`.
* ``run/guess`` (no energy solve): the fields of the constructor, computed
  from :math:`T_{pS}` = ``pebbleSurfaceTemperatureGuess`` (950 and 920 K)
  with every property at that temperature, are within
  :math:`2.3 \times 10^{-13}` K.
* ``run/dilute`` (one particle per pebble, the power divided by the
  ``nTRISO`` of the base case so that the power per particle is unchanged
  to 1.5e-6, since ``foamDictionary`` writes 6 digits,
  :math:`\phi = 2.4 \times 10^{-5}` and :math:`6.0 \times 10^{-6}`):
  :math:`k_{eff}/k_g - 1 = -3.56 \times 10^{-5}` and
  :math:`-8.62 \times 10^{-6}`, equal to the first-order term
  :math:`3\beta\phi` within :math:`1.2 \times 10^{-5}` and
  :math:`2.9 \times 10^{-6}` of it, which is the next term
  :math:`\beta\phi` (tolerance :math:`10^{-4}`).
* ``run/kappaOne`` (coating conductivities equal to :math:`k_g`, so that
  :math:`k_p = k_g`): :math:`k_{eff} = k_g` exactly at :math:`\phi` = 0.220
  and 0.050.
* ``run/heatUp`` (fluid not constrained, :math:`Pr = 10^{15}` so that the
  conduction between the cells is negligible, time step 0.1 s, to 1 s):
  the fluid receives :math:`a H (T_\mathrm{act} - T)`, with
  :math:`T_\mathrm{act}` the surface temperature of the previous update
  (the guess at the first step). The energy equation of each cell,
  :math:`(1 - \alpha)\rho c_p (T^k - T^{k-1})/\Delta t = a H
  (T_\mathrm{act}^k - T^k)`, gives :math:`a` equal to :math:`3\alpha/r_s`
  within :math:`6.5 \times 10^{-13}` at every step (tolerance
  :math:`10^{-10}`), and the ``TpS`` written at a step equals the fluid
  temperature at the start of the step plus :math:`q''/H` within
  :math:`1.5 \times 10^{-13}` K.

All 31 checks pass, in 5 s for the five runs. ``check.py`` also prints
three quantities that are not checked. Since :math:`T_{pS}` lags the fluid
by two updates, the model gives the fluid :math:`f q - a H (T^k -
T^{k-2})` during the heat-up with one outer iteration: over the 1 s of
``run/heatUp`` the fluid receives 94.9 % (``pebbleA``) and 96.4 to 96.7 %
(``pebbleB``) of the heat produced, 97.4 % and 98.2 % with a time step of
0.05 s, and, in runs outside the case, 99.93 % and 99.98 % with three
outer iterations. The model does
not set ``T.fuelAvForNeutronics``, which stays at 0 K while
:math:`T_{fav}` is 964 to 1022 K. ``Tfmax`` is the kernel centre of a
particle at :math:`T_{mav}`; the particle at the maximum of the matrix
temperature (at :math:`r_c`, or at the centre without core) is 8.2 to
8.8 K (``pebbleA``) and 22.8 to 24.5 K (``pebbleB``) hotter.

-------------------------------------------------------------------------------

Start-up of a clear-fluid channel and the time step
---------------------------------------------------

``verification/thermalHydraulics/channelStartUp`` runs onePhase on a plane
channel of 0.1 m :math:`\times` 0.01 m, 50 :math:`\times` 10 cells,
two-dimensional, clear fluid (no structure), with constant properties
(:math:`\rho` = 1000 kg/m\ :sup:`3`, :math:`\nu = 10^{-6}`
m\ :sup:`2`/s). The fluid is at rest at :math:`t` = 0 and the inlet
velocity rises linearly to :math:`U_0` = 0.01 m/s in 2 s (:math:`Re` =
100 on the channel height); the outlet pressure is fixed. Each momentum
mode is run to the steady state (300 s) with time steps of 0.1 and 1 s, and
to 4 s with 0.1, 0.05 and 0.025 s. All the steady runs change by less than
:math:`4.5 \times 10^{-9}\,U_0` between 200 and 300 s.

At a steady state :math:`\mathbf{U} = \mathbf{U}^o` and
:math:`\phi = \phi^o`. In ``faceCentered`` the cell momentum matrix has no
time term, so that the steady state does not depend on :math:`\Delta t`.
In the cell-centred modes the diagonal of the momentum matrix is
:math:`A = a + c`, with :math:`c = \alpha\rho/\Delta t`, and
:math:`\mathbf{H}/A` holds :math:`c\,\mathbf{U}^o/A`; the correction
``ddtCorr`` (see :ref:`userguide_thermalhydraulics_changes`) adds
:math:`(\phi^o - \mathbf{U}^o_f\cdot\mathbf{S}_f)\,(c/A)_f` to the face
flux, so that where :math:`1/A` is uniform the steady face flux no longer
depends on :math:`\Delta t`. ``cellCenteredFaceReconstruction`` takes the
cell velocity from the face fluxes. ``cellCentered`` takes
:math:`\mathbf{U} = \mathbf{H}/A - \mathcal{R}\big((\alpha/A)_f\,G_f\big)`,
with :math:`G_f` the face pressure gradient times the face area and
:math:`\mathcal{R}` the reconstruction from face values: at the steady
state

.. math::

   \mathbf{U} = \frac{\mathbf{H}' - \mathcal{R}(G_f)}{a}
   - \frac{a + c}{a}\,\mathcal{R}\left(\left(\frac{1}{A_f}
   - \frac{1}{A}\right) G_f\right)

with :math:`\mathbf{H}'` the part of :math:`\mathbf{H}` without the time
term. The last term depends on :math:`\Delta t` where :math:`A` varies
between neighbouring cells, as in the wall cells, whatever the face flux.

* ``faceCentered``: the steady pressure drop (0.157579 Pa) and the
  velocities with the two time steps agree within
  :math:`7.5 \times 10^{-9}` and :math:`3.9 \times 10^{-9}\,U_0`
  (tolerance :math:`10^{-6}`, set before the runs).
* ``cellCenteredFaceReconstruction``: they agree within
  :math:`1.7 \times 10^{-4}` and :math:`6.5 \times 10^{-4}\,U_0`.
  Before the correction ``ddtCorr`` they differed by
  :math:`1.1 \times 10^{-2}` and :math:`2.1 \times 10^{-2}\,U_0`.
* ``cellCentered``: they differ by :math:`3.1 \times 10^{-3}` and
  :math:`2.0 \times 10^{-2}\,U_0`, as before the correction
  (:math:`3.3 \times 10^{-3}` and :math:`1.9 \times 10^{-2}\,U_0`), the
  largest velocity differences in the wall cells near the inlet. The steady
  pressure drop is 0.157228, 0.157305, 0.157791 and 0.158556 Pa with
  :math:`\Delta t` = 10, 1, 0.1 and 0.01 s, and three outer iterations
  instead of one change it by :math:`3.6 \times 10^{-8}`: the dependence
  is a property of the discrete steady state of this mode, which takes the
  form of OpenFOAM's Euler multiphase solvers for the cell velocity. The
  values are printed and not checked.

The tolerances of the cell-centred modes, :math:`10^{-3}` of the pressure
drop and :math:`2 \times 10^{-3}\,U_0`, are below the spatial
discretization error of the mesh, estimated by the difference between the
steady states of ``faceCentered`` and ``cellCenteredFaceReconstruction``
(:math:`1.6 \times 10^{-3}` to :math:`1.8 \times 10^{-3}` of the pressure
drop, :math:`3.2 \times 10^{-3}` to :math:`3.6 \times 10^{-3}\,U_0`);
they were set after exploratory runs.

The pressure drop at 4 s converges as the time step falls in
``faceCentered`` and ``cellCenteredFaceReconstruction``, with observed
orders 1.85 and 1.89 from 0.1, 0.05 and 0.025 s. Implicit Euler is first
order; at these time steps the order is not asymptotic (exploratory runs
gave orders from 0.15 to 3 at 1, 2, 3 and 4 s), so that the check asks only
for convergence (order above 0). In ``cellCentered`` the differences
change sign (0.161971, 0.161462, 0.161499 Pa); the order is printed and not
checked.
Before the correction ``ddtCorr`` the pressure drop of
``cellCenteredFaceReconstruction`` moved away as the time step fell
(0.16378, 0.16463, 0.16722 Pa).

-------------------------------------------------------------------------------

Pump, heater, cooler and heat exchanger
---------------------------------------

``verification/thermalHydraulics/pumpAndHeatExchanger`` has two cases with
constant fluid properties (:math:`\rho` = 1000 kg/m\ :sup:`3`,
:math:`c_p` = 4000 J/(kg K), :math:`\mu` = 1 mPa s, :math:`Pr` = 7) and
:math:`\alpha_s` = 0.5, :math:`D_h` = 5 mm in every zone, so that there is
no porosity jump.

**Loop.** A loop of 1 m along :math:`x`, 20 cells, closed by a cyclic pair,
with the zones ``pump`` (0 to 0.2 m: ``pump`` with
:math:`S` = 640 N/m\ :sup:`3`, no drag), ``heater`` (``fixedPower``,
:math:`10^7` W/m\ :sup:`3` of structure, 200 m\ :sup:`2`/m\ :sup:`3`),
``riser``, ``cooler`` (``fixedTemperature`` at 500 K,
200 m\ :sup:`2`/m\ :sup:`3`) and ``downcomer``, the drag
:math:`f = 64/Re` outside the pump and :math:`H` = 1000 W/(m\ :sup:`2` K)
(``constant``) in the heater and the cooler. The fluid starts at rest; 100
time steps of 100 s lead to the steady state (temperatures change by less
than :math:`4 \times 10^{-11}` K over the last 10). The momentum balance of
a cell is :math:`\alpha\,dp/dx = \alpha S - K_d U`, with
:math:`K_d/\alpha = 32\mu/D_h^2` for the laminar drag, so that around the
loop

.. math::

   S L_p = \frac{32 \mu}{D_h^2}\, U L_d

with :math:`L_p` = 0.2 m and :math:`L_d` = 0.8 m: :math:`U` = 0.125 m/s.
``faceCentered`` gives this velocity within :math:`1.9 \times 10^{-12}`.
The pressure rise of the pump zone, extrapolated from the pressures of its
cells, equals :math:`S L_p` = 128 Pa and the pressure drop of the other
zones equals :math:`(32\mu/D_h^2)\,U L_d`, both within
:math:`10^{-12}`; :math:`p` in ``pRefCell`` equals ``pRefValue``. The
cooler removes :math:`\sum a H (T - T_c) V` = :math:`10^4` W, the power
:math:`\alpha_s q''' V` of the heater, within :math:`10^{-12}`; the riser
is :math:`P/(\dot{m} c_p)` = 4 K warmer than the downcomer, and in the
heater :math:`T_s - T = \alpha_s q'''/(a H)`.

In ``cellCenteredFaceReconstruction`` the velocity is 0.126591 m/s, 1.27 %
above the balance, with the same pressure rise in the pump zone. On a face
between the pump zone, without drag, and a zone with drag, the face flux of
:math:`\mathbf{H}/A` plus :math:`(\alpha/A)_f (S_f - \nabla p_f)` takes
the drag with the weight

.. math::

   w = \frac{A' + c}{2(A' + c) + K_d}

instead of 1/2, with :math:`A' = \rho\alpha U/\Delta x +
2\alpha\mu/\Delta x^2` the convection and viscous part of the diagonal
and :math:`c = \alpha\rho/\Delta t`: here :math:`w` = 0.399, and
:math:`n_p S = (32\mu/D_h^2)\,U (n_d - 1 + 2w)`, with :math:`n_p` = 4 and
:math:`n_d` = 16 the numbers of cells, gives the computed velocity within
:math:`1.9 \times 10^{-12}`. The error is that of one face per drag
discontinuity, so that it falls as the mesh is refined, and it depends on
the time step through :math:`c`. This reference was derived after a first
run had shown the difference. With ``cellCentered`` the cell velocities of
this loop vary between 0.118 and 0.135 m/s near the drag discontinuities;
this mode is not checked here.

**Heat exchanger.** Two parallel channels of 1 m, 20 cells each, in one
region and not connected, as in the tutorial ``1D_HX``, with a fixed
interstitial velocity of 0.5 m/s (flow not solved) and inlets at 600 K
(primary) and 500 K (secondary). The zones ``pHX`` and ``sHX`` (0.25 to
0.75 m) are the two sides of a heat exchanger declared once per side, with
:math:`a` = 1000 m\ :sup:`2`/m\ :sup:`3`, :math:`H_w` = 5000
W/(m\ :sup:`2` K), and :math:`H_p` = 2000 and :math:`H_s` = 1000
W/(m\ :sup:`2` K) (``constant``); 50 time steps of :math:`10^4` s. At
convergence the wall temperatures written in ``T.HX`` satisfy, in each pair
of cells,
:math:`H_p (T_{wp} - T_p) = H_w (T_{ws} - T_{wp}) = -H_s (T_{ws} - T_s)`,
within :math:`4.9 \times 10^{-14}`. The heat given to the primary,
:math:`Q_p = \sum a H_p (T_{wp} - T_p) V` = :math:`-2.177 \times 10^5` W,
is minus that given to the secondary within :math:`5.6 \times 10^{-15}`,
and equals :math:`\dot{m} c_p (T_\mathrm{out} - T_\mathrm{in})` of each
channel within :math:`10^{-12}`. ``check.py`` also solves the discrete
energy equations of the two channels as one linear system (upwind
convection, conduction between neighbours, :math:`U_o a V (T_\mathrm{other}
- T)` in the exchanger cells, :math:`1/U_o = 1/H_p + 1/H_w + 1/H_s`): the
temperature of every cell agrees within :math:`6.8 \times 10^{-15}` of the
inlet difference. The effectiveness, 0.2177, is 2.1 % below that of the
continuous parallel-flow exchanger, :math:`(1 - e^{-2\,NTU})/2` = 0.2223
(:math:`NTU` = 0.294), an effect of the first-order upwind scheme on 10
cells.

-------------------------------------------------------------------------------

Power-off criterion
-------------------

``verification/thermalHydraulics/powerOffCriterion`` runs onePhase on one
cell of 0.01 m with a ``fixedPower`` structure (:math:`q'''` =
:math:`4 \times 10^8` W/m\ :sup:`3`, :math:`\rho c_p` =
:math:`4 \times 10^6` J/(m\ :sup:`3` K)) and no heat transfer to the
fluid, so that the structure temperature rises by 1 K in each time step of
0.01 s with the power on and counts those steps. The flow is not solved;
the interstitial velocity of 100 m/s gives a Courant number of 100, so that
the fluid temperature follows the inlet temperature within 1 % of a step
in one time step. The inlet temperature is 700 K from 0.50 to 0.54 s and
from 1.00 to 1.49 s, 500 K otherwise. The ``powerOffCriterionModel`` of the
structure is ``fieldValueThreshold`` on the maximum of ``T`` (the inlet face
included), threshold 600 K, ``timeDelay`` 0.105 s. ``fixedPower`` evaluates
the criterion at each update of its temperature, after the energy solve.

From the behaviour described in
:ref:`fieldValueThreshold <powerOffCriterionFieldValue>`, the first crossing
(0.04 s) is shorter than the delay, the delay restarts at 1.00 s and the
power goes off at 1.11 s, the first time step with :math:`t \geq` 1.105 s,
and stays off when the temperature falls below the threshold at 1.50 s.
``check.py`` replays this sequence and compares:

* the structure temperature at the 40 written times with
  :math:`500 + 100 \min(t, 1.10)` K (600 K at 1 s, 610 K at 1.1 and 2 s),
  and the written power density (:math:`q'''` up to 1.10 s, then 0);
* the message ``Power off at t = 1.11 s (criterion on T met since t = 1
  s)``, printed once;
* the state written in ``uniform/powerOffCriterion.powerOffCriterionModel``:
  criterion lost at 0.55 s, met since 1 s and power on at 1.05 s, power
  off at 2 s;
* a run continued from 1.05 s (within the delay): power off at 1.11 s,
  610 K at 2 s; a run continued from 1.6 s (power off, temperature below
  the threshold): no power-off message, 610 K at 2 s.

A fourth run, ``run/heatedPin``, replaces the structure with a
:ref:`heatedPin <heatedPin>` (solid pin of radius 2.5 mm, 6 radial nodes,
the same power density and :math:`\rho c_p`), with the criterion
``timeThreshold`` at 0.505 s, to 1 s. ``heatedPin`` heats with its own power
density, which the criterion must set to zero: the power goes off at the
update of 0.51 s, and the average pin temperature ``Tav.heatedPin`` is
:math:`500 + 100 \min(t, 0.50)` K (the ring areas of the pin sum to its
cross-section, so that it also rises by 1 K per time step).

All 23 checks pass (temperatures to :math:`10^{-10}` K, :math:`10^{-9}` K
for the pin, times to :math:`10^{-9}` s). Without the ``heatedPin``
correction listed in :ref:`userguide_thermalhydraulics_changes`, three
checks of the pin fail: its power density stays at :math:`q'''` and it
reaches 600 K at 1 s. Before the corrections of ``fieldValueThreshold`` and
``fixedPower``, 15 of the first 18 checks fail: ``fixedPower`` kept
its power (700 K at 2 s), the message ``Power off at t = 0.605 s`` was
printed at every time step from 1.00 s (the delay counted from the first
crossing at 0.50 s), the run continued from 1.05 s reported the power-off
at 1.165 s (the delay restarted), and the run continued from 1.6 s did not
report it (the state was not written).

-------------------------------------------------------------------------------

Laminar channel with rhoPimpleFoam
----------------------------------

``verification/thermalHydraulics/rhoPimpleChannel`` runs the region solver
:ref:`rhoPimpleFoam <rhoPimpleFoam>` on a plane channel of 0.1 m
:math:`\times` 0.01 m, 50 cells along :math:`x` and :math:`N` = 10 or 20
across, two-dimensional, with constant properties (:math:`\rho` = 1000
kg/m\ :sup:`3`, :math:`\mu` = 1 Pa s, ``rhoConst``), a uniform inlet
velocity :math:`U` = 0.1 m/s (:math:`Re` = 1 on the height :math:`h`),
no-slip walls and a fixed outlet pressure; flow only, 200 time steps of
0.005 s to the steady state. In the developed part of the channel the cell
momentum equations of the finite-volume scheme (wall faces at
:math:`\Delta y/2` from the first cell centres) are solved exactly by the
parabola plus a uniform shift,

.. math::

   u_j = \frac{G}{2\mu}\,y_j (h - y_j) + \frac{G\,\Delta y^2}{8\mu},
   \qquad
   G_N = \frac{12 \mu U}{h^2 + 2\Delta y^2}
       = \frac{G_P}{1 + 2/N^2}

with :math:`G_P = 12\mu U/h^2` the Poiseuille gradient, and the sum of
the equations of a column gives the momentum balance :math:`G h = 2\tau_w`,
:math:`\tau_w = \mu u_1/(\Delta y/2)`. Over the columns between
:math:`x` = 0.05 and 0.09 m, ``check.py`` compares the gradient of the
written ``p`` with :math:`G_N`, :math:`2\tau_w/h` from the written ``U``
with that gradient (the pressure that the written velocity balances is the
written pressure), and the velocity of every cell with :math:`u_j`: the
largest differences are :math:`1.1 \times 10^{-12}`,
:math:`1.8 \times 10^{-12}` and :math:`8.2 \times 10^{-13}` with 10 cells
across, :math:`1.8 \times 10^{-11}`, :math:`2.0 \times 10^{-11}` and
:math:`1.3 \times 10^{-11}` with 20 (tolerance :math:`10^{-8}`). The
gradient is 1.96 % and 0.50 % below :math:`G_P`, observed order 1.979, as
the closed form gives. The first runs, to 0.5 s and from :math:`x` = 0.04
m, passed with differences up to :math:`1.05 \times 10^{-9}` with 20 cells
across (development left in the first column, transient not fully
decayed); the end time and the first column were then moved, with the
tolerance unchanged.

Before the corrections listed in :ref:`userguide_thermalhydraulics_changes`
the written ``p`` stayed at its initial value of :math:`10^5` Pa, while the
written velocity was identical to the present one: the gradient, the
momentum balance and the order fail (5 of 7 checks).

-------------------------------------------------------------------------------

Two tanks joined by a pipe
--------------------------

``verification/thermalHydraulics/twoTankOscillation`` runs onePhase on a
horizontal pipe of :math:`L` = 1 m, flow area :math:`A_p` = 0.01
m\ :sup:`2`, 20 cells, one-dimensional, clear fluid, with its axis at
:math:`y` = 1 m and gravity :math:`-9.81` m/s\ :sup:`2` along :math:`y`.
Each end is a :ref:`pressureTank <pressureTankFvPatchScalarField>` on
``p_rgh``: :math:`A_1` = 0.02 m\ :sup:`2` filled to 0.502 m and
:math:`A_2` = 0.04 m\ :sup:`2` filled to 0.500 m above the axis, gas at
:math:`10^5` Pa above both. The liquid has a constant density (1000
kg/m\ :sup:`3`) and is at rest at :math:`t = 0`; ``faceCentered``
momentum, one outer iteration per time step, no relaxation factors, flow
only, to 10 s. Without friction the level difference
:math:`\eta = h_1 - h_2` oscillates with

.. math::

   \omega^2 = \frac{|\mathbf{g}|\,A_p}{L}\left(\frac{1}{A_1}
   + \frac{1}{A_2}\right),

:math:`T_0 = 2\pi/\omega` = 2.3164 s. The amplitude of 2 mm gives a
velocity amplitude of 7.2 mm/s, so that the dynamic pressure
:math:`\rho U^2/2`, which the condition leaves out, is at most 0.026 Pa,
0.13 % of the initial level difference :math:`\rho |\mathbf{g}| \eta_0`.

For a uniform velocity the face momentum equations of ``faceCentered``
reduce to the momentum balance of the whole pipe. ``pressureTank``
advances the tank masses with ``alphaRhoPhi``, which onePhase updates once
per outer iteration, so that with one outer iteration the levels of
:math:`t^{n+1}` use the flux of :math:`t^n` and the velocity is implicit:

.. math::

   M_i^{n+1} = M_i^n \mp \Delta t\,\rho A_p U^n, \qquad
   U^{n+1} = \frac{U^n + \Delta t\,|\mathbf{g}|\,(h_1 - h_2)^{n+1}/L}
                  {1 + K_d^n \Delta t/\rho},

with :math:`h_i = M_i/(\rho A_i)`. Without drag this semi-implicit Euler
scheme keeps the amplitude and has the period
:math:`\pi\Delta t/\arcsin(\omega\Delta t/2)`, shorter than :math:`T_0` by
:math:`(\omega \Delta t)^2/24`. ``check.py`` iterates the recurrence and
compares, with references and tolerances fixed before the runs:

* :math:`\eta` at every time step (from the tank masses that the condition
  prints) with the recurrence, :math:`\Delta t` = 0.02 and 0.01 s and the
  run with drag: within :math:`1.0 \times 10^{-10}`,
  :math:`9.0 \times 10^{-12}` and :math:`1.0 \times 10^{-12}` of
  :math:`\eta_0` (tolerance :math:`10^{-7}`);
* the period, from the first and last of 9 zero crossings, with
  :math:`T_0` (tolerance twice the error of the scheme): errors
  :math:`-1.2276 \times 10^{-4}` and :math:`-3.0670 \times 10^{-5}` with
  :math:`\Delta t` = 0.02 and 0.01 s, against
  :math:`-1.2265 \times 10^{-4}` and :math:`-3.0658 \times 10^{-5}` for
  the scheme, observed order 2.0009;
* a run with a linear drag, a structure of volume fraction 0 with
  :math:`f = 64/Re`, :math:`K_d = 32\mu/D_h^2` = 320 kg/(m\ :sup:`3` s)
  (``residualFluidStructureRe`` lowered to :math:`10^{-30}`),
  :math:`\Delta t` = 0.01 s: decay rate 0.15974 1/s,
  :math:`1.597 \times 10^{-3}` below :math:`\gamma = K_d/(2\rho)` =
  0.16 1/s, and period
  :math:`7.658 \times 10^{-4}` above
  :math:`T_d = 2\pi/\sqrt{\omega^2 - \gamma^2}`, as the scheme gives
  (:math:`1.597 \times 10^{-3}` and :math:`7.657 \times 10^{-4}`, first
  order from the implicit drag; tolerances twice these);
* the total mass, the two tanks plus the pipe content, at every time step:
  within :math:`3.5 \times 10^{-15}` (tolerance :math:`10^{-12}`); the
  ``totalMass`` written for each tank equal to the mass of that time;
* the static pressure ``p`` written on each tank patch against
  :math:`p_0 + \rho |\mathbf{g}| h`, with the written ``level``
  :math:`h`: within :math:`1.5 \times 10^{-11}` Pa (tolerance
  :math:`10^{-6}` Pa; with the axis at :math:`y` = 1 m, ``ghf`` = -9.81
  m\ :sup:`2`/s\ :sup:`2` enters ``p_rgh``);
* a run continued from 5.5 s: the tank masses at every time step to 10 s
  and the velocity at 10 s are identical to those of the uninterrupted run
  (tolerance :math:`10^{-10}`).

The first runs gave the relaxation factor 1 to all equations, as the other
cases. ``fvMatrix::relax`` then makes the matrix diagonally dominant even
with the factor 1: in the cell at the inflow end, whose upwind convection
diagonal is zero with the ``zeroGradient`` velocity of the tank patches,
it adds :math:`2F(U - U^o)`, :math:`F` the mass flux. :math:`\eta`
departed from the recurrence by up to :math:`1.6 \times 10^{-3}\,\eta_0`
(:math:`\Delta t` = 0.02 s), the period errors were
:math:`-6.09 \times 10^{-5}` and :math:`+8.6 \times 10^{-8}` with
:math:`\Delta t` = 0.02 and 0.01 s, and the amplitude grew by
:math:`1.1 \times 10^{-4}` over 4 periods with :math:`\Delta t` = 0.02 s.
The term
vanishes at a steady state and is of first order in :math:`\Delta t` in a
transient; the case now gives no relaxation factor, with references and
tolerances unchanged.

Before the corrections listed in :ref:`userguide_thermalhydraulics_changes`
5 of the 17 checks fail. The oscillation is the same, since both patches
are at the same height and the error of the patch value is the same at both
ends. ``p`` on the patches is 86426 Pa above
:math:`p_0 + \rho |\mathbf{g}| h`: the patch value of ``p_rgh`` was
:math:`p_0 + \rho|\mathbf{g}|(h - gh_f)`, which adds a level in m to
:math:`gh_f` in m\ :sup:`2`/s\ :sup:`2`. The written ``totalMass`` is
that of the previous time step (up to :math:`7.2 \times 10^{-5}` off,
relative). The run continued from 5.5 s starts with empty tanks, so that
:math:`\eta` departs by 70 :math:`\eta_0` and 75 % of the liquid mass is
lost.

-------------------------------------------------------------------------------

Pipe junction
-------------

``verification/thermalHydraulics/pipeJunction`` runs onePhase on two pipes
of 1 m along :math:`x`, ten cells each, cross section 0.01 m\ :sup:`2`,
joined at :math:`x` = 1 m by a ``discontinuousCyclicAMI`` pair: the first
with fluid fraction :math:`\alpha_1` = 0.8 and :math:`D_h` = 0.1 m, the
second with :math:`\alpha_2` = 0.4 and :math:`D_h` = 0.01 m, drag
``ReynoldsPower`` with :math:`f = 0.316\,Re^{-0.25}`. The properties are
constant (1000 kg/m\ :sup:`3`, :math:`10^{-3}` Pa s), the interstitial
inlet velocity is 1 m/s (``fixedFluxExtrapolatedPressure`` on ``p_rgh``),
``p_rgh`` is 0 at the outlet and there is no heating. ``conditionalCyclicAMI``
is on ``U`` and ``pressureJumpAMI`` on ``p_rgh``, with a source :math:`S`
of 500 Pa (reached through a table at 2 s), a loss coefficient :math:`K` =
1.5 and the Bernoulli term; 200 steps of 0.05 s lead to the steady state,
one run per momentum mode.

At the steady state the superficial velocity :math:`j` is the same in both
pipes and the interstitial velocity of pipe :math:`k` is
:math:`U_k = j/\alpha_k`. With :math:`U` uniform in a pipe the momentum
equation gives the gradient :math:`G_k = f_k\,\rho U_k^2/(2 D_{h,k})`, and
between the centres of the two cells next to the junction

.. math::

   p_9 - p_{10} = G_1\,\frac{\Delta x}{2} - J + G_2\,\frac{\Delta x}{2},
   \qquad
   J = S - K\,\frac{\rho U_1^2}{2} + \frac{\rho\,(U_1^2 - U_2^2)}{2},

with :math:`J` the jump of ``pressureJumpAMI`` (neighbour minus owner):
:math:`J` = -1750 Pa and :math:`p_9 - p_{10}` = 2020.17 Pa with these
inputs. ``check.py`` compares, with tolerances fixed before the runs:

* the mass flows written on the two junction patches with each other
  (tolerance :math:`10^{-12}`, equal by construction) and with the inflow;
* the cell velocities with :math:`U_k`, the gradient between neighbouring
  cells of each pipe with :math:`G_k`, :math:`p_9 - p_{10}` with the
  relation above and the pressure of the outlet cell with
  :math:`G_2 \Delta x/2` (tolerance :math:`10^{-6}`); the two cells next
  to the inlet are left out of the velocity and gradient checks.

All 21 checks pass. In ``cellCenteredFaceReconstruction`` and
``faceCentered`` the differences are below :math:`6.6 \times 10^{-11}`;
in ``cellCentered`` they reach :math:`1.9 \times 10^{-7}` (gradient of
the second pipe), from the cell-centred pressure-velocity coupling.

The first runs had ``zeroGradient`` for ``p_rgh`` at the inlet and the
pressure tolerance :math:`10^{-7}`, as the regression case the input comes
from. In ``faceCentered`` the inflow was then not imposed (0.28 % low at
10 s), in ``cellCentered`` an inlet disturbance decayed over five cells,
and in ``cellCenteredFaceReconstruction`` the gradient of the first pipe
(8.9 Pa per cell under a pressure of 2000 Pa) was off by
:math:`7.6 \times 10^{-6}`, at the tolerance of the pressure solver: 9
checks failed, none of them at the junction. The case now has the inlet
condition of the other cases and the pressure tolerance
:math:`10^{-12}`, with the references and tolerances unchanged.

Before the correction of the junction fluxes
(:ref:`userguide_thermalhydraulics_changes`) the case stops at the first
time step with ``PCG``, whose preconditioner needs a symmetric pressure
matrix. With ``PBiCGStab`` 18 of the 21 checks fail: 7.197 kg/s enters the
second pipe against 8 kg/s leaving the first, and :math:`p_9 - p_{10}` is
1560.4 Pa instead of 2020.2 Pa.

-------------------------------------------------------------------------------

Void front through a porous channel (twoPhase)
----------------------------------------------

A 1-D channel along :math:`x` of 1 m with cells of 5 mm is clear for
:math:`x < 0.2` m and porous after (structure volume fraction 0.5). Both
fluids enter at the superficial velocity :math:`U` = 1 m/s with equal
constant densities (1000 kg/m\ :sup:`3`); ``minKdFF`` 10\ :sup:`8` locks
the interfacial drag, so that the fluids move without slip; there is no
structure drag, no gravity, and the energy equation is off. Vapour enters a
channel full of liquid. The mixture moves as a plug at the interstitial
velocity :math:`U/(1 - \alpha_s)`, so that the front (normalised vapour
fraction 0.5) is exactly at :math:`x_f = t` for :math:`t \le 0.2` s and at
:math:`x_f = 0.2 + 2\,(t - 0.2)` m after it, 0.8 m at 0.5 s. A control run
has no structure (:math:`x_f = t`). ``check.py`` locates the front by
linear interpolation between the cell centres at 0.1 to 0.5 s and compares
the vapour volume :math:`\sum \alpha_v V` with :math:`U A t`.

.. list-table::
   :widths: 40 30 30
   :header-rows: 1

   * - Run
     - Front error at 0.5 s (largest, cells)
     - Largest vapour-volume error
   * - MULES (``vanLeer``), porous
     - +0.49 (+0.64 at 0.3 s)
     - :math:`3.8 \times 10^{-8}`
   * - MULES (``vanLeer``), clear control
     - +0.20 (+0.21)
     - :math:`7.4 \times 10^{-8}`
   * - implicit upwind, porous
     - -0.12 (-0.23 at 0.1 s)
     - :math:`2.8 \times 10^{-8}` (to 0.3 s)

The tolerance of the front, one cell, was chosen after the runs made for the
limitations page (:ref:`userguide_thermalhydraulics_limitations`, MULES),
which gave the same errors at 0.5 s. The vapour volume is checked only while the
last cell holds no vapour: the first-order implicit upwind transport
spreads the front so that vapour reaches the outlet before 0.4 s (vapour
fraction 0.0099 in the last cell at 0.5 s, where the volume is
:math:`6.6 \times 10^{-4}` short, the outflow estimated from it). This
rule was added after the first run.

-------------------------------------------------------------------------------

Closed column (twoPhase)
------------------------

A vertical column of 1 m, 100 cells, walls only, gravity
:math:`-9.81` m/s\ :sup:`2`, holds a liquid of constant density
1000 kg/m\ :sup:`3` with a vapour fraction of 0.3 in its lower half, at
rest at 400 K and 10\ :sup:`5` Pa; the energy equation is off and the
interfacial drag coefficient is at least 10\ :sup:`5` kg/(m\ :sup:`3` s),
so that the vapour rises slowly; 200 time steps of 0.01 s. Two runs:

* incompressible vapour (0.45 kg/m\ :sup:`3`): :math:`p` in ``pRefCell``
  is ``pRefValue`` to round-off at every written time (before the
  correction of the closed domains of twoPhase it was 41 to 47 Pa lower,
  :math:`\rho g x` of the reference cell); the vapour volume is kept within
  :math:`6.3 \times 10^{-7}`, the same with the builds before and after
  the two-phase corrections; the tolerance, :math:`10^{-8}` before the
  first run, is :math:`10^{-6}`;
* vapour as a perfect gas (molar mass 18 kg/kmol): the fluid mass,
  :math:`\sum (\alpha_l \rho_l + \alpha_v p/(R T_v))\,V` from the written
  fields, is 1.2e-3 lower after 0.5 s and 1.3e-3 lower after 2 s, because
  the liquid loses volume as the vapour expands (mean liquid fraction 0.85
  at the start, 0.84883 after three time steps); it is checked against a
  bound of 5e-3. The mean pressure stays within 2.8 % of its initial value
  and the vapour centroid rises by 2.8 cm. A uniform pressure correction
  of the fluid mass, as in onePhase, kept the mass to 1e-8 but raised the
  pressure to 4.1e7 Pa within 0.5 s and moved the vapour down: it was
  removed (:ref:`userguide_thermalhydraulics_changes`). The checks of the
  pressure and of the vapour rise fail with it.

-------------------------------------------------------------------------------

Interfacial heat transfer (twoPhase)
------------------------------------

``verification/thermalHydraulics/interfacialHeatTransfer`` runs twoPhase on a
closed column of 1 m, four cells, walls at both ends, without structure or
gravity, and solves the energy equations only (``solveFluidMechanics
false``). The fluids are at rest with uniform fields: liquid fraction 0.6,
1000 kg/m\ :sup:`3`, :math:`c_p` = 4000 J/(kg K), 600 K; vapour fraction
0.4, 500 kg/m\ :sup:`3`, 2000 J/(kg K), 400 K. Both have constant density
and :math:`c_p`; there is no pressure work, no continuity-error term and no
phase change. The models ``constant`` give :math:`a_i` = 100
m\ :sup:`2`/m\ :sup:`3`, :math:`H_l = 10^4` and :math:`H_v` = 2000
W/(m\ :sup:`2` K). At the start of each outer iteration FFPair computes

.. math::

   T_i = \frac{H_l T_l + H_v T_v}{H_l + H_v}

from the temperatures of the previous iteration, and fluid :math:`k`
receives :math:`a_i H_k (T_i - T_k)`, linearised in :math:`h_k`. With one
outer iteration per time step each cell follows

.. math::

   T_k^{n+1} = \frac{C_k T_k^n/\Delta t + a_i H_k T_i^n}{C_k/\Delta t + a_i H_k},
   \qquad C_k = \alpha_k \rho_k c_{p,k}

A run with :math:`\Delta t` = 0.1 s reproduces this map within
:math:`1.1 \times 10^{-14}` of :math:`|T_{v,0} - T_{l,0}|` = 200 K over 20
steps (tolerance :math:`10^{-12}`), and ``T.interface`` equals the weighted
mean of the temperatures of the previous step. This run does not conserve
:math:`C_l T_l + C_v T_v`. Since :math:`T_i` lags by one step, the sum
drifts by :math:`-4.9 \times 10^{-3}` of the energy exchanged to
equilibrium in 2 s. With 20 outer iterations, the error of :math:`T_i`
falls by a factor of 0.041 per iteration at 0.1 s, so that :math:`T_i`
converges to round-off. :math:`C_l T_l + C_v T_v` then stays constant
within :math:`1.0 \times 10^{-13}` of the energy exchanged to equilibrium,
:math:`6.9 \times 10^7` J/m\ :sup:`3` (tolerance :math:`10^{-10}`), and
:math:`T_v - T_l` follows implicit Euler with the rate

.. math::

   k = a_i \frac{H_l H_v}{H_l + H_v}\left(\frac{1}{C_l} + \frac{1}{C_v}\right)
   = 0.486\ \mathrm{s}^{-1}

within :math:`3.6 \times 10^{-14}` (tolerance :math:`10^{-12}`) for time
steps of 0.1, 0.05 and 0.025 s. Against the exact solution
:math:`(T_{v,0} - T_{l,0})\,e^{-kt}` the error at 2 s is :math:`-1.752`,
:math:`-0.885` and :math:`-0.445` K, observed orders 0.986 and 0.993
(tolerance 0.05 on the order 1). With the flow solved, the round-off of the
pressure solution moves the phase fractions by about
:math:`3 \times 10^{-15}` per step. The time derivative of
:math:`\alpha \rho h`, with :math:`h` of 1 to 3 MJ/kg, turns this into
temperature differences of :math:`10^{-11}` K between the cells, which is
why the case solves the energy equations only.

-------------------------------------------------------------------------------

Phase change in a closed volume (twoPhase)
------------------------------------------

``verification/thermalHydraulics/phaseChange0D`` runs the same column with
the flow solved, 30 outer iterations per time step and phase change
``heatDriven``, ``conductionLimited``. The saturation temperature is
:math:`T_s` = 500 K (``constantTemperature``), the latent heat :math:`L` = 2
MJ/kg (``constant``) and :math:`a_i H_l = 3.6 \times 10^6` W/(m\ :sup:`3`
K). Liquid and vapour have the same constant density, 1000
kg/m\ :sup:`3`, a test device that keeps the volume of the closed column
during the phase change; :math:`c_l` = 4000 and :math:`c_v` = 2000 J/(kg K).
The enthalpy references give :math:`h_l(T_s)` = 1 MJ/kg and
:math:`h_v(T_s) - h_l(T_s) = L`. At the start the liquid, fraction 0.9, is
at 550 K and the vapour, fraction 0.1, at :math:`T_s`. The latent heat is
adjusted (``adjust true``, the default) to
:math:`L_\mathrm{eff} = L - c_l\theta`, with :math:`\theta = T_l - T_s`.
With converged outer iterations each cell is then the model

.. math::

   \alpha_l \rho c_l \frac{d\theta}{dt} = -a_i H_l \theta, \qquad
   \rho \frac{d\alpha_l}{dt} = -\dot{m} = -\frac{a_i H_l \theta}{L - c_l\theta},

and the vapour stays at :math:`T_s`. For this case the conservation of
energy reads :math:`\alpha_l (L - c_l\theta)` = constant, which gives the
closed form: :math:`\ln[\theta/(L - c_l\theta)]/L` linear in :math:`t`.
``check.py`` computes the map of a converged implicit-Euler step,
:math:`\theta^{n+1} = \alpha_l^n \rho c_l \theta^n/(\alpha_l^n \rho c_l + \Delta t\, a_i H_l)`,
then :math:`\alpha_l^{n+1}` from :math:`\dot{m}^{n+1}`, and checks in every
run:

* :math:`\theta` and :math:`\alpha_l` against the map, within
  :math:`1.8 \times 10^{-14}` of :math:`\theta_0` = 50 K and
  :math:`2.3 \times 10^{-14}` of the liquid fraction evaporated to
  equilibrium, 0.09 (tolerance :math:`10^{-12}`);
* the vapour temperature against :math:`T_s`, within
  :math:`8 \times 10^{-12}` K;
* :math:`\alpha_l + \alpha_v` against 1, within :math:`2.2 \times 10^{-16}`;
* the change of :math:`\alpha_v` in each step against :math:`\Delta t`
  times the written ``dgdt.vapour``;
* the written ``dmdt`` against :math:`a_i H_l\theta/L_\mathrm{eff}`.

With the adjustment the energy :math:`\sum \alpha_k \rho_k h_k` stays
constant within :math:`3.2 \times 10^{-14}` of the initial superheat of the
liquid, :math:`1.8 \times 10^8` J/m\ :sup:`3` (tolerance
:math:`10^{-12}`). With ``adjust false`` the phase change loses
:math:`\dot{m} c_l\theta` per unit volume
(:ref:`userguide_thermalhydraulics_formulation_twoPhase`). The energy then
falls by :math:`8.37 \times 10^6` J/m\ :sup:`3` in 2 s, 4.65 % of the
superheat, and the fall equals the sum of :math:`\dot{m} c_l\theta\Delta t`
over the steps within :math:`1.3 \times 10^{-13}` (tolerance
:math:`10^{-11}`). Runs with :math:`\Delta t` = 0.05, 0.025 and 0.0125 s
give errors of 0.360, 0.181 and 0.0906 K at 2 s against the closed form,
observed orders 0.995 and 0.997. Three more runs reproduce the fields of
the run with 0.05 s within :math:`1.4 \times 10^{-13}` (tolerance
:math:`10^{-12}`):

* the vapour as ``fluid1``, with a negative latent heat in the code;
* the liquid enthalpy reference raised by :math:`10^5` J/kg, since the
  solution does not depend on the references; the start-up check of the
  references warns of the 5 % difference, in this run only;
* :math:`a_i` divided by 4000 and the time multiplied by 4000. Here
  :math:`\dot{m}` falls from 0.024 to 0.0029 kg/(m\ :sup:`3` s), through the
  threshold of :math:`10^{-2}` kg/(m\ :sup:`3` s) below which the
  interfacial heat transfer replaces the phase-change energy terms.

The fluid-structure drag coefficient is held at :math:`10^8`
kg/(m\ :sup:`3` s) or more (``minKdFS``). Without it, round-off velocities
of :math:`10^{-11}` m/s during the 200 s time steps of the last run moved
the phase fractions of the cells apart by :math:`6 \times 10^{-8}`. The
tolerances were fixed from a first measurement. The outer iterations
converge to round-off: in the first step, :math:`T_l` reaches its last
digit after 14 iterations.

-------------------------------------------------------------------------------

Energy balance of a boiling channel (twoPhase)
----------------------------------------------

``verification/thermalHydraulics/boilingChannelEnergyBalance`` runs twoPhase on
the channel of ``heatedChannelEnergyBalance`` (1 m, 20 cells, zones entry,
heater and exit), with a structure volume fraction of 0.5 everywhere and a
``fixedPower`` heater of :math:`8 \times 10^7` W/m\ :sup:`3` of structure and
400 m\ :sup:`2`/m\ :sup:`3`, so that :math:`P = 2 \times 10^5` W. The liquid
(1000 kg/m\ :sup:`3`, :math:`c_p` = 4000 J/(kg K)) and the vapour
(100 kg/m\ :sup:`3`, 2000 J/(kg K)) have constant properties. Their references
(``Tref``, ``Href``, ``Hf``) give enthalpies near :math:`10^6` J/kg and
:math:`H_v(T_i) - H_l(T_i) = L`, with :math:`H = h + H_f`. All models are
constant: :math:`H_w = 2 \times 10^4` W/(m\ :sup:`2` K) with 80 % of the
heated surface in contact with the liquid, :math:`a_i` = 100
m\ :sup:`2`/m\ :sup:`3`, :math:`H^i_l = 10^5` and :math:`H^i_v = 10^4`
W/(m\ :sup:`2` K), and ``heatDriven`` ``conductionLimited`` at :math:`T_i` =
500 K with :math:`L = 10^6` J/kg and ``adjust true``. ``thermoResidualAlpha``
is 0 with the ``source`` mode. The energy equations have no continuity-error
term (``heContinuityErrorCompensationMode none``) and no :math:`dp/dt`, and
:math:`g` = 0. Both fluids enter at 1 m/s (interstitial): the liquid at
495 K, 5 K below :math:`T_i`, with saturated vapour at a normalised fraction
of 0.3. The vapour condenses in the entry and the liquid boils in the heater
and the exit. 2000 time steps of 0.01 s reach the steady state after about
8 s. Summed over the cells and the fluids, the energy equations give

.. math::

   E_\mathrm{out} - E_\mathrm{in} = P + Q_\mathrm{cond}

with :math:`E` the face values of ``alphaRhoPhi`` times
:math:`h_k(T_k) + H_{f,k}` at the inlet and the outlet. :math:`Q_\mathrm{cond}`
is the conduction through the inlet face, :math:`-5.3 \times 10^{-7}\,P`,
since condensation makes the first cell 1.3 K warmer than the inlet. The
balance closes within :math:`7.8 \times 10^{-14}\,P`. ``check.py`` also
compares:

* the vapour outflow minus the inflow with :math:`\sum \dot{m} V`;
* the mass flows in and out;
* :math:`\dot{m}` in each cell with
  :math:`a_i [H^i_l (T_l - T_i) + H^i_v (T_v - T_i)]/L`, with :math:`L`
  adjusted for the fluid that loses mass;
* the balance of the structure and :math:`T_i`.

All agree within :math:`2.6 \times 10^{-13}`; the tolerance,
:math:`10^{-10}`, is 100 times the largest deviation of the first runs. With
``adjust false`` the balance misses
:math:`\sum |\dot{m}|\,[h_d(T_i) - h_d]\,V = -8.5 \times 10^{-3}\,P`, with
:math:`d` the fluid that loses mass, and closes within
:math:`8.9 \times 10^{-13}\,P` when this term is added.

Two more runs have liquid alone at the inlet, as in the PSBT tutorials. To
pass the onset of boiling they need a relaxation factor of 0.01 on ``dmdt``
and ``massTransferSafetyFactor`` 0.4, which no longer act at the steady
state. Without them the run stops between 0.19 and 0.33 s: by a floating
point exception in the solution of ``h.vapour`` when no structure heat
reaches the vapour, by a negative vapour temperature otherwise (see
:ref:`userguide_thermalhydraulics_limitations`). In the nine cells without
vapour condensation is blocked, since there is no vapour to condense, and
the subcooled liquid receives no interfacial heat there (the interfacial
heat is reduced to what the phase change releases, see
:ref:`phaseChangeModel <phaseChangeModel>`): the balance closes within
:math:`3.6 \times 10^{-13}\,P`. Earlier versions, which applied the full
interfacial coefficients there, created :math:`0.34\,P` at their own
solution; with the full coefficients on the present fields the liquid
would receive :math:`0.85\,P`. With ``enthalpyStabilizationMode cutoff`` and
``thermoResidualAlpha`` :math:`10^{-2}` for the vapour, the heat the
structure gives to the vapour is lost where the normalised vapour fraction
is not above :math:`10^{-2}`: :math:`0.105\,P`, against :math:`0.106\,P`
estimated from the structure heat to the vapour in those cells. This value
is printed, with no tolerance.

-------------------------------------------------------------------------------

Two-phase correlations
----------------------

``verification/thermalHydraulics/twoPhaseCorrelations`` evaluates the
closures of twoPhase on prescribed fields. The channel has 30 cells of
0.1 m along :math:`x` with empty sides. Each cell is a cell zone with its
own ``Dh`` (5, 10 or 20 mm), ``volumeFraction`` (0.1, 0.3 or 0.5) and
``fixedTemperature`` wall. ``inputs.py`` writes the normalised vapour
fraction (0 to 1), the velocities of the two fluids, the temperatures and
the pressure (500 Pa to 25 MPa), so that every limit and switch of the
models has cells on both sides. One cell has the liquid at rest, one the
vapour at rest and one no slip. The fluids have constant properties,
water-like (density ratio 20) or sodium-like (density ratio 1520). With
``solveFluidMechanics`` and ``solveEnergy`` false, twoPhase still corrects
all the models in each outer iteration, so that one time step with one
outer iteration evaluates them once on the prescribed fields.
``writeAllFields`` adds the flow qualities and the Martinelli parameters
to the written fields. ``minKdFF`` is 0, so that the written interfacial
drag is that of the model. Each of the 16 runs has its own models file.
``check.py`` evaluates the published form of each correlation, written in
the script from the sources below, or the form given in the class
descriptor where the code departs from the source on purpose. It compares
that form with the written field in every cell:

.. list-table::
   :widths: 26 48 26
   :header-rows: 1

   * - Run: models
     - Reference
     - Largest relative difference
   * - ``SchillerNaumann``: drag, ``spherical`` area, Nusselt
       coefficients, no phase change
     - the form of OpenFOAM (``dragModel.C``, ``SchillerNaumann.C``) with
       the dispersed fraction not below the larger ``residualAlpha``;
       :math:`6 a_d/d` with ``cutoffAlpha``; Ranz-Marshall,
       :math:`Nu = 2 + 0.6\,Re^{1/2} Pr^{1/3}`; ``T.interface`` where the
       two interfacial heat fluxes cancel
     - :math:`4.3 \times 10^{-16}`, :math:`4.0 \times 10^{-16}`, 0, 0
   * - ``Bestion``, ``BestionTRACE``
     - TRACE theory manual eq. 4-15, 4-17, 4-31, 4-32 with the liquid
       continuous, :math:`P_s \ge 0.05`, upper limit ``maxProfileSlip``;
       :math:`P_s = 1`
     - :math:`4.6, 4.5 \times 10^{-16}`
   * - ``Wallis``
     - No and Kazimi (1983) eq. 5.2.5-16, 5.2.5-17 with the Wallis factor
       and a uniform film, the vapour continuous, in the 14 zones where
       ``Dh`` equals the drop diameter; the descriptor's form with the
       drop diameter in the other 16
     - :math:`4.0, 4.3 \times 10^{-16}`
   * - ``Autruffe``
     - Wilson and Kazimi (1980) eq. 5-33, lower limit 0.005
     - :math:`4.9 \times 10^{-16}`
   * - ``NoKazimi`` (sodium): drag, area, interfacial coefficient, phase
       change, ``Shah`` wall coefficient
     - drag: Chenu (2011) eq. 3.16 with the area of eq. 3.12; area: No and
       Kazimi Table 5.4; coefficient: Chenu eq. 3.22 with the Hertz-Knudsen
       coefficient of the descriptor; ``T.interface``: the descriptor's
       Browning-Potter fit; ``dmdt`` from the interfacial heat balance with
       the latent heat of Fink and Leibowitz (eq. 3); Shah: the
       descriptor's form
     - :math:`4.6 \times 10^{-16}`, 0, :math:`5.8 \times 10^{-16}`, 0,
       :math:`8.7 \times 10^{-16}`, 0
   * - ``LockhartMartinelli``, ``LottesFlinn``, each with ``vapourFloor``
       and ``filmBreakdown``
     - Chisholm's form with :math:`X_{tt}`, :math:`C` = 20;
       :math:`(1-\alpha)^{-2}` (TRACE eq. 4-174); the two-phase friction,
       the dryout friction and the drag of each fluid as in
       :ref:`twoPhaseDragMultiplierModel <twoPhaseDragMultiplierModel>`
     - :math:`Re`, qualities and :math:`X`: 0; ``KdTotU``, ``KdOtherU``
       and ``Kd``: :math:`1.6 \times 10^{-15}`
   * - ``KottowskiSavatteri``, ``Kaiser74``, ``Kaiser88``, ``ChenKalish``,
       ``LottesFlinnNguyen`` (sodium)
     - Kottowski and Savatteri (1984) eq. 20, 22; the forms quoted by
       Chenu, eq. 3.61, 3.60, 3.62 and 3.57-3.58 (original papers not
       read); :math:`X` held in [0.07, 30] by the code
     - :math:`7.8 \times 10^{-16}`
   * - ``Gorenflo``: wall coefficient, phase change with the TRACE
       saturation temperature
     - TRACE eq. 6-68, 6-69, 6-74 with a roughness of 1 µm; eq. 11-4 to
       11-8, 11-11, 11-17, 11-21; ``dmdt`` from the interfacial heat
       balance
     - 0, 0, :math:`2.8 \times 10^{-16}`

The checks also require cells on each side of every limit. The Bestion
profile-slip factor is below 0.05 in 3 cells, between 0.05 and 20 in 15
and above 20 in 10. The No-Kazimi coefficient is limited by its kinetic
term in 15 cells and by its conduction term in 15. Autruffe is at its
lower limit in 3 cells. The vapour floor of the multipliers acts in 8 to
12 cells, and the film of ``filmBreakdown`` is broken in 9. For the sodium
multipliers, :math:`X` is below 0.07 in 10 cells, between 0.07 and 30 in
10 and above 30 in 8. The cells also cover the five pressure ranges of
the TRACE saturation temperature and the three ranges of the Shah
constants. Other conventions differ from the written values by more than
:math:`10^{-3}`, so that the checks tell them apart:

* the dispersed fraction left out of Schiller-Naumann (99.9 %);
* the profile-slip factor limited from above at 0.05 (factor
  :math:`2.5 \times 10^4`);
* :math:`\rho_c` for :math:`\rho_v` (Bestion, Wallis, Autruffe,
  No-Kazimi);
* the No-Kazimi drag without the dryout factor (100 %);
* the printed kinetic coefficient :math:`\sqrt{M/(2\pi R)}` (factor 362);
* :math:`Pr = c_p` (99.99 %);
* the Shah coefficient with :math:`T_w - T_\mathrm{sat}` (factor 31) and
  with :math:`p_c` = 25.64 MPa (29 %);
* the Gorenflo coefficient with :math:`T_w - T` (factor 5.4);
* the Martinelli parameter without the rescaling to :math:`X_l X_v = 1`
  (factor 5.8).

The Browning-Potter fit differs from the vapour pressure of Fink and
Leibowitz (eq. 1, solved by bisection) by at most 0.605 K in the 12 cells
between 900 and 1400 K, as its descriptor states (bound 0.7 K). The inputs
at time 1 equal those at time 0 exactly. The tolerance :math:`10^{-10}` is
that of the single-phase case and was fixed before the run. The first run
gave at most :math:`1.6 \times 10^{-15}`, and 0 in 71 of the 118
comparisons. The phase-change runs use ``adjust false``, so that the
latent heat is that of the correlation. The friction multipliers are
checked with the liquid continuous; with the multiplier fluid dispersed the
code rescales its single-phase drag to ``Dh`` as it does for the other
fluid, which no run checks (see *Not covered by a test*).

-------------------------------------------------------------------------------

Validation cases
----------------

The cases are in
``tutorials/verificationAndValidation/validation/thermalHydraulics``. Each
case runs the solver and compares chosen quantities with measurements, with a
band for each quantity; it fails outside the band. The bands are wider than
the present differences, so that a change that degrades the agreement fails
the case. ``./Alltest --release`` runs them (they take minutes to hours) and
writes ``validationResults.md`` with the computed and measured values;
alone:

.. code-block:: bash

   cd tutorials/verificationAndValidation
   ./Allrun validation                                          # every case
   ./Allrun validation/thermalHydraulics/PSBT_testSeries1       # one case

* ``PSBT_testSeries1`` (:doc:`page
  </usersguide/tutorials/verificationAndValidation/validation/thermalHydraulics/PSBT_testSeries1>`):
  the void fraction of 12 of the 16 steady runs of test series 1 of the PSBT
  benchmark (PWR subchannel, 9.8 to 16.6 MPa; the four at 5.0 and 7.4 MPa
  are outside the liquid density fit of the tutorial) at the height of the
  measurement, as copies of the tutorial ``1D_PSBT_SC/Phase_Ex1_12223``.
  Bands: each error 0.20, mean error 0.05, sample standard deviation 0.08
  (measurement uncertainty 0.03). Present result: mean error -0.040,
  standard deviation 0.060 (run 1.2422 ends with the outlet cell in the
  state described in :ref:`userguide_thermalhydraulics_changes`, first time
  step of ``fixedPower``); 30 s with 12 runs at a time.
* ``2D_KNS37-L22`` (:doc:`page
  </usersguide/tutorials/verificationAndValidation/validation/thermalHydraulics/2D_KNS37-L22>`):
  sodium boiling with flow excursion in the 37-pin bundle of KNS-37. Bands:
  the normalised inlet flow 2, 4 and 6 s after the pump trip within 0.03
  (present differences below 0.006), the start of boiling within 0.5 s
  (6.11 s against 6.26 s) and the first inlet flow reversal within 0.5 s
  (9.35 to 9.39 s, between runs written with 6 and 17 digits, against
  9.49 s); 8 min.

* ``2D_FFTF`` (:doc:`page
  </usersguide/tutorials/verificationAndValidation/validation/thermalHydraulics/2D_FFTF>`):
  the LOFWOS-13 loss-of-flow test without scram of the FFTF, with point
  kinetics and the gas expansion modules. Bands: the total power within
  20 % (largest present difference -11.8 %), the net reactivity within
  0.25 $ (0.12 $, with the delayed-neutron fraction of the model) and the
  primary mass flow within 15 % (+10 %) at eight
  times in the first 280 s of the test; the flow at 120 s, near its
  measured minimum, is printed and not checked (+28 %); about 2 h on 5
  processors.

The computed values of ``2D_KNS37-L22`` are also stored in the long
regression set (``tests/regression/thermalHydraulics/kns37``), which detects
any change of its results. ``1D_PSBT_SC/Phase_Ex1_12223`` is run 1.2223 of
``PSBT_testSeries1``; the three Phase II tutorials of ``1D_PSBT_SC`` stay
among the tutorials, since the measured values of Phase II (DNB power,
position and time) are given only in figures of NEA/NSC/R(2015)7 (the
README of ``1D_PSBT_SC`` compares the DNB time of Exercise 3 with one).

-------------------------------------------------------------------------------

Unit tests
----------

``tests/unit/porousMediaModels/correlationHelpers`` (run by
``tests/Alltest``) tests the functions shared by the correlations: the blend
of the laminar and turbulent friction factors over the transition range
(``FSDragCoefficientModel::blendLaminarTurbulent``, with the Engel
constants, including the continuity at both ends of the range), the Nusselt
number of the power-law correlations
(``FSHeatTransferCoefficientModel::NusseltNumber``: Reynolds-Prandtl and
Peclet forms, a factor, ``coeff 0``) and the splitting of compound zone
names (``myOps::split``); 16 checks against values computed in Python.

``tests/unit/porousMediaModels/CachardFilm`` tests the vapour-film
thickness of the Cachard models (``CachardFilm.H``): for a tube, TRACE
eq. 6-149 and the inverse relation of the liquid core; for a rod bundle,
eq. 6-155 as printed in TRACE, with the square-lattice term
:math:`4/\pi\,(P/D)^2 - 1` of the PSBT lattice, which the code writes as
:math:`D_h/D`; void fractions outside [0, 1]; and the ``geometry`` entry
with its errors (unknown geometry, missing or zero ``pinDiameter``); 16
checks against values computed in Python.

``tests/unit/porousMediaModels/dryoutWallFriction`` tests the wall friction
of the two-phase friction multipliers at dryout (``dryoutWallFriction.H``,
``dryoutModel`` of :ref:`twoPhaseDragMultiplierModel
<twoPhaseDragMultiplierModel>`): the wetted fraction of ``filmBreakdown``,
:math:`\min(\tilde{\alpha}_m D_h/(4\delta_c), 1)`, including the
threshold of 0.98 void fraction for 25 micron and :math:`D_h` = 5 mm; the
split of ``filmBreakdown`` between the two-phase friction on the wetted
wall and the friction of the other fluid on the dry wall; the floor of
``vapourFloor`` at the friction of the other fluid alone, its switch-off
and, with a directional drag, its use of the norms of the tensors; 44
checks against values computed in Python.

-------------------------------------------------------------------------------

Test case of nuclearFuelFMU
---------------------------

``tutorials/fmuCases/nuclearFuelFMU``, in the ``--fmi`` list of
``tutorials/Alltest`` (it needs the build with the FMI coupling), tests
``nuclearFuelFMU`` with a Python fuel model in place of an FMU, on the
channel of ``heatedChannelEnergyBalance``: the power density and profile
sent, the energy balance of the liquid, :math:`T_s = T + q''/H` in every
heated cell and in the values sent, both inputs and the correction factor,
kriging and the polyharmonic spline, several zones, the fuel and cladding
temperatures received, a mesh with several cells in x-y, lattice positions,
one value per line, the power-off
criterion, the relaxation, restarts (also on another number of processors),
sampling points on cell faces, bad inputs, and parallel runs against serial
ones, in 36 runs and 307 checks (see its README). It is not a verification
case: it runs only with the FMI build.

-------------------------------------------------------------------------------

Not covered by a test
---------------------

* The energy equation beyond the steady balance of the heated channel and
  the heat-up of a ``fixedPower`` structure: the time derivative of the
  fluid energy, the internal energy as energy variable, the pressure work,
  variable properties and the passive structure.
* Power models: ``lumpedNuclearStructure`` with matrix diffusion
  (``kappaMatrix``, ``nodeMatrix``), its power-off and restarts;
  ``nuclearSteadyStatePebble`` with temperature-dependent conductivities and
  restarts (only by the regression case ``thermalHydraulics/powerModelChecks``,
  against a continuous run); ``heatedPin`` in a transient other than its
  power-off; ``fixedTemperature`` except its time profile; the coupling of
  ``nuclearFuelPin`` to the neutronics and its restarts;
  ``interpolatedNuclearFuelPin`` and the FMU models. The input checks of
  ``lumpedNuclearStructure``, ``nuclearSteadyStatePebble``,
  ``nuclearFuelPin`` and ``fixedTemperature`` are tested by the regression
  case ``thermalHydraulics/negativeInputs``; the first time step of
  ``lumpedNuclearStructure``, ``nuclearFuelPin`` and ``heatedPin`` (also on
  2 processors), the surface temperature of ``lumpedNuclearStructure`` at a
  fresh start and at a restart from 0 K, and a restart of
  ``nuclearSteadyStatePebble`` with temperature-dependent conductivities by
  ``thermalHydraulics/powerModelChecks`` (against the conditions stated
  there, not against an independent solution).
* The closed-volume correction with the Boussinesq equation of state.
* The drag models ``constant`` and ``byRegime``, the heat-transfer models
  ``byRegime`` and ``NusseltWallAndHfromFMU``, and these two-phase models:
  the sub-models of the boiling models (``multiRegimeBoiling*``: the
  Chen, COBRA-TF and Rezkallah-Sims factors, Basu, Saha-Zuber, the CHF
  look-up table, Groeneveld-Stewart, the Cachard models except their film
  thickness), which write no field of their own; the interfacial areas
  ``annular`` and ``Schor``; the fluid diameter models other than
  ``constant``; the latent-heat models ``water`` and
  ``fromThermophysicalProperties``; the saturation model ``water``; the
  contact partition ``linear``; the virtual mass; ``forcedConstant`` and the ``heatDriven`` modes other than
  ``conductionLimited``.
* twoPhase: the phase change with wall boiling between fluids of
  different densities in a transient, the friction multipliers with the
  multiplier fluid dispersed, and the effect of the interfacial drag and of the
  friction multipliers on the solution (``twoPhaseCorrelations`` checks
  their coefficients on prescribed fields). The regression cases ``tp*``
  run the two-phase options against stored values only.
* ``minKdFS`` and ``minMagU`` of ``PIMPLE``, ``localX`` and ``localZ``
  given not orthogonal, and the derivative of :math:`H` with respect to the
  wall temperature (power models with an implicit wall heat flux).
* The ranges of validity of the correlations: the code does not check them,
  and the case evaluates each formula over the whole range of
  :math:`Re` (e.g. Dittus-Boelter at :math:`Re` = 10).

See :ref:`userguide_thermalhydraulics_limitations`.
