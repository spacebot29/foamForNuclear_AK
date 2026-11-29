.. _userguide_neutronics_pointKinetics:

Point kinetics
==============

The ``pointKinetics`` solver (class page
:ref:`pointKinetics <pointKineticNeutronics>`) computes the reactor power with
the point-kinetics equations and rescales the power-density, flux and
precursor fields of its region with the computed power. The reactivity is the
sum of feedback terms, each a coefficient times the change of a coupling field
averaged over a set of cell zones, and of imposed reactivities. The model is
described in :ref:`Radman et al. (2022) <RADMAN2022108891>`; the liquid-fuel
extension in :ref:`Mattioli et al. (2021) <MATTIOLI>`; the external source in
:ref:`Guilbaud et al. (2024) <GUILBAUD202310490>`.

The solver works in transient mode only: ``eigenvalueNeutronics true`` stops
the run with ``pointKinetics model incompatible with eigenvalueNeutronics``. It
builds no cross-section object: the *nuclearData* states of the spatial solvers
are not read. A typical case first computes the power distribution with a
spatial solver (eigenvalue mode, coupled to the thermal-hydraulics), then
restarts from that time with ``pointKinetics`` selected in
``system/regionsDict``.

-------------------------------------------------------------------------------

Input files
-----------

.. list-table::
   :widths: 35 65
   :header-rows: 1

   * - File
     - Entries read by ``pointKinetics``
   * - ``constant/<region>/neutronicsProperties``
     - ``fastNeutrons`` (required), ``eigenvalueNeutronics`` (must be
       ``false``), ``liquidFuel``, ``externalSourceNeutronics``,
       ``initPrecursorsLiquidFuel``, ``ScNo``, ``fluidRegionName``
       (:ref:`page <userguide_neutronics_neutronicsProperties>`)
   * - ``constant/<region>/nuclearData``
     - kinetic parameters, feedback coefficients and zones, reactivity maps
       and profiles, flux shape, liquid-fuel entries (`Keywords of
       nuclearData`_ below)
   * - ``<time>/uniform/reactorState``
     - ``power`` (required), ``precursorPowers``, ``decayPowerTimeProfile``,
       ``ksrc``, ``subcriticalIndex``, feedback references and restart state
       (:ref:`page <neutronics_the-reactorstate-dictionary>`)
   * - ``constant/<region>/externalSource``
     - ``externalSourceMode``, ``externalSourceModulationTimeProfile``,
       ``modulationFactor``, ``powerModulationDelay``, ``nuSource``,
       ``beamEnergy`` (:ref:`page <userguide_neutronics_externalSource>`)
   * - ``system/<region>/fvSolution``
     - liquid fuel only: sub-dictionary ``neutronTransport``
       (``neutronIterationResidual``, ``maxNeutronIterations``) and solver
       entries for ``precPKStar<k>``
       (:ref:`page <userguide_neutronics_numerics>`)
   * - ``system/<region>/fvSchemes``
     - liquid fuel only: ``div(phi_,precStar_)`` and the default schemes
   * - ``0/<region>/...``
     - optional fields: ``powerDensity``, ``secondaryPowerDensity``,
       ``flux<g>``, ``oneGroupFlux``, ``prec<k>``, ``defaultPrec``,
       ``precPKStar<k>``, ``initOneGroupFlux``
       (:ref:`page <userguide_neutronics_initialAndBC>`)

-------------------------------------------------------------------------------

Equations, solid fuel
---------------------

The unknowns are the fission power :math:`P_f` [W], the precursor powers
:math:`C_k` [W] (precursor inventory expressed so that :math:`\lambda_k C_k` is
the rate of delayed contribution to :math:`dP_f/dt`) and the source power
:math:`S` [W]:

.. math::

   \frac{dP_f}{dt} = \frac{\rho - \zeta - \beta}{\Lambda}\,P_f
                   + \sum_k \lambda_k C_k + \frac{S}{\Lambda},
   \qquad
   \frac{dC_k}{dt} = \frac{\beta_k}{\Lambda}\,P_f - \lambda_k C_k

with :math:`\Lambda` = ``promptGenerationTime`` [s], :math:`\beta_k` =
``Beta``, :math:`\beta = \sum_k \beta_k`, :math:`\lambda_k` = ``lambda``
[1/s], :math:`\zeta` = ``subcriticalIndex`` (*reactorState*, default 0) and
:math:`\rho` the total reactivity (next section). At each call the system is
discretised with the implicit Euler scheme over the time step and solved as one
linear system of :math:`K+2` unknowns; :math:`S` takes its value at the end of
the time step. The total power is

.. math::

   P = P_f + P_\mathrm{decay}(t)

where :math:`P_\mathrm{decay}` is ``decayPowerTimeProfile`` (*reactorState*,
default 0).

Initial state of a new transient: :math:`P_f = P - P_\mathrm{decay}(t_0)`, with
:math:`P` = ``power`` of *reactorState*, which must be positive. If
*reactorState* has no ``precursorPowers`` the precursors start at equilibrium,
:math:`C_k = \beta_k P_f / (\lambda_k \Lambda)`. A restart reads the state of
the interrupted run instead (see `Restart`_).

.. note::

   The implicit Euler system is solved without a positivity check. When
   :math:`(\rho - \zeta - \beta)\,\Delta t/\Lambda > 1` the computed power can
   be negative (example: with the 8-group ``Beta`` and ``lambda`` of the
   tutorial ``reactorCases/2D_FFTF``, :math:`\beta = 321` pcm,
   :math:`\Lambda = 10^{-6}` s, :math:`\rho = 1.1\beta` and
   :math:`\Delta t = 10^{-2}` s, one step from equilibrium gives
   :math:`P = -13.8 P_0`). Use time steps
   below :math:`\Lambda/(\rho - \zeta - \beta)` for super-prompt-critical
   transients. ``Beta`` and ``lambda`` must have the same length and positive
   entries; the code does not check them.

-------------------------------------------------------------------------------

Reactivity
----------

.. math::

   \rho = \rho_\mathrm{eq} + \rho_\mathrm{ext}(t) + \rho_D
        + \sum_x \alpha_x\,(\bar{x} - x_\mathrm{ref})
        + \rho_\mathrm{dl}\big(\alpha_\mathrm{dl}\,(\bar{T}_\mathrm{dl} - T_\mathrm{dl,ref})\big)
        + \rho_\mathrm{GEM} + \rho_B(t)

:math:`\rho_\mathrm{eq}` is the precursor-equilibrium reactivity of liquid fuel
(zero for solid fuel), :math:`\rho_\mathrm{ext}` and :math:`\rho_B` the
reactivities imposed by ``externalReactivityTimeProfile`` and
``boronReactivityTimeProfile``, :math:`\rho_\mathrm{dl}` the driveline
reactivity and :math:`\rho_\mathrm{GEM}` the reactivity of the gas expansion
modules. All reactivities are absolute (1 pcm = :math:`10^{-5}`).

Each averaged quantity is weighted with the square of the one-group flux
:math:`\phi_1` (field ``oneGroupFlux``) over a mask :math:`m` of cell zones:

.. math::

   \bar{x} = \frac{\int_V \phi_1^2\,x\,m\,dV}{\int_V \phi_1^2\,m\,dV}

The flux-squared weighting approximates the importance weighting, exact for
one energy group; the solver prints a note on this at start-up.

.. list-table:: Feedback terms
   :widths: 16 24 12 16 18 14
   :header-rows: 1

   * - Term
     - Coefficient
     - Unit
     - Field averaged
     - Zone list (mask)
     - Reference
   * - Doppler
     - ``feedbackCoeffDoppler``
     - see below
     - ``TFuel``
     - ``fuelFeedbackZones``
     - ``TFuelRef``
   * - Fuel temperature
     - ``feedbackCoeffTFuel``
     - 1/K
     - ``TFuel``
     - ``fuelFeedbackZones``
     - ``TFuelRef``
   * - Cladding temperature
     - ``feedbackCoeffTClad``
     - 1/K
     - ``TClad``
     - ``fuelFeedbackZones``
     - ``TCladRef``
   * - Coolant temperature
     - ``feedbackCoeffTCool``
     - 1/K
     - ``TCool``
     - ``coolFeedbackZones``
     - ``TCoolRef``
   * - Coolant density
     - ``feedbackCoeffRhoCool``
     - m\ :sup:`3`/kg
     - ``rhoCool``
     - ``coolFeedbackZones``
     - ``rhoCoolRef``
   * - Structure temperature
     - ``feedbackCoeffTStruct``
     - 1/K
     - ``TStruct``
     - ``structFeedbackZones``
     - ``TStructRef``
   * - Structure temperature for mechanical expansion
     - ``feedbackCoeffTStructMech``
     - 1/K
     - ``TStructMech``
     - ``structMechFeedbackZones``
     - ``TStructMechRef``
   * - Driveline expansion
     - ``absoluteDrivelineExpansionCoeff`` and ``controlRodReactivityMap``
     - m/K; (m, -)
     - ``TStruct``
     - ``drivelineFeedbackZones``
     - ``TDrivelineRef``

The Doppler law is selected by ``fastNeutrons`` (*neutronicsProperties*,
required):

* ``fastNeutrons true``:
  :math:`\rho_D = -\alpha_D \ln(\bar{T}_F / T_{F,\mathrm{ref}})`,
  :math:`\alpha_D` dimensionless; a positive coefficient gives negative
  feedback.
* ``fastNeutrons false``:
  :math:`\rho_D = \alpha_D (\sqrt{\bar{T}_F} - \sqrt{T_{F,\mathrm{ref}}})`,
  :math:`\alpha_D` in K\ :sup:`-1/2`; the coefficient must be negative for
  negative feedback.

The log labels the Doppler line ``Doppler (fast)`` for both laws.

A zone list absent from *nuclearData* (or empty) selects all cells of the
region. Every name in a list must be a cellZone of the neutronics mesh.

.. note::

   Known defect: the coolant zone list is read under the keyword
   ``coolFeedbackZones``. The keyword ``coolantFeedbackZones``, used in some
   tutorials and in earlier versions of this guide, is ignored without a
   message, and the coolant terms are then averaged over the whole mesh.

**Reference values.** At the first time step of every run, each reference
:math:`x_\mathrm{ref}` is read from *reactorState* (``TFuelRef``,
``TCladRef``, ``TCoolRef``, ``rhoCoolRef``, ``TStructRef``,
``TStructMechRef``, ``TDrivelineRef``) if present, otherwise set to the
current average, and written to *reactorState*. A restart therefore keeps the
references of the original transient. A value written by hand imposes a
reference.

**Driveline.** The driveline expansion is
:math:`\Delta z = \alpha_\mathrm{dl} (\bar{T}_\mathrm{dl} -
T_\mathrm{dl,ref})` [m], with :math:`\alpha_\mathrm{dl}` =
``absoluteDrivelineExpansionCoeff`` [m/K] and :math:`\bar{T}_\mathrm{dl}` the
average of ``TStruct`` over ``drivelineFeedbackZones``. The reactivity is
interpolated linearly in ``controlRodReactivityMap``, a list of
(:math:`\Delta z` [m], reactivity [-]) pairs in ascending or descending order
of :math:`\Delta z`. With fewer than two pairs the driveline reactivity is 0.

.. note::

   Known defect: outside the range of ``controlRodReactivityMap`` the driveline
   reactivity is 0; the end values of the map are not extended. Give a map
   that covers the expected expansion range.

**Gas expansion modules (GEM).** Active when ``GEMReactivityMap`` has two or
more pairs. The flow through the face zone ``GEMFlowFaceZone`` of the fluid
region (named by ``fluidRegionName`` in *neutronicsProperties*, default
``fluidRegion``) is divided by its value at the start of the transient,
:math:`F_r`. The sodium level in the modules is

.. math::

   L = \frac{265 - 539504 / (2440.13 + (100 F_r)^2)}{100} - L_\mathrm{ref}
   \quad \text{[m]}

with :math:`L_\mathrm{ref}` = ``GEMSodiumLevelRef`` [m]. This correlation is
the one of the FFTF modules and is not configurable. The reactivity is
interpolated in ``GEMReactivityMap``, a list of (level [m], reactivity [-])
pairs in strictly descending order of level (checked at start-up), and held
at the end values outside the map. The reference flow is written to
*reactorState* as ``GEMReferenceFlow``. The flow is computed as the sum over
the faces of the fluid face flux multiplied by the face area; for a uniform
face size this is proportional to the flow.

**Imposed reactivities.** ``externalReactivityTimeProfile`` and
``boronReactivityTimeProfile`` are time profiles of absolute reactivity (any
``Function1`` type, or ``fmi`` for a value received from an FMU; see
:ref:`timeProfile <timeProfile>`). Example, 57.7 pcm inserted at
:math:`t = 0`:

.. code-block:: cpp

   externalReactivityTimeProfile
   {
       type        table;
       table       table
       (
           ( 0   5.767131e-4 )
       );
   }

**Time profiles.** The entries ``externalReactivityTimeProfile``,
``boronReactivityTimeProfile`` (*nuclearData*), ``decayPowerTimeProfile``
(*reactorState*) and ``externalSourceModulationTimeProfile``
(*externalSource*) share one format (class :ref:`timeProfile <timeProfile>`):

.. list-table::
   :widths: 22 18 60
   :header-rows: 1

   * - Keyword
     - Default
     - Meaning
   * - ``type``
     - required
     - any ``Function1`` type (``table``, ``constant``, ...) with its own
       entries, or ``fmi`` for a value received from an FMU
   * - ``startTime``
     - 0
     - [s] the function is evaluated at :math:`t -` ``startTime``
   * - ``nameFromFMU``
     - required with ``fmi``
     - name of the FMU input; without it the profile is invalid and ignored
       without a message
   * - ``initialValue``
     - 0
     - with ``fmi``: value used before the first exchange with the FMU

An absent profile gives 0 (reactivities, decay power) or 1 (source
modulation).

-------------------------------------------------------------------------------

External source (subcritical systems)
-------------------------------------

With ``externalSourceNeutronics true`` (*neutronicsProperties*) and solid fuel,
the source power :math:`S` enters the power equation. ``externalSourceMode``
(*externalSource*) must be ``transient`` or ``powerMonitoring``; any other
value, including a missing entry, stops the run.

The subcriticality comes from *reactorState*: ``ksrc`` (source multiplication
factor) or ``subcriticalIndex`` :math:`\zeta`. If only one of them is given,
the other is computed with :math:`\zeta = (1 - k_\mathrm{src})/k_\mathrm{src}`.
The source power of the initial steady state is
:math:`S_\mathrm{ref} = \zeta\,P_f`; with :math:`\zeta = 0` there is no
source. During the transient :math:`S = S_\mathrm{ref}\,m`, where the
modulation :math:`m` (initially 1) is

* ``transient``: the value of ``externalSourceModulationTimeProfile`` at the
  current time (unchanged if the profile is absent);
* ``powerMonitoring``: updated once per time step to keep the power at the
  target power :math:`P_t` (the initial power),
  :math:`m \leftarrow m\,[1 + k_m (P_t - P(t - \tau))/P_t\,\Delta t]`, with
  :math:`k_m` = ``modulationFactor`` [1/s] and :math:`\tau` =
  ``powerModulationDelay`` [s]; :math:`P(t-\tau)` is interpolated in the
  recorded power history.

The beam power and current are diagnostics computed from :math:`S` with the
intrinsic gain :math:`G = E_f\,\nu_s / (\nu_f\,E_b)`, where :math:`E_f` =
``energyPerFission`` [J] and :math:`\nu_f` = ``nuFission`` [-] (*nuclearData*),
:math:`\nu_s` = ``nuSource`` [neutrons per source particle] and :math:`E_b` =
``beamEnergy`` [J per source particle] (*externalSource*): beam power
:math:`S/G` [W], beam current :math:`S/(G E_b)` source particles per second,
printed in A. The beam lines are printed whenever the external source is
active; their values are non-zero only when all four values are positive (a
negative value stops the run).

``subcriticalIndex`` enters the power equation even without an external
source; ``ksrc`` is used only when the external source is active.

.. note::

   Known defects: in ``powerMonitoring`` mode the power history is recorded
   one step late, so the effective delay is :math:`\tau + \Delta t`. With
   ``liquidFuel true`` the power equation leaves out the external source and
   :math:`\zeta`; the solver still requires a valid ``externalSourceMode``
   when ``externalSourceNeutronics`` is ``true``, and the log still prints the
   source power and beam lines, which then do not describe the solution.

-------------------------------------------------------------------------------

Flux shape and field rescaling
------------------------------

The flux shape is used for the feedback weighting and, for liquid fuel, for the
precursor source. It is set at start-up:

1. if the start time contains ``flux0``, ``flux1``, ... these fields are read
   (all consecutive indices found) and ``oneGroupFlux`` is their sum, except on
   a restart that provides ``oneGroupFlux``;
2. otherwise ``energyGroups`` fields ``flux<g>`` (default 1) are created, each
   equal to ``oneGroupFlux``/``energyGroups``, where ``oneGroupFlux`` is set
   from ``initialOneGroupFluxByZone`` if *nuclearData* contains it (value of
   each zone [1/(m\ :sup:`2` s)], 0 in the other cells; not on a restart that
   provides ``oneGroupFlux``), and is otherwise read from the start time or
   uniform (1 /(m\ :sup:`2` s)).

After each solve the fields are rescaled:

* ``flux<g>`` and ``oneGroupFlux`` by :math:`P_f / P_{f,\mathrm{old}}`;
* ``powerDensity`` and ``secondaryPowerDensity`` by :math:`P/P_\mathrm{old}`;
* ``prec<k>`` (solid fuel, if read from the start time) by
  :math:`C_k / C_{k,\mathrm{old}}`;
* each field listed in ``updatePowerFields`` by :math:`P/P_\mathrm{old}`.

The ``old`` values are those at the beginning of the time step.
``powerDensity`` and ``secondaryPowerDensity`` are read from the start time or
mapped in from another region. ``power`` in *reactorState* is the total power
of the domain; with ``fractionToSecondaryPower`` 0 it equals the volume
integral of ``fuelFraction`` times ``powerDensity``, ``fuelFraction`` being
that of the spatial solver that produced the field. The ``power`` written by
the eigenvalue run satisfies this relation (see
:ref:`neutronics_the-reactorstate-dictionary`). ``updatePowerFields`` rescales
a field of another region, for example the power density of the fluid region
when no mapping is used:

.. code-block:: cpp

   updatePowerFields
   {
       fluidRegion    powerDensityStructure;
   }

One field per region: a second entry for the same region replaces the first.

.. note::

   Known defect: when ``pointKinetics`` is called more than once per time step
   (inside a coupling loop of ``regionsDict``, or with an FMU loop), each call
   rescales the fields again by the ratio to the beginning of the step, so the
   rescaling compounds (shortened 2D_FFTF test: +0.51 % drift of the fields
   in 2 s). The
   ``prec<k>`` fields are rescaled with the ratio of precursor group k, so their
   number must not exceed the number of entries of ``Beta``.

-------------------------------------------------------------------------------

Liquid fuel
-----------

With ``liquidFuel true`` the precursors are transported with the fuel. The
solver reads the mapped fields ``U`` [m/s], ``alpha`` (fuel volume fraction),
``alphat`` [kg/(m s)] and ``rhoCool`` [kg/m\ :sup:`3`], and the fluid face flux
``alphaPhi``. For each group :math:`k` it solves for the precursor power density
per unit fuel volume :math:`\tilde{C}_k` [W/m\ :sup:`3`] (field
``precPKStar<k>``; ``precPK<k>`` :math:`= \alpha \tilde{C}_k`):

.. math::

   \frac{\partial (\alpha \tilde{C}_k)}{\partial t}
   + \lambda_k\,\alpha \tilde{C}_k
   + \nabla \cdot (\varphi\,\tilde{C}_k)
   - \tilde{C}_k \left( \frac{\partial \alpha}{\partial t} + \nabla \cdot \varphi \right)
   - \nabla \cdot \left( \alpha_f\,D_{C,f}\,\nabla \tilde{C}_k \right)
   = m_\mathrm{fuel}\,\psi\,\frac{\beta_k\,P_f}{\Lambda}

* :math:`\varphi`: face flux of the fuel. The conservative flux ``alphaPhi``
  of the fluid region is copied when the fluid region has this field, the
  fluid mesh has no more cells and no more internal faces than the
  neutronics mesh, and the total volume of the fluid mesh equals the volume of
  the first :math:`N_\mathrm{fluid}` cells of the neutronics mesh within a
  relative :math:`10^{-6}`. Internal faces are then copied by index and
  boundary patches by name, where the two patches have the same number of
  faces. These conditions hold when the first cells and internal faces of the
  neutronics mesh are the fluid mesh, with the same numbering; the numbering
  itself is not checked. Otherwise :math:`\varphi` is interpolated from the
  mapped ``U`` and ``alpha``, which is in general not divergence-free on the
  neutronics mesh. The log reports the choice (lines starting with
  ``updatePrecursorFlux:``). The fluid region is named by
  ``fluidRegionName`` in *nuclearData* (default ``fluidRegion``).
* The term :math:`-\tilde{C}_k(\partial\alpha/\partial t + \nabla\cdot\varphi)`
  is zero for a conservative flux and removes the spurious source of a
  non-conservative one; it also removes any dilution by thermal expansion of
  the fuel.
* :math:`D_C = (\alpha_t + \mu/\mathrm{Sc})/\rho_\mathrm{cool}` [m\ :sup:`2`/s],
  with :math:`\alpha_t` the field ``alphat``, :math:`\mu` the field ``mu``
  [kg/(m s)] and :math:`\mathrm{Sc}` = ``ScNo`` (*neutronicsProperties*,
  default 1). ``mu`` is mapped from the fluid region when the mappings of
  ``regionsDict`` list it, as in both liquid-fuel tutorials; otherwise it is
  the value of ``mu`` in *nuclearData* (default 0). The subscript :math:`f`
  denotes the linear interpolation to the faces, so precursors diffuse only
  through the fuel.
* :math:`\psi`: the flux shape ``initOneGroupFlux`` (the ``oneGroupFlux`` at
  the start of the transient) divided by its volume integral [1/m\ :sup:`3`].
* :math:`m_\mathrm{fuel}`: mask of the zones listed in ``fuelZones`` (all cells
  if absent). Cells outside these zones (graphite, piping) produce no
  precursors.

The weighted precursor powers are
:math:`W_k = \int_V \psi\,\alpha\tilde{C}_k\,dV \,/ \int_V m_\mathrm{fuel}\,\psi^2\,dV`
[W] and the power equation is

.. math::

   \frac{P_f - P_{f,\mathrm{old}}}{\Delta t}
   = \frac{\rho - \beta}{\Lambda}\,P_f + \sum_k \lambda_k W_k

The precursor equations and the power equation are iterated until the largest
initial residual of the precursor equations is below
``neutronIterationResidual`` or ``maxNeutronIterations`` iterations are done
(*fvSolution*, sub-dictionary ``neutronTransport``, defaults :math:`10^{-5}` and
10). No warning is printed when the limit is reached.

The effective delayed fraction with recirculation is
:math:`\beta_\mathrm{LF} = \Lambda \sum_k \lambda_k W_k / P_{f,\mathrm{old}}`.
The precursor-equilibrium reactivity
:math:`\rho_\mathrm{eq} = \beta - \beta_\mathrm{LF}` makes the initial state
critical; it is computed when the precursors are initialised and stored in
*reactorState* as ``precEquilibriumReactivity``.

**Initialisation.** With ``initPrecursorsLiquidFuel true``
(*neutronicsProperties*), the first time step of the run computes the
equilibrium precursor distribution (the equation above without time
derivative, with the current :math:`P_f`), then :math:`\rho_\mathrm{eq}`:

* ``pseudoTimeSteps`` = 0 (default) for all groups: one direct steady solve
  per group (log: ``Using standard steady-state solver for precursor
  initialization``);
* otherwise, for group :math:`k`, :math:`N_k` backward-Euler pseudo-time steps
  of size :math:`\Delta\tau_k` [s], each followed by the relaxation
  :math:`\tilde{C}_k \leftarrow \omega_k \tilde{C}_k + (1-\omega_k)
  \tilde{C}_{k,\mathrm{old}}`. The march converges when
  :math:`N_k \Delta\tau_k \gg 1/\lambda_k`; for :math:`1/\lambda_k = 80` s,
  100 steps of 10 s are enough. The log prints the relative change of the last
  step per group (``Final residuals by precursor group``).

When at least one group has :math:`N_k > 0`, the groups with :math:`N_k = 0`
are not solved: they keep their initial value (log: ``group <k>: not solved
(pseudoTimeSteps = 0)``), and :math:`\rho_\mathrm{eq}` is computed with them.
``pseudoTimeStepsList (100 100 0 0 0 0)`` therefore leaves four of six groups
at their initial value. When any group uses the pseudo-time march, give every
group a positive :math:`N_k`.

:math:`N_k`, :math:`\Delta\tau_k` and :math:`\omega_k` come from
``pseudoTimeSteps`` (default 0), ``pseudoTimeStepSize`` (default 1 s) and
``pseudoTimeRelaxation`` (default 1), which apply to all groups, or from the
lists ``pseudoTimeStepsList``, ``pseudoTimeStepSizeList`` and
``pseudoTimeRelaxationList`` (one value per group; a shorter list is completed
with the scalar value). A list given under ``pseudoTimeSteps``,
``pseudoTimeStepSize`` or ``pseudoTimeRelaxation`` stops the run. A converged
pseudo-time march and the direct solve give the same distribution; the direct
solve can be ill-conditioned for slow flows or large diffusion coefficients,
where the march is preferable.

The direct initialisation costs one solve of the precursor equation per group,
the pseudo-time march :math:`\sum_k N_k` solves (600 for six groups of 100
steps). Run it once with
``initPrecursorsLiquidFuel true``; the written time then contains
``precPKStar<k>``, ``initOneGroupFlux`` and, in *reactorState*,
``precEquilibriumReactivity`` and the feedback references. Restart the
transients from that time with ``initPrecursorsLiquidFuel false``. If
``precEquilibriumReactivity`` is missing and the flag is ``false``, the solver
warns and starts from a non-critical state (:math:`\rho_\mathrm{eq} = 0`).

**Schemes.** The convection term uses the scheme ``div(phi_,precStar_)``. Use
``Gauss upwind``: with the implicit continuity correction it keeps the matrix
diagonally dominant. Without an entry the ``default`` divergence scheme is
used.

.. note::

   Known defects: inside a coupling loop the initialisation is repeated at
   every call of the first time step, which biases :math:`\rho_\mathrm{eq}`;
   the copy of ``alphaPhi`` checks the cell and face counts and the volume of
   the first cells, the numbering is not checked, and in parallel each
   processor decides alone; ``fluidRegionName`` is read from *nuclearData* for
   the precursor flux and from *neutronicsProperties* for the GEM flow. Where
   ``rhoCool`` is not mapped (default :math:`10^{-15}` kg/m\ :sup:`3`),
   :math:`D_C` is :math:`\rho/10^{-15}` times too large, with :math:`\rho` the
   actual fuel density (:math:`4 \times 10^{18}` for a salt of
   4100 kg/m\ :sup:`3`): map ``rhoCool`` on every fuel cell. The spatial
   solvers compute :math:`D_C` in the same way.

-------------------------------------------------------------------------------

Restart
-------

At every solve the solver writes to *reactorState* the state needed to continue
the transient: ``power``, ``fissionPower``, ``precursorPowers`` (solid fuel),
the feedback references, ``precEquilibriumReactivity`` (liquid fuel),
``powerTarget``, ``externalSourcePowerRef``, ``externalSourceModulation`` and
``powerRecord`` (external source), ``GEMReferenceFlow`` (GEM). The presence of
``fissionPower`` marks a restart state: the solver then reads these entries
instead of recomputing them, and prints
``pointKinetics: restart state read from reactorState: (...)``.

To continue an interrupted transient, restart from its last written time. To
start a new transient from a written time, delete ``fissionPower`` and the
other restart entries and keep ``power`` (delete also ``precursorPowers`` for
an equilibrium start, and the feedback references to take the current
averages). The entries are written with ``writePrecision`` significant digits:
with ``writePrecision 17`` a restart reproduces the state exactly. The full
list is on the page :ref:`neutronics_the-reactorstate-dictionary`.

-------------------------------------------------------------------------------

Log output
----------

After each solve the solver prints a block that several tutorial scripts and
the Python API parse; the labels and spacing are kept stable:

.. code-block:: text

   pointKinetics:
       totalPower = 1e+09 W
       -> fission = 9.3e+08 W
       -> decay   = 7e+07 W
       totalReactivity   = 12.3 pcm
       -> extReactivity  = 57.7 pcm
       -> Doppler (fast) = -20.1 pcm
       -> TFuel          = 0 pcm
       -> TClad          = 0 pcm
       -> TCool          = -1.2 pcm
       -> rhoCool        = -3.4 pcm
       -> TStruct        = -10.6 pcm
       -> TStructMech    = 0 pcm
       -> driveline      = -10.1 pcm
       -> Boron          = 0 pcm
       TFuel = 1250 K
       TClad = 800 K
       TCool = 720 K
       rhoCool = 850 kg/m3
       TStruct = 710 K
       TStructMech = 700 K
       driveline (T, exp) = 710 K, 0.0001 m

The values above are illustrative. With an external source the block adds
``-> subcriticalIdx`` [pcm], ``extSrcPower`` [W], ``extSrcBeamPower`` [W],
``extSrcBeamIntensity`` [A] and ``extSrcModulation``; with liquid fuel
``Initial reactivity loss due to delayed neutron precursors movement`` and
``Estimated Beta including DNP recirculation`` [pcm]; with GEM
``-> GEM`` [pcm] and ``GEMSodiumLevel`` [m]. Liquid fuel also prints
``Beta[pcm]``, ``liquidFuelBeta[pcm]`` and ``precEquilibriumReactivity[pcm]``
at each solve.

-------------------------------------------------------------------------------

Keywords of nuclearData
-----------------------

The point-kinetics *nuclearData* has no ``states`` or ``zones``. Required
entries have no default; a missing one stops the run.

.. list-table::
   :widths: 30 17 15 13 25
   :header-rows: 1

   * - Keyword
     - Type
     - Default
     - Unit
     - Notes
   * - ``promptGenerationTime``
     - scalar
     - required
     - s
     - :math:`\Lambda > 0` (checked)
   * - ``Beta``
     - list
     - required
     - \-
     - one entry per precursor group
   * - ``lambda``
     - list
     - required
     - 1/s
     - same length as ``Beta``
   * - ``feedbackCoeffDoppler``
     - scalar
     - required
     - \- (fast law), K\ :sup:`-1/2` (thermal law)
     - law set by ``fastNeutrons``
   * - ``feedbackCoeffTFuel``, ``feedbackCoeffTClad``, ``feedbackCoeffTCool``,
       ``feedbackCoeffTStruct``, ``feedbackCoeffTStructMech``
     - scalar
     - required
     - 1/K
     - give 0 to disable a term
   * - ``feedbackCoeffRhoCool``
     - scalar
     - required
     - m\ :sup:`3`/kg
     -
   * - ``absoluteDrivelineExpansionCoeff``
     - scalar
     - required
     - m/K
     -
   * - ``controlRodReactivityMap``
     - list of (scalar scalar)
     - empty (0)
     - m, \-
     - driveline expansion, reactivity
   * - ``fuelFeedbackZones``, ``coolFeedbackZones``, ``structFeedbackZones``,
       ``structMechFeedbackZones``, ``drivelineFeedbackZones``
     - list of words
     - all cells
     - \-
     - cellZone names
   * - ``fuelZones``
     - list of words
     - all cells
     - \-
     - liquid fuel: zones that produce precursors
   * - ``externalReactivityTimeProfile``, ``boronReactivityTimeProfile``
     - time profile
     - absent (0)
     - \-
     - :ref:`timeProfile <timeProfile>`
   * - ``GEMReactivityMap``
     - list of (scalar scalar)
     - empty (no GEM)
     - m, \-
     - level, reactivity; descending level
   * - ``GEMSodiumLevelRef``
     - scalar
     - required with GEM
     - m
     -
   * - ``GEMFlowFaceZone``
     - word
     - required with GEM
     - \-
     - faceZone of the fluid region
   * - ``initialOneGroupFluxByZone``
     - dictionary ``{ <zone> <value>; }``
     - absent
     - 1/(m\ :sup:`2` s)
     - used only without ``flux<g>`` files
   * - ``energyGroups``
     - integer
     - 1
     - \-
     - number of ``flux<g>`` created without ``flux<g>`` files
   * - ``nuFission``
     - scalar
     - 0
     - \-
     - neutrons per fission (beam diagnostics)
   * - ``energyPerFission``
     - scalar
     - 0
     - J
     - beam diagnostics
   * - ``updatePowerFields``
     - dictionary ``{ <region> <field>; }``
     - absent
     - \-
     - one field per region
   * - ``mu``
     - dimensioned scalar
     - 0
     - kg/(m s)
     - liquid fuel: initial value of the field ``mu``, replaced by a mapping
       of ``mu`` when ``regionsDict`` has one; give the dimensions,
       ``mu [1 -1 -1 0 0 0 0] 0.01;``
   * - ``fluidRegionName``
     - word
     - ``fluidRegion``
     - \-
     - liquid fuel: region whose ``alphaPhi`` is copied
   * - ``pseudoTimeSteps``
     - integer
     - 0
     - \-
     - liquid-fuel initialisation
   * - ``pseudoTimeStepSize``
     - scalar
     - 1
     - s
     - liquid-fuel initialisation
   * - ``pseudoTimeRelaxation``
     - scalar
     - 1
     - \-
     - liquid-fuel initialisation
   * - ``pseudoTimeStepsList``, ``pseudoTimeStepSizeList``,
       ``pseudoTimeRelaxationList``
     - lists
     - scalar values
     - \-, s, \-
     - one entry per precursor group

Keywords found in some inputs that no code reads: ``coolantFeedbackZones``
(use ``coolFeedbackZones``) and ``externalReactivityNameFromFMU`` (use
``externalReactivityTimeProfile { type fmi; nameFromFMU <port>; }``).

Example (sodium-cooled fast reactor, values of the tutorial
``reactorCases/2D_FFTF`` without its GEM entries, with the coolant zones under
the keyword that the code reads):

.. code-block:: cpp

   promptGenerationTime 5.0e-7;
   Beta   ( 6.15e-5 5.66e-4 2.18e-4 4.67e-4 1.04e-3 3.48e-4 3.50e-4 1.58e-4 );
   lambda ( 1.25e-2 2.83e-2 4.25e-2 1.33e-1 2.92e-1 6.66e-1 1.63 3.55 );

   feedbackCoeffDoppler            5.0e-3;    // fastNeutrons true
   feedbackCoeffTFuel              -4.0e-6;   // 1/K
   feedbackCoeffTClad              -1.0e-6;   // 1/K
   feedbackCoeffTCool              0;
   feedbackCoeffRhoCool            1.5e-5;    // m3/kg
   feedbackCoeffTStruct            -1.0e-5;   // 1/K
   feedbackCoeffTStructMech        0;
   absoluteDrivelineExpansionCoeff 7.0e-5;    // m/K

   fuelFeedbackZones       ( DRI_IFU DRI_OFU );
   coolFeedbackZones       ( DRI_GPL DRI_IFU DRI_OFU );
   structFeedbackZones     ( DRI_GPL DRI_IFU DRI_OFU );
   drivelineFeedbackZones  ( DRI_GPL );

   controlRodReactivityMap      // driveline expansion [m], reactivity [-]
   (
       ( -0.1113   1000e-5 )
       ( -0.0613    600e-5 )
       ( -0.0113    100e-5 )
       (  0           0    )
       (  0.0387   -400e-5 )
       (  0.0887  -1000e-5 )
       (  0.1387  -1600e-5 )
   );

Complete inputs: tutorials
``featureCases/2D_onePhaseAndPointKineticsCoupling``,
``reactorCases/2D_FFTF`` and ``reactorCases/3D_KIWI-B-4E`` (solid fuel; KIWI
after an SP3 steady state),
``featureCases/2D_onePhaseAndSubcriticalPointKineticsCoupling`` (external
source), ``reactorCases/1D_MSR_pointKinetics`` and
``reactorCases/1D_thermalMSR_pointKinetics`` (liquid fuel). The *fvSchemes*
of the two liquid-fuel tutorials have no ``div(phi_,precStar_)`` entry, so
their precursor convection uses the default ``Gauss linear`` instead of the
``Gauss upwind`` recommended above.
