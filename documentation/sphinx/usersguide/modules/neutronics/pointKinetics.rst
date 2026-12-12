.. _userguide_neutronics_pointKinetics:

Point kinetics
==============

The ``pointKinetics`` solver (class page
:ref:`pointKinetics <pointKineticNeutronics>`) computes the reactor power with
the point-kinetics equations and rescales the power-density, flux and
precursor fields of its region with the computed power. The reactivity is the
sum of the terms given in the block ``reactivityFeedback`` of *nuclearData*:
feedback terms, which depend on the change of a coupling field averaged over a
set of cell zones, and imposed reactivities. The model is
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
     - ``eigenvalueNeutronics`` (must be ``false``), ``liquidFuel``,
       ``externalSourceNeutronics``, ``initPrecursorsLiquidFuel``, ``ScNo``,
       ``ScNoTurbulent``;
       ``fastNeutrons`` for the flat feedback keywords; ``fluidRegionName``
       when *nuclearData* has none
       (:ref:`page <userguide_neutronics_neutronicsProperties>`)
   * - ``constant/<region>/nuclearData``
     - kinetic parameters, reactivity terms (block ``reactivityFeedback``,
       or the flat keywords of older versions), flux shape, liquid-fuel
       entries (`Keywords of nuclearData`_ below)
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
:math:`\rho` the total reactivity (next section). ``Beta`` and ``lambda`` must
have the same length (one entry per delayed group, :math:`K`), with
:math:`\lambda_k > 0` and :math:`\beta_k \ge 0`: otherwise the run stops at
start-up with an error naming the group. Empty lists (``Beta ()``, ``lambda
()``) give prompt kinetics, without delayed neutrons. At each call the system is
discretised with the implicit Euler scheme over the time step and solved as one
linear system of :math:`K+2` unknowns; :math:`S` takes its value at the end of
the time step. The total power is

.. math::

   P = P_f + P_\mathrm{decay}(t)

where :math:`P_\mathrm{decay}` is ``decayPowerTimeProfile`` (*reactorState*,
default 0).

Initial state of a new transient: :math:`P_f = P - P_\mathrm{decay}(t_0)`, with
:math:`P` = ``power`` of *reactorState*, which must be positive. :math:`P_f`
must be positive as well, since the fluxes are rescaled by its change: a
decay power equal to or larger than ``power`` (for example a decay table for
the whole core with ``power`` for a sector) stops the run at start-up. If
*reactorState* has no ``precursorPowers`` the precursors start at equilibrium,
:math:`C_k = \beta_k P_f / (\lambda_k \Lambda)`. A restart reads the state of
the interrupted run instead (see `Restart`_).

.. note::

   The implicit Euler step has no sub-stepping. When
   :math:`(\rho - \zeta - \beta)\,\Delta t/\Lambda` is above about 1 the
   step gives a negative power (example: with the 8-group ``Beta`` and
   ``lambda`` of the tutorial ``reactorCases/2D_FFTF``, :math:`\beta = 321`
   pcm, :math:`\Lambda = 10^{-6}` s, :math:`\rho = 1.1\beta` and
   :math:`\Delta t = 10^{-2}` s, one step from equilibrium gives
   :math:`P = -13.8 P_0`): the run then stops with an error that gives
   :math:`\rho`, :math:`\zeta`, :math:`\beta`, :math:`\Lambda`,
   :math:`\Delta t` and the bound :math:`\Lambda/(\rho - \zeta - \beta)`.
   Use time steps well below this bound for super-prompt-critical
   transients (``deltaT`` and ``maxDeltaT`` of *controlDict*).

-------------------------------------------------------------------------------

Reactivity
----------

.. math::

   \rho = \rho_\mathrm{eq} + \sum_j \rho_j

:math:`\rho_\mathrm{eq}` is the precursor-equilibrium reactivity of liquid fuel
(zero for solid fuel) and :math:`\rho_j` are the reactivity terms given in the
block ``reactivityFeedback`` of *nuclearData*, summed in the order written,
after the terms that the flat keywords of older inputs give (see
:ref:`userguide_neutronics_pointKinetics_flatKeywords`).
All reactivities are absolute (1 pcm = :math:`10^{-5}`). Each term is a
sub-dictionary named after the term, whose ``type`` selects the kind of term
(class pages :ref:`reactivityFeedback <reactivityFeedback>` and
:ref:`pointKineticsFeedback <pointKineticsFeedback>`):

.. code-block:: cpp

   reactivityFeedback
   {
       Doppler
       {
           type            dopplerFeedback;
           field           TFuel;
           zones           ( fuel );
           coefficient     5.0e-3;
           law             log;
       }
       TCool
       {
           type            linearFieldFeedback;
           field           TCool;
           coefficient     -2.0e-6;    // 1/K
       }
   }

.. list-table:: Types of reactivity terms
   :widths: 22 40 38
   :header-rows: 1

   * - ``type``
     - Reactivity
     - Keywords
   * - ``linearFieldFeedback``
     - :math:`\alpha\,(\bar{x} - x_\mathrm{ref})`
     - ``field``, ``zones``, ``coefficient``, ``referenceKey``
   * - ``dopplerFeedback``
     - :math:`-\alpha_D \ln(\bar{T} / T_\mathrm{ref})` (``law log``) or
       :math:`\alpha_D (\sqrt{\bar{T}} - \sqrt{T_\mathrm{ref}})`
       (``law sqrt``)
     - ``field``, ``zones``, ``coefficient``, ``law``, ``referenceKey``
   * - ``drivelineFeedback``
     - interpolated in ``reactivityMap`` at
       :math:`\Delta z = c_\mathrm{exp} (\bar{T} - T_\mathrm{ref})`
     - ``field``, ``zones``, ``expansionCoefficient``, ``reactivityMap``,
       ``referenceKey``
   * - ``GEMFeedback``
     - interpolated in ``reactivityMap`` at the sodium level of the gas
       expansion modules
     - ``reactivityMap``, ``sodiumLevelRef``, ``flowFaceZone``,
       ``fluidRegion``
   * - ``timeProfileReactivity``
     - value of ``timeProfile`` at the current time
     - ``timeProfile``

**Averages.** The terms of the first three types use the average of a field
of the neutronics region, weighted with the square of the one-group flux
:math:`\phi_1` (field ``oneGroupFlux``) over a mask :math:`m` of cell zones:

.. math::

   \bar{x} = \frac{\int_V \phi_1^2\,x\,m\,dV}{\int_V \phi_1^2\,m\,dV}

The flux-squared weighting approximates the importance weighting, exact for
one energy group; the solver prints a note on this at start-up. Point
kinetics changes only the amplitude of :math:`\phi_1`, which leaves the
normalised weights :math:`\phi_1^2 V_c / \int_V \phi_1^2\,m\,dV` of the
cells unchanged: they are computed at the first solve of the run and kept
(computed again at every solve if the mesh moves). Earlier versions computed
them again at every solve, so that the averages of unchanged fields varied in
their last digits with the amplitude (relative differences of the order of
:math:`10^{-14}`). ``zones``
lists cellZones of the neutronics mesh (all cells if absent or empty); every
name must be a cellZone, and :math:`\phi_1` must be non-zero somewhere in
them: a zone list where it is 0 in every cell (for example outside the zones
of ``initialOneGroupFluxByZone``) stops the run at the first solve with an
error naming the zones and the terms. ``field`` is a field that neutronics creates
(``TFuel``, ``TClad``, ``TCool``, ``rhoCool``, ``TStruct``, ``TStructMech``,
filled by the mappings of ``regionsDict``) or a new name. The term creates the
field of a new name when the start time has a file of this name (the field is
read from it) or when a mapping of ``regionsDict`` into the neutronics region
lists the name in ``targetFields`` (the field is 0 until the first mapping);
the field is written with the other fields, and is dimensionless unless its
file gives dimensions. Any other name stops the run with the list of the
fields of the region, so that a misspelled name does not give a field of
zeros. The log says ``Reactivity term <name>: field <field> created in region
<region>``, followed by ``read from time <time>`` or ``0 at the start`` and by
the source region of the mapping. Example, a void fraction mapped from the
fluid region:

.. code-block:: cpp

   // nuclearData
   void
   {
       type            linearFieldFeedback;
       field           alphaVoid;
       coefficient     -2.0e-3;
   }

   // regionsDict, mappings into the neutronics region
   neutroRegion
   {
       fluidRegion
       {
           sourceFields    ( T thermo:rho alpha.vapour );
           targetFields    ( TCool rhoCool alphaVoid );
       }
   }

**Keywords of the terms.**

.. list-table::
   :widths: 24 16 18 42
   :header-rows: 1

   * - Keyword
     - Type
     - Default
     - Meaning
   * - ``type``
     - word
     - required
     - kind of term (table above)
   * - ``field``
     - word
     - required
     - averaged field of the neutronics region
   * - ``zones``
     - list of words
     - all cells
     - cellZones of the average
   * - ``coefficient``
     - scalar
     - required
     - ``linearFieldFeedback``: :math:`\alpha` [1/(unit of the field)];
       ``dopplerFeedback``: :math:`\alpha_D` [-] (log) or
       [K\ :sup:`-1/2`] (sqrt)
   * - ``law``
     - word
     - required
     - ``dopplerFeedback``: ``log`` (fast spectrum; a positive
       :math:`\alpha_D` gives negative feedback) or ``sqrt`` (thermal
       spectrum; :math:`\alpha_D` negative for negative feedback)
   * - ``referenceKey``
     - word
     - ``<name>Ref``
     - entry of *reactorState* that holds the reference average
   * - ``expansionCoefficient``
     - scalar
     - required
     - ``drivelineFeedback``: :math:`c_\mathrm{exp}` [m/K]
   * - ``reactivityMap``
     - list of (scalar scalar)
     - empty (0)
     - ``drivelineFeedback``: (:math:`\Delta z` [m], reactivity [-]);
       ``GEMFeedback``: (level [m], reactivity [-])
   * - ``sodiumLevelRef``
     - scalar
     - required with GEM
     - ``GEMFeedback``: :math:`L_\mathrm{ref}` [m]
   * - ``flowFaceZone``
     - word
     - required with GEM
     - ``GEMFeedback``: faceZone of the fluid region
   * - ``fluidRegion``
     - word
     - ``fluidRegion``
     - ``GEMFeedback``: fluid region of ``flowFaceZone``
   * - ``timeProfile``
     - time profile
     - absent (0)
     - ``timeProfileReactivity``: reactivity [-] as a function of time

**Reference values.** At the first time step of every run, the reference
:math:`x_\mathrm{ref}` of each term that averages a field is read from the
entry ``referenceKey`` of *reactorState* if present, otherwise set to the
current average, and written to *reactorState*. A restart therefore keeps the
references of the original transient, and a value written by hand imposes a
reference. Terms that share a ``referenceKey`` must average the same field over
the same zones, otherwise the run stops at start-up (a restart would read one
value for both): a Doppler term and a fuel-temperature term on the same zones
can share ``TFuelRef``. A Doppler term with a non-zero coefficient needs a
positive reference temperature, for both laws: a reference of 0 K (for
example the average of a ``TFuel`` that no mapping fills before the first
solve) stops the run with an error naming the entry of *reactorState*.

**Driveline.** :math:`\Delta z = c_\mathrm{exp} (\bar{T} - T_\mathrm{ref})`
[m] is the expansion of the control-rod driveline, :math:`\bar{T}` the average
of ``field`` (usually ``TStruct``) over the zones of the driveline. The
reactivity is interpolated linearly in ``reactivityMap``, a list of
(:math:`\Delta z` [m], reactivity [-]) pairs in ascending or descending order
of :math:`\Delta z`. Outside the map the reactivity is that of the nearest end
(as for GEM), so give a map that covers the expected expansion range. With
fewer than two pairs the driveline reactivity is 0.

**Gas expansion modules (GEM).** Active when ``reactivityMap`` has two or more
pairs; a case has at most one active GEM term (checked at start-up). The flow
through the face zone ``flowFaceZone`` of the fluid region ``fluidRegion`` is
divided by its value at the start of the transient, :math:`F_r`. The flow is
taken from the face flux ``phi`` of that region, which its solver creates
(``onePhase``, ``twoPhase``): a region without ``phi`` stops the run with an
error at the first solve. The sodium
level in the modules is

.. math::

   L = \frac{265 - 539504 / (2440.13 + (100 F_r)^2)}{100} - L_\mathrm{ref}
   \quad \text{[m]}

with :math:`L_\mathrm{ref}` = ``sodiumLevelRef`` [m]. This correlation is the
one of the FFTF modules and is not configurable. The reactivity is
interpolated in ``reactivityMap``, a list of (level [m], reactivity [-]) pairs
in strictly descending order of level (checked at start-up), and held at the
end values outside the map. The reference flow is written to *reactorState*
as ``GEMReferencePhi``; a reference flow of 0 (a face zone that no flow
crosses) stops the run with an error. The flow is the sum of the face flux
``phi`` over the faces of the zone, with the sign of the zone orientation, in
the unit of ``phi``: kg/s with rhoPimpleFoam, m3/s with onePhase,
onePhaseLegacy, twoPhase and compressibleInterFoam. Earlier versions multiplied
each face flux by the face area, so that the flow fraction also depended on how
the flow was distributed over faces of different size; in the 2D_FFTF tutorial,
whose zone faces differ in area by a factor 25, the flow fraction changes by at
most 2.1e-4 with the fix, the GEM reactivity by at most 0.085 pcm and the power
by at most 0.016 %. These versions wrote the area-weighted reference flow as
``GEMReferenceFlow``, which is not read: a restart that finds it without
``GEMReferencePhi`` stops with an error naming both keys, since the old value
cannot be converted without the face fluxes at the start of the transient.
Restart such a transient from its steady state.

**Imposed reactivities.** A ``timeProfileReactivity`` term gives an absolute
reactivity as a function of time (any ``Function1`` type, or ``fmi`` for a
value received from an FMU; see :ref:`timeProfile <timeProfile>`). Example,
57.7 pcm inserted at :math:`t = 0`:

.. code-block:: cpp

   externalReactivity
   {
       type            timeProfileReactivity;
       timeProfile
       {
           type        table;
           table       table
           (
               ( 0   5.767131e-4 )
           );
       }
   }

**Time profiles.** The entries ``timeProfile`` of these terms,
``decayPowerTimeProfile`` (*reactorState*) and
``externalSourceModulationTimeProfile`` (*externalSource*) share one format
(class :ref:`timeProfile <timeProfile>`):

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

.. _userguide_neutronics_pointKinetics_flatKeywords:

Flat keywords of older versions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Cases written before the block keep working: the solver builds the same
terms from the flat keywords of *nuclearData* (function
``addFlatKeywordTerms`` of :ref:`pointKineticsFeedback
<pointKineticsFeedback>`), in this order, which is also their order in the
sum:

.. list-table::
   :widths: 17 21 34 15 13
   :header-rows: 1

   * - Term
     - ``type``
     - Flat keywords
     - Zone list
     - Reference
   * - ``externalReactivity``
     - ``timeProfileReactivity``
     - ``externalReactivityTimeProfile``
     -
     -
   * - ``Doppler``
     - ``dopplerFeedback``
     - ``feedbackCoeffDoppler``; law from ``fastNeutrons``
       (*neutronicsProperties*: ``true`` log, ``false`` sqrt); field
       ``TFuel``
     - ``fuelFeedbackZones``
     - ``TFuelRef``
   * - ``TFuel``, ``TClad``
     - ``linearFieldFeedback``
     - ``feedbackCoeffTFuel``, ``feedbackCoeffTClad`` (1/K)
     - ``fuelFeedbackZones``
     - ``<name>Ref``
   * - ``TCool``, ``rhoCool``
     - ``linearFieldFeedback``
     - ``feedbackCoeffTCool`` (1/K), ``feedbackCoeffRhoCool``
       (m\ :sup:`3`/kg)
     - ``coolFeedbackZones``
     - ``<name>Ref``
   * - ``TStruct``
     - ``linearFieldFeedback``
     - ``feedbackCoeffTStruct`` (1/K)
     - ``structFeedbackZones``
     - ``TStructRef``
   * - ``TStructMech``
     - ``linearFieldFeedback``
     - ``feedbackCoeffTStructMech`` (1/K)
     - ``structMechFeedbackZones``
     - ``TStructMechRef``
   * - ``driveline``
     - ``drivelineFeedback``
     - ``absoluteDrivelineExpansionCoeff`` (m/K),
       ``controlRodReactivityMap``; field ``TStruct``
     - ``drivelineFeedbackZones``
     - ``TDrivelineRef``
   * - ``GEM``
     - ``GEMFeedback``
     - ``GEMReactivityMap``, ``GEMSodiumLevelRef``, ``GEMFlowFaceZone``;
       ``fluidRegionName`` (*nuclearData*, else *neutronicsProperties*,
       default ``fluidRegion``)
     -
     -
   * - ``boronReactivity``
     - ``timeProfileReactivity``
     - ``boronReactivityTimeProfile``
     -
     -

Each term reads the values of the flat keywords exactly, so a case gives the
same results with the flat keywords and with the equivalent block: the terms
above in this order, with their keywords and values, and ``referenceKey
TFuelRef`` for ``Doppler`` and ``TDrivelineRef`` for ``driveline``, so that
*reactorState* keeps its entries. A term with no flat keyword (no profile, no
GEM map) can be left out of the block. With ``DebugSwitches {
reactivityFeedback 1; }`` in ``system/controlDict`` the log prints the block
equivalent to the flat keywords of a case, with 17 significant digits, so that
the printed block gives the values of the flat keywords exactly.

Without the block, the coefficients ``feedbackCoeff<...>`` and
``absoluteDrivelineExpansionCoeff`` and ``fastNeutrons`` are required. When
*nuclearData* has the block:

* the flat keywords are optional: an absent coefficient is 0, and
  ``fastNeutrons`` defaults to ``true`` when ``feedbackCoeffDoppler`` is
  absent;
* the terms that the block defines (by name) are not built from the flat
  keywords, and a flat keyword that only such terms would read stops the run,
  so that a term is not given twice;
* the terms built from the flat keywords come first in the sum, then the terms
  of the block; the ``Doppler`` term of the flat keywords keeps ``referenceKey
  TFuelRef``, so a ``TFuel`` term of the block must average ``TFuel`` over the
  zones of ``fuelFeedbackZones`` (all cells without it) or have another
  ``referenceKey``, otherwise the run stops at start-up;
* a term of the block named as a term of the table must have its ``type``,
  since the log prints it on the line of that term.

The coolant zone list of the flat keywords is ``coolFeedbackZones``. An
entry ``coolantFeedbackZones`` in *nuclearData* (written in earlier versions
of the tutorials ``2D_FFTF``, ``1D_MSR_pointKinetics`` and
``1D_thermalMSR_pointKinetics`` and of this guide) stops the run at start-up
with an error that names ``coolFeedbackZones`` and the ``zones`` of the
``TCool`` and ``rhoCool`` terms, with or without the block. Earlier versions
ignored it without a message and averaged the coolant temperature and density
over the whole mesh. In ``2D_FFTF``, whose coolant zones ``DRI_GPL DRI_IFU
DRI_OFU`` hold 17.8 % of the volume, the coolant density reactivity after 2 s
of a shortened transient is 0.17 pcm with the whole mesh and 0.39 pcm with the
zones.

-------------------------------------------------------------------------------

External source (subcritical systems)
-------------------------------------

With ``externalSourceNeutronics true`` (*neutronicsProperties*) the source
power :math:`S` enters the power equation, with solid and with liquid fuel.
``externalSourceMode`` (*externalSource*) must be ``transient`` or
``powerMonitoring``; any other value, including a missing entry, stops the
run.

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
  recorded power history (the power at the end of each time step, recorded
  at the time it refers to; the end value beyond its last entry).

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
source; ``ksrc`` is used only when the external source is active. A
non-zero ``subcriticalIndex`` with ``externalSourceNeutronics false``
makes the reactor subcritical without a source, for solid and liquid fuel,
and the solver prints a warning at start-up that names both keys.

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

The fields are rescaled with the computed powers:

* ``powerDensity`` and ``secondaryPowerDensity`` by :math:`P/P^*`, after
  each solve;
* each field listed in ``updatePowerFields`` by :math:`P/P^*`, after each
  solve;
* ``flux<g>`` and ``oneGroupFlux`` by :math:`P_f / P_f^*`, in the time steps
  that are written;
* ``prec<k>`` (solid fuel, if read from the start time) by
  :math:`C_k / C_k^*`, the ratio for the precursor power of
  delayed group :math:`k`, in the time steps that are written. When the
  number of ``prec<k>`` fields differs from
  the number of entries of ``Beta`` a warning at start-up says so: the fields
  beyond the delayed groups are not rescaled, and the group structure of the
  spatial run that wrote the fields should match that of ``Beta``.

The starred values are the powers of the previous solve: at the first solve
of a time step the powers at its beginning, at a later solve of the same step
(``picardLoop``, ``picardLoopNoFluid``, FMU iterations) those of the solve
before. After the last solve of a step the fields correspond to its powers,
however many times the step was solved.

``flux<g>``, ``oneGroupFlux`` and ``prec<k>`` are output only: the ratios of
the solves between two write times are multiplied into one factor per field
and applied in the written time step, so that the written files carry the
powers of *reactorState* and a restart reads them consistently. Between write
times these fields keep the amplitude of the last write time or of the start:
a function object or a mapping to another region that reads them there sees
that amplitude (``powerDensity`` follows the power at every solve). Earlier
versions multiplied them at every solve (the 24 group fluxes and
``oneGroupFlux`` of 2D_FFTF at each time step); the written values differ
from those of earlier versions in the last digits.
Earlier versions divided by the powers at the beginning of the step at every
solve, so that the rescaling compounded over the solves of a step (the power
density of the shortened 2D_FFTF test was 0.51 % above the point-kinetics
power after 2 s). Runs that solve point kinetics once per time step were not
affected: a ``Level_0`` coupling without loop, or a loop that converges at its
first sweep, as in the full 2D_FFTF tutorial (one solve in each of its 15,646
transient time steps).

``powerDensity`` and ``secondaryPowerDensity`` are read from the start time or
mapped in from another region. ``power`` in *reactorState* is the total power
of the domain; it equals the volume integral of ``fuelFraction`` times
``powerDensity`` plus ``secondaryPowerVolumeFraction`` times
``secondaryPowerDensity`` (the second term is 0 with
``fractionToSecondaryPower`` 0), the fractions being those of the spatial
solver that produced the fields. The ``power`` written by
the eigenvalue run satisfies this relation (see
:ref:`neutronics_the-reactorstate-dictionary`). ``updatePowerFields`` rescales
a field of another region, for example the power density of the fluid region
when no mapping is used:

.. code-block:: cpp

   updatePowerFields
   {
       fluidRegion    powerDensityStructure;
       fuelRegion     (Q lhgr);
   }

One entry per region, with one field name or a list of field names; a second
entry for the same region replaces the first, so list all the fields of a
region in one entry.

-------------------------------------------------------------------------------

Liquid fuel
-----------

With ``liquidFuel true`` the precursors are transported with the fuel. The
solver reads the mapped fields ``U`` [m/s], ``alpha`` (fuel volume fraction),
``nut`` [m\ :sup:`2`/s] and ``rhoCool`` [kg/m\ :sup:`3`], and the fluid face flux
``alphaPhi``. For each group :math:`k` it solves for the precursor power density
per unit fuel volume :math:`\tilde{C}_k` [W/m\ :sup:`3`] (field
``precPKStar<k>``; ``precPK<k>`` :math:`= \alpha \tilde{C}_k`), with the
operator, face flux and diffusivity that the spatial solvers use for the
precursor densities (:ref:`userguide_neutronics_formulation`):

.. math::

   \frac{\partial (\alpha \tilde{C}_k)}{\partial t}
   + \lambda_k\,\alpha \tilde{C}_k
   + \nabla \cdot (\varphi\,\tilde{C}_k)
   - \tilde{C}_k \left( \frac{\partial \alpha}{\partial t} + \nabla \cdot \varphi \right)
   - \nabla \cdot \left( \alpha_f\,D_{C,f}\,\nabla \tilde{C}_k \right)
   = m_\mathrm{fuel}\,\psi\,\frac{\beta_k\,P_f}{\Lambda}

* :math:`\varphi`: face flux of the fuel. The conservative flux ``alphaPhi``
  of the fluid region is copied face by face when the fluid region has this
  field and the fluid mesh is identical to the neutronics mesh: the same
  cells, internal faces joining the same cells, boundary patches with the
  same names and faces (the types may differ, such as ``wall`` in the fluid
  region and ``patch`` in the neutronics region, as in the 2D_MSFR meshes),
  and cell centres within :math:`10^{-6}` times the cube root of the cell
  volume. A patch that is ``empty`` in one region only gets no fuel flux
  through its faces (one log line names it). In a parallel run this holds
  only when the two regions are decomposed in the same way, and the choice
  is the same on every processor: if the meshes differ on one processor, all
  processors use the interpolated flux. Otherwise :math:`\varphi` is
  interpolated from the mapped ``U`` and ``alpha``, which is in general not
  divergence-free on the neutronics mesh. The choice is made at the first
  solve of the run and logged once (a line starting with
  ``updatePrecursorFlux:``, with the first difference found when the flux is
  interpolated). The fluid region is
  named by ``fluidRegionName`` in *nuclearData* (or, when *nuclearData* has
  none, in *neutronicsProperties*; default ``fluidRegion``). The GEM term of
  the flat keywords uses the same region; when both dictionaries give a name
  and the names differ, the one of *nuclearData* is used and a warning is
  printed.
* The term :math:`-\tilde{C}_k(\partial\alpha/\partial t + \nabla\cdot\varphi)`
  is zero for a conservative flux and removes the spurious source of a
  non-conservative one; it also removes any dilution by thermal expansion of
  the fuel.
* :math:`D_C = \nu_t/\mathrm{Sc}_t + \mu/(\rho_\mathrm{cool}\,\mathrm{Sc})`
  [m\ :sup:`2`/s], with :math:`\nu_t` the field ``nut`` [m\ :sup:`2`/s],
  :math:`\mu` the field ``mu`` [kg/(m s)], :math:`\mathrm{Sc}_t` =
  ``ScNoTurbulent`` and :math:`\mathrm{Sc}` = ``ScNo`` (*neutronicsProperties*,
  default 1 each), as in the spatial solvers
  (:ref:`userguide_neutronics_formulation`). ``nut`` is the turbulent
  kinematic viscosity of the fluid region when the mappings of
  ``regionsDict`` list it (``1D_MSR_pointKinetics``), else 0 (the laminar
  ``1D_thermalMSR_pointKinetics``); a mapping into ``alphat``, the field of
  earlier versions, stops the run at start-up. ``mu`` is mapped from the fluid
  region when the mappings of ``regionsDict`` list it, as in both liquid-fuel
  tutorials; otherwise it is the value of ``mu`` in *nuclearData* (default 0).
  The subscript :math:`f` denotes the linear interpolation to the faces, so
  precursors diffuse only through the fuel.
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
   = \frac{\rho - \zeta - \beta}{\Lambda}\,P_f + \sum_k \lambda_k W_k
     + \frac{S}{\Lambda}

with the subcritical index :math:`\zeta` and the source power :math:`S` of
the external source, as for solid fuel. At the start :math:`S = \zeta P_f`,
so the initial state stays steady (subcritical with :math:`\zeta > 0`, held
by the source) with the same :math:`\rho_\mathrm{eq}`.

The precursor equations and the power equation are iterated until the largest
initial residual of the precursor equations is below
``neutronIterationResidual`` or ``maxNeutronIterations`` iterations are done
(*fvSolution*, sub-dictionary ``neutronTransport``, defaults :math:`10^{-5}` and
10). The first solve that reaches the limit with the residual above the
tolerance prints a warning, each later one (each sweep of a coupling loop
that reaches it) a line ``Liquid-fuel point kinetics: maxNeutronIterations
<n> reached at time <t>, residual <r>``. A ``neutronIterationResidual``
below the tolerance of the solver of ``precPKStar<k>`` (*fvSolution*,
``solvers``) cannot be reached: a linear solve whose initial residual is
below that tolerance does no iteration, so the residual stays above
``neutronIterationResidual`` until the limit. The largest initial residual of
the iterations is the residual of the solver in the coupling loops of
``regionsDict`` (``picardLoop``); with solid fuel the solver returns 0.

The effective delayed fraction with recirculation is
:math:`\beta_\mathrm{LF} = \Lambda \sum_k \lambda_k W_k / P_{f,\mathrm{old}}`.
The precursor-equilibrium reactivity
:math:`\rho_\mathrm{eq} = \beta - \beta_\mathrm{LF}` makes the initial state
critical; it is computed when the precursors are initialised and stored in
*reactorState* as ``precEquilibriumReactivity``.

**Initialisation.** With ``initPrecursorsLiquidFuel true``
(*neutronicsProperties*), the first solve of the run computes the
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
steps). It runs once, at the first solve of the run: in a coupling loop the
other calls of the first time step do not repeat it. Run it once with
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

   Known defect: where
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
``powerRecord`` (external source), ``GEMReferencePhi`` (GEM). The presence of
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

The lines ``-> extReactivity`` to ``-> Boron``, ``-> GEM`` and ``TFuel = ``
to ``driveline (T, exp) = `` belong to the terms named ``externalReactivity``,
``Doppler``, ``TFuel``, ``TClad``, ``TCool``, ``rhoCool``, ``TStruct``,
``TStructMech``, ``driveline``, ``GEM`` and ``boronReactivity``, whether given
in the block or by the flat keywords; a term absent from both is built from
the flat keywords with value 0. Every other term of the block adds a
line after ``-> Boron`` with its reactivity and, depending on its type, the
average and the reference of its field, the driveline expansion or the GEM
level:

.. code-block:: text

       -> term void: -8.89 pcm, average 681.76, reference 659.55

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
   * - ``reactivityFeedback``
     - dictionary
     - absent
     - \-
     - reactivity terms (`Reactivity`_); cases without it use the flat
       keywords (`Flat keywords of older versions`_)
   * - ``fuelZones``
     - list of words
     - all cells
     - \-
     - liquid fuel: zones that produce precursors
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
     - dictionary ``{ <region> <field>; }`` or ``{ <region> (<fields>); }``
     - absent
     - \-
     - fields of other regions rescaled by :math:`P/P_\mathrm{old}`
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
     - liquid fuel: region whose ``alphaPhi`` is copied; GEM of the flat
       keywords: region whose ``phi`` gives the flow (read here first, then
       from *neutronicsProperties*)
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

Keyword found in some inputs that no code reads: ``externalReactivityNameFromFMU``
(use a ``timeProfileReactivity`` term with ``timeProfile { type fmi;
nameFromFMU <port>; }``; a warning at start-up names it).
``coolantFeedbackZones`` stops the run (see the flat keywords above).

Example (sodium-cooled fast reactor, values of the tutorial
``reactorCases/2D_FFTF`` without its GEM term; the zero coolant-temperature
and ``TStructMech`` terms are left out):

.. code-block:: cpp

   promptGenerationTime 5.0e-7;
   Beta   ( 6.15e-5 5.66e-4 2.18e-4 4.67e-4 1.04e-3 3.48e-4 3.50e-4 1.58e-4 );
   lambda ( 1.25e-2 2.83e-2 4.25e-2 1.33e-1 2.92e-1 6.66e-1 1.63 3.55 );

   reactivityFeedback
   {
       Doppler
       {
           type            dopplerFeedback;
           field           TFuel;
           zones           ( DRI_IFU DRI_OFU );
           coefficient     5.0e-3;
           law             log;
           referenceKey    TFuelRef;   // shared with TFuel
       }
       TFuel
       {
           type            linearFieldFeedback;
           field           TFuel;
           zones           ( DRI_IFU DRI_OFU );
           coefficient     -4.0e-6;    // 1/K
       }
       TClad
       {
           type            linearFieldFeedback;
           field           TClad;
           zones           ( DRI_IFU DRI_OFU );
           coefficient     -1.0e-6;    // 1/K
       }
       rhoCool
       {
           type            linearFieldFeedback;
           field           rhoCool;
           zones           ( DRI_GPL DRI_IFU DRI_OFU );
           coefficient     1.5e-5;     // m3/kg
       }
       TStruct
       {
           type            linearFieldFeedback;
           field           TStruct;
           zones           ( DRI_GPL DRI_IFU DRI_OFU );
           coefficient     -1.0e-5;    // 1/K
       }
       driveline
       {
           type                    drivelineFeedback;
           field                   TStruct;
           zones                   ( DRI_GPL );
           expansionCoefficient    7.0e-5;     // m/K
           referenceKey            TDrivelineRef;
           reactivityMap           // driveline expansion [m], reactivity [-]
           (
               ( -0.1113   1000e-5 )
               ( -0.0613    600e-5 )
               ( -0.0113    100e-5 )
               (  0           0    )
               (  0.0387   -400e-5 )
               (  0.0887  -1000e-5 )
               (  0.1387  -1600e-5 )
           );
       }
   }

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
