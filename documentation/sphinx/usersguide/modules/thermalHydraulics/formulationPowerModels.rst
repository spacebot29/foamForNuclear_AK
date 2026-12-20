.. _userguide_thermalhydraulics_powerModels:

Power models of the structure
=============================

This page gives the equations of the power models of the porous-medium
structure as the code solves them, the power each model reads and the
volume it refers to, the coupling to the fluid and to the neutronics, and
what a restart reads. The models are selected by the ``powerModel``
sub-dictionary of a zone of *structureProperties* (see
:ref:`modules_thermalHydraulics_porousMedium_structureProperties`) and are
the same for onePhase and twoPhase. The entries of each model, with units
and defaults, are on its page (list on the page
:ref:`powerModel <powerModel>`). File names refer to
*src/porousMediaModels/phaseModels/structureModels/* (``structure.C`` and
``powerModels/<model>/<model>.C``).

.. list-table::
   :widths: 28 72
   :header-rows: 1

   * - Model
     - Structure and method
   * - :ref:`fixedPower <fixedPower>`
     - one temperature per cell with a heat capacity and a given power
       density; implicit Euler, optional Newton step on the wall heat flux
   * - :ref:`fixedTemperature <fixedTemperature>`
     - given surface temperature, constant or scaled by a time profile
   * - :ref:`heatedPin <heatedPin>`
     - cylinder with a given power density; radial conduction in finite
       volumes, implicit Euler
   * - :ref:`nuclearFuelPin <nuclearFuelPin>`
     - fuel, gap and cladding heated by the power of the neutronics; radial
       conduction in finite volumes, implicit Euler
   * - :ref:`lumpedNuclearStructure <lumpedNuclearStructure>`
     - network of nodes joined by conductances, heated by the power of the
       neutronics; implicit Euler
   * - :ref:`nuclearSteadyStatePebble <nuclearSteadyStatePebble>`
     - pebble and TRISO particles heated by the power of the neutronics;
       steady conduction in closed form, no heat capacity
   * - :ref:`interpolatedNuclearFuelPin <interpolatedNuclearFuelPin>`
     - surface temperature from a heat-flux field that the model does not
       compute; no heat capacity
   * - :ref:`fixedTemperatureFMU <fixedTemperatureFMU>`
     - surface temperature received from an FMU (built with ``--fmi``)
   * - :ref:`nuclearFuelFMU <nuclearFuelFMU>`
     - pins computed by FMUs, which return the heat flux or the stored
       power (built with ``--fmi``)

-------------------------------------------------------------------------------

Notation
--------

.. list-table::
   :widths: 18 52 14 16
   :header-rows: 1

   * - Symbol
     - Meaning
     - Unit
     - Field or keyword
   * - :math:`\alpha`
     - volume fraction of the power model
     - \-
     - ``volumeFraction``; ``alpha.powerModel``
   * - :math:`a`
     - heated area per unit cell volume
     - 1/m
     - ``volumetricArea``; ``volumetricArea.powerModel``
   * - :math:`H`, :math:`H_j`
     - heat-transfer coefficient (sum over the fluids), of fluid :math:`j`
     - W/(m\ :sup:`2` K)
     - ``htc``
   * - :math:`T^*`
     - fluid temperature passed to the structure (see `Coupling to the
       fluid`_)
     - K
     - \-
   * - :math:`T_s`
     - surface temperature of the structure given to the fluid
     - K
     - ``T.activeStructure``
   * - :math:`Q`
     - power per unit cell volume given to the structure
     - W/m\ :sup:`3`
     - ``cellPowerDensityStructure``; ``cellPowerDensity``
   * - :math:`f_N`
     - share of :math:`Q` deposited in the model
     - \-
     - ``fractionOfPowerFromNeutronics``
   * - :math:`q'''`
     - power density per unit volume of the heated material
     - W/m\ :sup:`3`
     - model dependent
   * - :math:`\Delta t`, :math:`T^n`
     - time step; value at the start of the time step (old time)
     - s, K
     - \-

-------------------------------------------------------------------------------

Common to all models
--------------------

Zones and objects
~~~~~~~~~~~~~~~~~

The structure builds one object per type of power model, which holds every
zone that selects that type (``structure.C``, constructor). The keys of
*structureProperties* are cell zones, or several zones separated by colons;
each zone has at most one power model. A model acts only in the cells of its
zones, which are fixed at construction. Its fields are defined on the whole
mesh and keep, outside its cells, zero or the value read from the start
time.

Volume fraction and heated area
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The volume fraction :math:`\alpha` of a model is ``volumeFraction`` of its
dictionary if given, otherwise the structure fraction of the zone
(``alpha.structure``) (``powerModel.C``). It is written as
``alpha.powerModel``, a name that all the types share, so that with two
types in one mesh the file holds the values of one of them. The heated area
per unit cell volume :math:`a` is read or computed from the geometry:

.. list-table::
   :widths: 50 50
   :header-rows: 1

   * - Model
     - :math:`a`
   * - ``fixedPower``, ``fixedTemperature``, ``fixedTemperatureFMU``,
       ``lumpedNuclearStructure``, ``nuclearFuelFMU``
     - ``volumetricArea`` (required)
   * - ``heatedPin``
     - :math:`2\alpha/r_o` (``outerRadius``)
   * - ``nuclearFuelPin``
     - :math:`2\alpha/r_{co}` (``cladOuterRadius``)
   * - ``interpolatedNuclearFuelPin``
     - :math:`2\alpha/r_{fo}` (``fuelOuterRadius``)
   * - ``nuclearSteadyStatePebble``
     - :math:`3\alpha/r_s` (``pebbleShellRadius``)

For :math:`n` pins of outer radius :math:`r_o` per unit area of the cross
section, :math:`\alpha = n \pi r_o^2` and :math:`a = 2\pi r_o n = 2\alpha/r_o`;
:math:`\alpha` is the fraction of the cell inside the outer radius of the
pins, central hole and gap included. For spheres of radius :math:`r_s`,
:math:`a = 3\alpha/r_s`. The models that compute :math:`a` do not read
``volumetricArea``. The sum of :math:`a` over the models is
``volumetricArea.activeStructure``.

Coupling to the fluid
~~~~~~~~~~~~~~~~~~~~~

After each energy solve of the fluid the solver calls the structure with
two fields, :math:`HT` and :math:`H`:

* onePhase (``EEqn_1p.H``): :math:`H\,T^*` and :math:`H`, with :math:`H` the
  ``htc`` of the fluid-structure pair and :math:`T^*` the fluid temperature
  before the energy solve of the iteration (``T.prevIter()``);
* twoPhase (``EEqns_2p.H``): :math:`H_1 T_1 + H_2 T_2` and
  :math:`H_1 + H_2`, with :math:`H_j` the ``htc`` of the pair
  ``<j>.structure`` times its contact partition and :math:`T_j` the fluid
  temperatures after the energy solve. Below, :math:`T^* = HT/H`.

Each model updates its temperatures with these fields (``correct``) and
then sets its surface temperature :math:`T_s` in its cells of the field
``T.activeStructure`` (``correctT``). The wall temperature ``T.wall`` is
:math:`T_s`, and ``heatFlux.structure`` is :math:`H T_s - HT` [W/m\ :sup:`2`].
In the next energy solve fluid :math:`j` receives, per unit cell volume,

.. math::

   Q_{s,j} = a\, H_j\, (T_s - T_j)

linearised in its enthalpy (``structure::linearizedSemiImplicitHeatSource``,
see :ref:`userguide_thermalhydraulics_formulation` and
:ref:`userguide_thermalhydraulics_formulation_twoPhase`). The surface
temperature of each model is:

.. list-table::
   :widths: 35 65
   :header-rows: 1

   * - Model
     - :math:`T_s`
   * - ``fixedPower``
     - ``T.fixedPower``, the temperature of the structure
   * - ``fixedTemperature``, ``fixedTemperatureFMU``
     - ``T.fixedTemperature``, ``T.fixedTemperatureFMU``
   * - ``heatedPin``
     - ``To.heatedPin``, the outer node
   * - ``nuclearFuelPin``
     - ``Tco.nuclearFuelPin``, the outer cladding node
   * - ``lumpedNuclearStructure``
     - ``Tsurface.lumpedNuclearStructure``
   * - ``nuclearSteadyStatePebble``
     - ``TpS.nuclearSteadyStatePebble``
   * - ``interpolatedNuclearFuelPin``
     - ``T.interpolatedNuclearFuelPin``
   * - ``nuclearFuelFMU``
     - ``Tsurface.nuclearFuelFMU``

The structure is updated after the energy solve, so that the energy solve of
outer iteration :math:`m` uses the :math:`T_s` of the update :math:`m-1`
(for :math:`m = 1`, of the last update of the previous time step, or the
value set at construction). The models with a heat capacity start each
update from the temperatures of the start of the time step (see `Time
integration and first time step`_), so that when the outer iterations
converge the time step is the implicit solution of the coupled equations;
with one outer iteration per time step the coupling lags by one update. The
heat received by the fluid in an energy solve equals the heat that the
structure gave in its last update only when the fluid temperature of the
solve equals the :math:`T^*` of that update and :math:`H` has not changed
(converged outer iterations or a steady state).

Power convention
~~~~~~~~~~~~~~~~

The power that the neutronics gives to the structure is a power per unit
cell volume, :math:`Q`: the neutronics field ``cellPowerDensity`` mapped to
the field ``cellPowerDensityStructure`` of the fluid region (see
:ref:`userguide_neutronics_coupling`), or that field read from the start
time. When the field is not in the start time, each model that uses it sets
it in its zones from its entry ``cellPowerDensity`` (``structure.H``,
``setRegionField``). The models that use :math:`Q` multiply it by
:math:`f_N` (``fractionOfPowerFromNeutronics``, default 1, one value per
zone) and divide it by the volume fraction of the heated material of their
own geometry, so that at steady state they give the fluid :math:`f_N Q` per
unit cell volume (``lumpedNuclearStructure``: :math:`f_N Q` times the sum of
``powerFractions``). ``fixedPower`` reads a power density of its own per unit
volume of structure; ``heatedPin`` reads one per unit volume of the annulus
from :math:`r_i` to :math:`r_o` (the pin without its central hole).

.. list-table::
   :widths: 20 30 28 22
   :header-rows: 1

   * - Model
     - Power read
     - Power density in the model
     - Heat to the fluid at steady state, per unit cell volume
   * - ``fixedPower``
     - ``powerDensity`` [W/m\ :sup:`3` of structure], field
       ``powerDensity.fixedPower``
     - :math:`q'''`
     - :math:`\alpha q'''`
   * - ``heatedPin``
     - ``powerDensity`` [W/m\ :sup:`3` of the annulus from :math:`r_i` to
       :math:`r_o`], field ``powerDensity.heatedPin``
     - :math:`q'''`
     - :math:`\alpha q''' (r_o^2 - r_i^2)/r_o^2`
   * - ``nuclearFuelPin``
     - :math:`Q`
     - :math:`q''' = f_N Q/\max(\alpha (r_{fo}^2 - r_{fi}^2)/r_{co}^2, 10^{-15})`
       in the fuel
     - :math:`f_N Q`
   * - ``lumpedNuclearStructure``
     - :math:`Q`
     - :math:`q = f_N Q/\max(\alpha, 10^{-15})` per unit volume of
       structure, the share :math:`f_i` to node :math:`i`
     - :math:`f_N Q \sum_i f_i`
   * - ``nuclearSteadyStatePebble``
     - :math:`Q`
     - :math:`Q_p = f_N Q\,\frac{4}{3}\pi r_s^3/\alpha` per pebble
     - :math:`f_N Q`
   * - ``nuclearFuelFMU``
     - :math:`Q`
     - :math:`f_N Q` divided by ``fuelFraction``, sent to the FMUs
     - :math:`f_N Q` (see its page)
   * - ``fixedTemperature``, ``fixedTemperatureFMU``
     - none
     - \-
     - :math:`a H (T_s - T^*)`
   * - ``interpolatedNuclearFuelPin``
     - field ``interpolatedHeatFlux`` :math:`q''` [W/m\ :sup:`2`]
     - \-
     - :math:`a q''`

``nuclearFuelPin``, ``lumpedNuclearStructure``, ``nuclearSteadyStatePebble``
and ``nuclearFuelFMU`` stop at start-up if their dictionary gives
``powerDensity`` (``powerModel::checkCellPowerDensityKeyword``), and
``nuclearFuelFMU`` also on ``initPowerDensity``. In earlier versions
``powerDensity`` was per unit volume of fuel for the pin, per unit volume of
structure for the lumped model and per unit cell volume for the pebble.
Power of ``cellPowerDensityStructure`` in the cells where no model acts, or
where the model does not read it (``fixedPower``, ``heatedPin``,
``fixedTemperature``, ``fixedTemperatureFMU``,
``interpolatedNuclearFuelPin``), is not given to the fluid. The models print
their power at each update: ``Total power in fixedPower model for region
<zone>`` (:math:`\sum \alpha q''' V` over all the cells of the model, printed
once per zone),
``Total power in nuclearFuelPin`` (:math:`\sum f_N Q V`) and ``Total power
in lumpedNuclearStructure`` (:math:`\sum f_N Q V \sum_i f_i`).

Fields given to the neutronics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The structure holds the fields ``T.fuelAvForNeutronics`` and
``T.cladAvForNeutronics`` (``structure.C``; read from the start time when
present, written), which the tutorials map to ``TFuel`` and ``TClad`` of the
neutronics. They are set in the cells of:

* ``nuclearFuelPin``: the average fuel and cladding temperatures ``Tfav``
  and ``Tcav`` (see `Radial pin models`_), at construction and at each
  update;
* ``lumpedNuclearStructure``: the temperatures of the nodes ``nodeFuel`` and
  ``nodeClad``, at construction and at each update;
* ``nuclearFuelFMU``: the fuel temperature received from the FMUs when
  ``TFuelNameFromFMU`` is given, the cladding temperature when
  ``TCladNameFromFMU`` is given.

``fixedPower``, ``fixedTemperature``, ``fixedTemperatureFMU``,
``heatedPin``, ``nuclearSteadyStatePebble`` and
``interpolatedNuclearFuelPin`` set neither field, so that in their cells
the fields keep the values read from the start time, or 0 K. The boundary values of the
two fields are not updated after construction.

Power-off criteria
~~~~~~~~~~~~~~~~~~

A ``powerOffCriterionModel`` sub-dictionary in the ``powerModel`` dictionary
of a zone (``timeThreshold`` or ``fieldValueThreshold``, see
:ref:`powerOffCriterionModel <powerOffCriterionModel>`) is evaluated at each
update of the model. While it is met:

.. list-table::
   :widths: 42 58
   :header-rows: 1

   * - Model
     - Effect in the cells of the zone
   * - ``fixedPower``
     - ``powerDensity.fixedPower`` and ``cellPowerDensityStructure`` set to 0
       (after the time profile, so that the profile does not restore it)
   * - ``heatedPin``
     - ``powerDensity.heatedPin`` and ``cellPowerDensityStructure`` set to 0
   * - ``nuclearFuelPin``, ``lumpedNuclearStructure``,
       ``nuclearSteadyStatePebble``, ``nuclearFuelFMU``
     - ``cellPowerDensityStructure`` set to 0 before the update (the FMUs of
       ``nuclearFuelFMU`` receive a zero power density)
   * - ``fixedTemperature``
     - ``cellPowerDensityStructure`` set to 0; the surface temperature does
       not change
   * - ``fixedTemperatureFMU``, ``interpolatedNuclearFuelPin``
     - none (the criterion is constructed and not evaluated)

Time integration and first time step
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``fixedPower``, ``heatedPin``, ``nuclearFuelPin`` and
``lumpedNuclearStructure`` advance their temperatures by one implicit
(backward) Euler step of the time step of the run, whatever the ddt scheme
of *fvSchemes*, solved cell by cell. Each update within a time step starts
from the old-time values, so that the outer iterations repeat the same step
with updated fluid temperatures. The old-time fields are created at the
construction of the model (``T.fixedPower``, and ``powerDensity.fixedPower``
when a time profile is given; ``T.fixedTemperature``; ``Trad.heatedPin``,
``Trad.nuclearFuelPin``, ``T.lumpedNuclearStructure``), so that in the first
time step of a run, fresh or restarted, every update starts from the values
of the start time. ``nuclearSteadyStatePebble``,
``interpolatedNuclearFuelPin`` and the FMU models have no time derivative.

Restart
~~~~~~~

At construction each model reads its fields from the start time when they
are present and otherwise takes the values of its dictionary:

.. list-table::
   :widths: 22 44 34
   :header-rows: 1

   * - Model
     - Read from the start time when present
     - Otherwise from the dictionary
   * - ``fixedPower``
     - ``T.fixedPower``, ``powerDensity.fixedPower``
     - ``T``, ``powerDensity``
   * - ``fixedTemperature``
     - ``T.fixedTemperature``
     - ``T``
   * - ``heatedPin``
     - ``Trad.heatedPin`` (node temperatures); without it ``Ti.heatedPin``
       and ``To.heatedPin`` (analytic profile, see `Radial pin models`_);
       ``powerDensity.heatedPin``
     - ``T`` (when neither ``Trad.heatedPin`` nor both ``Ti.heatedPin``
       and ``To.heatedPin`` are read), ``powerDensity``
   * - ``nuclearFuelPin``
     - ``Trad.nuclearFuelPin``; without it ``Tfi``, ``Tfo``, ``Tci`` and
       ``Tco`` (``.nuclearFuelPin``, analytic profile);
       ``cellPowerDensityStructure``
     - ``fuelT`` and ``cladT`` (when neither ``Trad.nuclearFuelPin`` nor
       the four boundary temperatures are read), ``cellPowerDensity``
   * - ``lumpedNuclearStructure``
     - ``T.lumpedNuclearStructure`` (node temperatures),
       ``Tsurface.lumpedNuclearStructure`` (used if above 0 K),
       ``Tmax`` and ``Tmatrix`` (``.lumpedNuclearStructure``; the
       ``Tmatrix`` read is used only outside the zones with
       ``kappaMatrix`` not 0, where it is reset to the node temperature, and
       the ``Tmax`` read is replaced at the first update),
       ``cellPowerDensityStructure``
     - ``T0`` (every node), ``cellPowerDensity``
   * - ``nuclearSteadyStatePebble``
     - ``TpS.nuclearSteadyStatePebble``; when it is read, the other
       temperatures, ``keffmatrix``, the densities and ``surfaceHeatFlux``
       are kept as read (0 for a field that is not present) until the first
       update; ``cellPowerDensityStructure``
     - ``pebbleSurfaceTemperatureGuess`` (default 900 K), ``cellPowerDensity``
   * - ``interpolatedNuclearFuelPin``
     - ``T.interpolatedNuclearFuelPin``
     - ``T``
   * - ``fixedTemperatureFMU``
     - ``T.fixedTemperatureFMU``
     - ``T``
   * - ``nuclearFuelFMU``
     - ``Tsurface``, ``Tfav``, ``Tcav``, ``interpolationCorrectFactor``
       (``.nuclearFuelFMU``; the factor 1 when absent),
       *<time>/fluidRegion/uniform/fmiState*, ``cellPowerDensityStructure``
     - ``initTstruct``, ``cellPowerDensity``

A field read from the start time takes precedence over the dictionary, so
that changing an entry of the dictionary has no effect at a restart from a
time that holds the field. The node temperatures ``Trad.heatedPin``,
``Trad.nuclearFuelPin`` and ``T.lumpedNuclearStructure`` are fields of
fields (``IOFieldField``), which ``decomposePar`` and ``reconstructPar`` do
not carry (see :doc:`../../GeN-Foam/runningGeN-Foam`). After a
decomposition or a reconstruction the pins rebuild an analytic steady
profile from their boundary temperatures, and ``lumpedNuclearStructure``
restarts every node at ``T0``.

-------------------------------------------------------------------------------

fixedPower
----------

One temperature :math:`T_s` per cell (``T.fixedPower``), which is also the
surface temperature, with the heat capacity
:math:`C = \max(\alpha \rho c_p,\ 10^{-69})` J/(m\ :sup:`3` K) (``rho``
times ``Cp``, or ``rhoCp``) and the power density :math:`q'''`
(``powerDensity.fixedPower``, per unit volume of structure). Each update
solves, per unit cell volume (``fixedPower::update``),

.. math::

   C\,\frac{T_s - T_s^n}{\Delta t} = \alpha q''' - a\,(H T_s - HT)

that is

.. math::

   T_s = \frac{a\,HT + \alpha q''' + (C/\Delta t)\,T_s^n}{C/\Delta t + a H}

**Newton option.** With ``implicitWallHeatFlux true`` in a zone, the wall
heat flux :math:`q_w(T_s) = H T_s - HT` is linearised about the structure
temperature of the previous update :math:`T_s^{*}` with the slope

.. math::

   S = \max\left(H + \sum_j \frac{\partial H_j}{\partial T_w}
   (T_s^{*} - T_j),\ H\right)

and the update becomes

.. math::

   T_s = \frac{a\,HT + a\,(S - H)\,T_s^{*} + \alpha q''' + (C/\Delta t)\,T_s^n}
   {C/\Delta t + a S}

The derivatives :math:`\partial H_j/\partial T_w` are one-sided differences
of the heat-transfer models over 1e-3 K of the wall temperature
(``FSHeatTransferCoefficientModel::correctFields``), computed by the
fluid-structure pairs only when a model of the structure has
``implicitWallHeatFlux`` (``structure::implicitWallHeatFlux``). At
convergence :math:`T_s = T_s^{*}` and both updates give the same solution.
Without the option, where :math:`H` rises steeply with the wall temperature
(nucleate boiling), the update converges only if :math:`C/\Delta t` exceeds
about :math:`a\,dq_w/dT_w`; otherwise the outer iterations end in a cycle of
two values. No tutorial or test runs the option.

**Time profile.** With ``powerTimeProfile`` (a ``timeProfile``: a table or
another Function1 of OpenFOAM, or ``fmi``), each update sets

.. math::

   q'''(t) = q'''^n\,\frac{P(t)}{P(t - \Delta t)}

with :math:`q'''^n` the old-time power density, so that for a table
:math:`q'''(t_k) = q'''(t_0)\,P(t_k)/P(t_0)`, with :math:`q'''(t_0)` the
power density of the start time (``powerDensity``, or the field read). The
table is evaluated at :math:`t` minus its ``startTime``. A profile with
:math:`|P(t - \Delta t)| < 10^{-300}` stops the run, so that a profile that
reaches 0 stops it at the next time step. With ``type fmi``,
:math:`P(t)` is the value received from the FMU and :math:`P(t - \Delta t)`
the value of the previous time step (``initialValue`` at the first step,
default 0, which stops the run). At a restart the power density continues
from ``powerDensity.fixedPower`` of the start time; restarted from a time
without that field, it starts again from ``powerDensity`` (verification
case ``structureHeatUp``).

-------------------------------------------------------------------------------

fixedTemperature
----------------

The surface temperature is ``T.fixedTemperature``, set from ``T`` or read.
There is no energy equation, and the heat given to the fluid is
:math:`a H (T_s - T^*)`. With ``temperatureTimeProfile``, at each update
except the one at construction (``fixedTemperature::temperatureUpdate``,
called by ``correctT``),

.. math::

   T_s(t) = T_s^n\,\frac{P(t)}{P(t - \Delta t)}

so that :math:`T_s(t) = P(t)` when :math:`T_s(t_0) = P(t_0)`. A profile at or
below :math:`10^{-9}\max(|P(t)|, |P(t - \Delta t)|)` at :math:`t` or
:math:`t - \Delta t` stops the run. The ratio is not applied at construction,
so that a restart during a ramp continues it (verification case
``fixedTemperatureRestart``).

-------------------------------------------------------------------------------

.. _userguide_thermalhydraulics_powerModels_radial:

Radial pin models
-----------------

``heatedPin`` and ``nuclearFuelPin`` solve the radial heat equation of one
pin per cell, per unit length, in finite volumes with the same construction
(``updateLocalTemperatureProfile``), with constant properties and no axial
or azimuthal conduction.

**Nodes and rings.** A material between the radii :math:`r_{in}` and
:math:`r_{out}` has :math:`N` nodes (``meshSize``, ``fuelMeshSize``,
``cladMeshSize``) at

.. math::

   r_i = r_{in} + i\,\Delta r, \qquad
   \Delta r = \frac{r_{out} - r_{in}}{N - 1}, \qquad i = 0, \dots, N-1

so that the first and last nodes lie on the surfaces. Node :math:`i` holds
the ring between :math:`r_{i-1/2} = r_i - \Delta r/2` and
:math:`r_{i+1/2} = r_i + \Delta r/2`, and the two surface nodes hold half
rings (from :math:`r_0` and to :math:`r_{N-1}`):

.. math::

   A_0 = \pi\left[(r_0 + \tfrac{\Delta r}{2})^2 - r_0^2\right], \quad
   A_i = \pi\left[r_{i+1/2}^2 - r_{i-1/2}^2\right], \quad
   A_{N-1} = \pi\left[r_{N-1}^2 - (r_{N-1} - \tfrac{\Delta r}{2})^2\right]

The rings of a material sum to :math:`\pi (r_{out}^2 - r_{in}^2)`. The
conductance per unit length of the face between nodes :math:`i` and
:math:`i+1` is

.. math::

   G_{i+1/2} = \frac{2\pi k\, r_{i+1/2}}{\Delta r}

**Equations.** For each node, one implicit-Euler step of

.. math::

   (\rho c_p) A_i \frac{T_i - T_i^n}{\Delta t}
   = q''' A_i + G_{i-1/2}\,(T_{i-1} - T_i) - G_{i+1/2}\,(T_i - T_{i+1})

with no flux through the inner surface of the first node
(:math:`G_{-1/2} = 0`), for solid and hollow pins alike. The outer node of
the pin exchanges with the fluid, through the surface :math:`2\pi r_{N-1}`
per unit length,

.. math::

   - 2\pi r_{N-1}\,(H\,T_{N-1} - HT)

in place of the term :math:`-G_{N-1/2}(T_{N-1} - T_N)`. The linear system
of the pin is assembled as a dense matrix and solved directly
(``Foam::solve`` on a ``SquareMatrix``) in each cell at each update. At
steady state the face at :math:`r_{i+1/2}` carries the power of the rings
inside it, so that in a solid pin the nodes lie on the analytic profile
:math:`T(r) = T_o + q''' (r_o^2 - r^2)/(4k)` whatever their number
(verification cases ``heatedPinSteady`` and ``fuelPin``).

**Averages.** The average temperature of a material (``Tav.heatedPin``,
``Tfav.nuclearFuelPin``, ``Tcav.nuclearFuelPin``) is the trapezoidal rule of
:math:`\int T r\,dr / \int r\,dr` over its nodes:

.. math::

   T_\mathrm{av} = \frac{\sum_i w_i\,r_i\,T_i}{\sum_i w_i\,r_i}, \qquad
   w_i = \tfrac{1}{2} \text{ at the first and last node, } 1 \text{ otherwise}

which differs from the average over the ring areas :math:`A_i`. For a solid
pin on the analytic profile

.. math::

   T_\mathrm{av} = T(r_o) + \frac{q''' r_o^2}{8k} - \frac{q''' \Delta r^2}{8k}

against :math:`T(r_o) + q''' r_o^2/(8k)` for the average over the area of the
analytic profile. The averages over the model (``Tavav``,
``Tfavav``, ``Tcavav``, printed in the log and kept in the dictionary of the
model, not written) are weighted by the cell volumes; the minima and maxima
are taken over every node of every cell.

**Restart without the node temperatures.** When ``Trad.<model>`` is not in
the start time and the boundary temperatures are (``Ti`` and ``To`` of
``heatedPin``; ``Tfi``, ``Tfo``, ``Tci`` and ``Tco`` of
``nuclearFuelPin``), the nodes are set to the analytic steady profile with
the power density of the start time:

.. math::

   T(r) = T_o + \frac{q''' (r_o^2 - r^2)}{4k} + \frac{C}{k}\ln\frac{r}{r_o},
   \qquad
   C = \frac{k\,(T_i - T_o) - q''' (r_o^2 - r_i^2)/4}{\ln(r_i/r_o)}

in the heated material (the fuel for ``nuclearFuelPin``), with :math:`C = 0`
for a solid pin, and

.. math::

   T(r) = T_{ci} + (T_{co} - T_{ci})\,\frac{\ln(r/r_{ci})}{\ln(r_{co}/r_{ci})}

in the cladding. A pin is treated as hollow here when its inner radius is at
least :math:`10^{-5}` m; for a solid pin the inner temperature read is not
used. The node mesh always starts at the inner radius. When neither field is
present the nodes start at the uniform temperatures of the dictionary.

heatedPin
~~~~~~~~~

One material from ``innerRadius`` :math:`r_i` to ``outerRadius`` :math:`r_o`
with ``meshSize`` nodes, conductivity ``k``, heat capacity ``rho`` times
``Cp`` (or ``rhoCp``) and the power density :math:`q'''`
(``powerDensity.heatedPin``, per unit volume of the annulus from :math:`r_i`
to :math:`r_o`) in every node. The heated area is :math:`2\alpha/r_o`. The
model writes ``Trad``, ``Ti``, ``To`` and ``Tav`` (``.heatedPin``) and the
power density, and gives no field to the neutronics. ``meshSize`` below 2 is
not checked (1 divides by zero), and neither is a ``Trad.heatedPin`` read at
a restart with another number of nodes than ``meshSize`` (the model then
reads past the end of the node list).

nuclearFuelPin
~~~~~~~~~~~~~~

The fuel from ``fuelInnerRadius`` :math:`r_{fi}` to ``fuelOuterRadius``
:math:`r_{fo}` (``fuelMeshSize`` nodes, ``fuelK``, fuel heat capacity) and
the cladding from ``cladInnerRadius`` :math:`r_{ci}` to ``cladOuterRadius``
:math:`r_{co}` (``cladMeshSize`` nodes, ``cladK``, cladding heat capacity)
form one system of ``fuelMeshSize`` + ``cladMeshSize`` nodes; each count must
be at least 2 (the run stops otherwise). The fuel nodes carry the power
density

.. math::

   q''' = \frac{f_N\,Q}{\max\left(\alpha\,(r_{fo}^2 - r_{fi}^2)/r_{co}^2,\ 10^{-15}\right)}

and the cladding nodes none. The gap joins the outer fuel node and the inner
cladding node with the conductance per unit length
:math:`2\pi r_{fo} h_g` (the term :math:`2\pi r_{ci} (r_{fo}/r_{ci}) h_g` of
the cladding side is the same) and has no heat capacity. :math:`h_g` is
``gapH``, or the table ``gapHPowerDensity`` evaluated at the fuel power
density :math:`q'''` above (W/m\ :sup:`3` of fuel, including :math:`f_N`),
at each update. The table is an OpenFOAM ``table`` Function1 built from the
``powerModel`` dictionary, which by default interpolates linearly and,
outside the table, takes the value of the nearest end (``outOfBounds
clamp``); the entries ``interpolationScheme`` and ``outOfBounds`` of the
dictionary change them.
Exactly one of ``gapH`` and ``gapHPowerDensity`` must be given (the run stops
otherwise).

The model writes ``Trad``, ``Tfi``, ``Tfo``, ``Tci``, ``Tco``, ``Tfav`` and
``Tcav`` (``.nuclearFuelPin``) and sets ``T.fuelAvForNeutronics`` =
``Tfav`` and ``T.cladAvForNeutronics`` = ``Tcav``. Node temperatures read at
a restart with another number of nodes stop the run.

-------------------------------------------------------------------------------

lumpedNuclearStructure
----------------------

Each cell holds :math:`N` nodes (``nodesNumber``) with temperatures
:math:`T_0, \dots, T_{N-1}` (``T.lumpedNuclearStructure``), joined in series
by :math:`N + 1` conductances :math:`H_0, \dots, H_N`
(``heatConductances``):

.. code-block:: text

   Tmax --H[0]-- T[0] --H[1]-- T[1] -- ... -- T[N-1] --H[N]-- Tsurface --(H a/alpha)-- fluid

All quantities are per unit volume of structure: :math:`H_i` [W/(m\ :sup:`3`
K)] is the heat flow between two nodes per kelvin, divided by the volume of
the structure; :math:`C_i = v_i (\rho c_p)_i`, with :math:`v_i` the
``volumeFractions`` and :math:`(\rho c_p)_i` the ``rhoCp`` of the nodes. The
power density of the structure is :math:`q = f_N Q/\max(\alpha, 10^{-15})`,
of which node :math:`i` receives the share :math:`f_i` (``powerFractions``).
The fluid enters through

.. math::

   T_c = \frac{HT}{\max(H,\ 10^{-15})}, \qquad H_c = \frac{H\,a}{\alpha},
   \qquad G = \frac{H_N H_c}{H_N + H_c}

:math:`H_c` being the conductance to the fluid per unit volume of structure
and :math:`G` its series with :math:`H_N`. Each update solves one
implicit-Euler step, whatever the ddt scheme of *fvSchemes*
(``lumpedNuclearStructure::updateLocalTemperatureProfile``):

.. math::

   C_0\,\frac{T_0 - T_0^n}{\Delta t} &= q f_0 + D_0 - H_1\,(T_0 - T_1)
   \\
   C_i\,\frac{T_i - T_i^n}{\Delta t} &= q f_i + D_i
   + H_i\,(T_{i-1} - T_i) - H_{i+1}\,(T_i - T_{i+1}),
   \qquad 0 < i < N-1
   \\
   C_{N-1}\,\frac{T_{N-1} - T_{N-1}^n}{\Delta t} &= q f_{N-1} + D_{N-1}
   + H_{N-1}\,(T_{N-2} - T_{N-1}) - G\,(T_{N-1} - T_c)

Node 0 has no :math:`H_0` term (no flux at the inner boundary); with one
node the equation is
:math:`C_0 (T_0 - T_0^n)/\Delta t = q f_0 + D_0 - G (T_0 - T_c)` with
:math:`G` built on :math:`H_1`. :math:`D_i` is the matrix diffusion below,
zero except at the node ``nodeMatrix``. The system is solved directly in
each cell. After the solve

.. math::

   T_\mathrm{max} = T_0 + \frac{q f_0}{H_0}, \qquad
   T_\mathrm{surface} = \frac{H_N T_{N-1} + H_c T_c}{H_N + H_c}

(``Tmax.lumpedNuclearStructure``, ``Tsurface.lumpedNuclearStructure``).
:math:`T_\mathrm{surface}` is given to the fluid, so that the heat flux to
the fluid per unit volume of structure,
:math:`(a/\alpha)\,H\,(T_\mathrm{surface} - T_c)`, equals
:math:`G\,(T_{N-1} - T_c)`, the heat that leaves the last node.
:math:`H_0` enters only :math:`T_\mathrm{max}`; it must be above 0, since
:math:`T_\mathrm{max}` divides by it and :math:`H_0` = 0 stops the run at the
first update with a floating-point exception (no input check).
``T.fuelAvForNeutronics`` and
``T.cladAvForNeutronics`` are the temperatures of the nodes ``nodeFuel`` and
``nodeClad``. Before the first solve, when ``Tsurface.lumpedNuclearStructure``
is not in the start time or is 0 K or below in a cell, :math:`T_\mathrm{surface}`
is the temperature of the last node.

**Matrix diffusion.** With ``kappaMatrix`` :math:`\kappa_m \ne 0` in a zone,
the temperature of the node ``nodeMatrix`` of its cells is copied into the
field ``Tmatrix.lumpedNuclearStructure`` at construction and after each
update, and at the next update that node receives

.. math::

   D = \kappa_m\,\nabla^2 T_\mathrm{matrix}

[W/m\ :sup:`3`], added to its equation, which is per unit volume of
structure. The Laplacian is ``fvc::laplacian(Tmatrix.lumpedNuclearStructure)``
(scheme ``laplacian(Tmatrix.lumpedNuclearStructure)`` of *fvSchemes*),
computed at the start of each update over the whole mesh with the
:math:`T_\mathrm{matrix}` of the previous update. In the cells outside the
zones with :math:`\kappa_m \ne 0`, :math:`T_\mathrm{matrix}` keeps the value
it has: 0 K when the field is not in the start time, the values of the file
otherwise. On the patches the field has the boundary conditions of the file
(``zeroGradient`` when it is not read); its boundary values, processor
patches included, are updated after the Laplacian is computed, so that the
Laplacian uses on them the values of one update earlier (at the first
update, those of construction or of the file). At the first update of a
fresh start the processor-patch values are therefore still 0 K, since the
cell values set at construction are not passed to the patches: in a
parallel run the cells next to a processor boundary get, in that update, a
diffusion term towards 0 K, and the result depends on the decomposition. On
``zeroGradient`` patches the normal gradient is 0 whatever value is stored
there; the stored value enters only through the non-orthogonal correction.
The matrix diffusion does not conserve energy: heat that flows from the edge
cells of a zone towards the cells outside it (0 K at a fresh start) is given
to no node, and where :math:`\alpha` varies between cells
:math:`\sum \alpha V D` is not 0. The Laplacian is computed
also when every zone has :math:`\kappa_m = 0` (and then not used). The field
``kappaMatrixField.lumpedNuclearStructure`` is set in the zones and not used.

Inputs are checked at start-up: ``heatConductances`` must have
``nodesNumber`` + 1 values, ``rhoCp``, ``volumeFractions`` and
``powerFractions`` ``nodesNumber`` values each, the node indices must lie
between 0 and ``nodesNumber`` - 1, and :math:`\alpha` must be above 0 in
every cell of the zone; node temperatures read at a restart with another
number of nodes stop the run.

-------------------------------------------------------------------------------

nuclearSteadyStatePebble
------------------------

Each cell holds pebbles of radius :math:`r_s` (``pebbleShellRadius``): a
graphite core to :math:`r_c` (``pebbleCoreRadius``, 0 for no core), a
fuelled zone to :math:`r_m` (``pebbleMatrixRadius``) with :math:`N`
(``nTRISO``) TRISO particles in a graphite matrix, and a graphite shell to
:math:`r_s`. A particle has a kernel of radius :math:`r_f` and four coatings
(buffer to :math:`r_b`, inner PyC to :math:`r_{iP}`, SiC to :math:`r_{SiC}`,
outer PyC to :math:`r_{oP}`). The model has no heat capacity; each update
(``nuclearSteadyStatePebble::correct``) computes the steady temperatures in
closed form, per cell, from

.. math::

   Q_p = \frac{f_N Q}{\alpha}\,\frac{4}{3}\pi r_s^3, \qquad
   q'' = \frac{Q_p}{4\pi r_s^2}, \qquad
   q_m = \frac{Q_p}{\frac{4}{3}\pi (r_m^3 - r_c^3)}, \qquad
   Q_t = \frac{Q_p}{N}, \qquad
   q_f = \frac{Q_t}{\frac{4}{3}\pi r_f^3}

the power of a pebble, its surface heat flux (``surfaceHeatFlux``), the power
density of the fuelled zone, the power of a particle and the power density of
a kernel (:math:`Q_p = 0` where :math:`\alpha = 0`). With :math:`a = 3\alpha/r_s`,
:math:`a q'' = f_N Q`.

* Surface: :math:`T_{pS} = (q'' + HT)/H = T^* + q''/H` (``TpS``). A cell with
  :math:`H \le 0` stops the run.
* Shell, without source: :math:`T_{mout} = T_{pS} + \dfrac{Q_p}{4\pi k_g}
  \left(\dfrac{1}{r_m} - \dfrac{1}{r_s}\right)` (``Tmout``, the temperature at
  :math:`r_m`).
* Fuelled zone, uniform source :math:`q_m`, no flux at :math:`r_c`,
  conductivity :math:`k_{eff}`: the profile

  .. math::

     T(r) = T_{mout} + \frac{q_m}{6k_{eff}}(r_m^2 - r^2)
     + \frac{q_m r_c^3}{3k_{eff}}\left(\frac{1}{r_m} - \frac{1}{r}\right)

  and its volume average over the zone

  .. math::

     T_{mav} = T_{mout} + \frac{q_m}{6k_{eff}}\left(r_m^2 -
     \frac{3(r_m^5 - r_c^5)}{5(r_m^3 - r_c^3)}\right)
     + \frac{q_m r_c^3}{3k_{eff}}\left(\frac{1}{r_m} -
     \frac{3(r_m^2 - r_c^2)}{2(r_m^3 - r_c^3)}\right)

  (``Tmav``).
* Particle: its outer surface is at :math:`T_{mav}`; the four coatings in
  series give the kernel surface temperature

  .. math::

     T_{fS} = T_{mav} + \frac{Q_t}{4\pi}\left[
     \frac{1}{k_b}\left(\frac{1}{r_f} - \frac{1}{r_b}\right)
     + \frac{1}{k_P}\left(\frac{1}{r_b} - \frac{1}{r_{iP}}\right)
     + \frac{1}{k_{SiC}}\left(\frac{1}{r_{iP}} - \frac{1}{r_{SiC}}\right)
     + \frac{1}{k_P}\left(\frac{1}{r_{SiC}} - \frac{1}{r_{oP}}\right)\right]

  (``TfS``), and the kernel, with the uniform source :math:`q_f`, gives

  .. math::

     T_{fav} = T_{fS} + \frac{q_f r_f^2}{15 k_f}, \qquad
     T_{fmax} = T_{fS} + \frac{q_f r_f^2}{6 k_f}

  (``Tfav``, ``Tfmax``). :math:`T_{fmax}` is the kernel centre of a particle
  whose surface is at the average matrix temperature; the particles near
  :math:`r_c` (or the centre, without core), where the matrix is hottest, are
  hotter (by 8 to 25 K in the geometries of ``3D_gFHR`` and ``3D_HTR-10`` in
  the verification case ``pebbleSteady``).

**Effective conductivity of the fuelled zone** (``keffmatrix``), the
Maxwell-Eucken form as coded:

.. math::

   k_p = \frac{1/r_f - 1/r_{oP}}{\sum_\ell (1/r_{\ell,in} - 1/r_{\ell,out})/k_\ell},
   \quad
   \beta = \frac{k_p/k_g - 1}{k_p/k_g + 2}, \quad
   \phi = \frac{N r_{oP}^3}{r_m^3 - r_c^3}, \quad
   k_{eff} = k_g\,\frac{1 + 2\beta\phi}{1 - \beta\phi}

with :math:`k_p` the conductivity of a uniform shell from :math:`r_f` to
:math:`r_{oP}` with the radial resistance of the four coatings
(:math:`\ell` = buffer, inner PyC, SiC, outer PyC); the kernel does not enter
:math:`k_p`.

**Properties.** Each conductivity and density is a polynomial of degree 7
in the temperature, :math:`\sum_{i=0}^{7} c_i T^i` (8 coefficients,
``Polynomial<8>``). The conductivities of an update are evaluated at the
temperatures of the previous update: :math:`k_f` at :math:`T_{fav}`,
:math:`k_b`, :math:`k_P` (both PyC layers) and :math:`k_{SiC}` at
:math:`(T_{fS} + T_{mav})/2`, :math:`k_g` (shell and matrix) at
:math:`T_{mav}`. The densities (``rhofuel``, ``rhobuffer``, ``rhoPyC``,
``rhoSiC``, ``rhographite`` at the same temperatures after the update,
``rhocoolant`` at :math:`HT/H`) are written and enter no equation.

**Start.** At a fresh start the constructor sets :math:`T_{pS}` =
``pebbleSurfaceTemperatureGuess`` (default 900 K) and computes the other
temperatures from it with every property at that temperature and the power
of the start time; :math:`T_{pS}` is the surface temperature of the first
energy solve. At a restart that reads ``TpS.nuclearSteadyStatePebble`` the
fields are kept as read (see `Restart`_).

**Lag.** :math:`T_{pS}` computed at update :math:`m` is used by the energy
solve :math:`m+1`, so that, with :math:`H` unchanged, the fluid receives
:math:`f_N Q - a H (T - T^*_{m})` per unit cell volume, with :math:`T` its
new temperature and :math:`T^*_m` the fluid temperature passed at update
:math:`m`: in onePhase the result of energy solve :math:`m-1`, two solves
before the one that uses it; in twoPhase the result of solve :math:`m`. In
the heat-up of ``pebbleSteady`` (onePhase, one outer iteration per time
step, 1 s) the fluid received 94.9 % and 96.4 to 96.7 % of the heat produced
in its two pebble geometries with steps of 0.1 s; in runs outside the case,
97.4 % and 98.2 % with steps of 0.05 s, and 99.93 % and 99.98 % with three
outer iterations.

The model writes ``TpS``, ``Tmout``, ``Tmav``, ``TfS``, ``Tfav``,
``Tfmax``, ``keffmatrix``, the six densities and ``surfaceHeatFlux``
(``.nuclearSteadyStatePebble``), prints the average (weighted by the cell
volumes), minimum and maximum of the six temperatures, and sets neither ``T.fuelAvForNeutronics`` nor ``T.cladAvForNeutronics``.

-------------------------------------------------------------------------------

interpolatedNuclearFuelPin
--------------------------

The model sets the surface temperature from a heat flux :math:`q''`, the
field ``interpolatedHeatFlux`` of the region [W/m\ :sup:`2`]:

.. math::

   T_s = \frac{q'' + HT}{H}

so that the heat given to the fluid is :math:`a q''` with
:math:`a = 2\alpha/r_{fo}` (``fuelOuterRadius``). The model creates
``interpolatedHeatFlux`` at zero, does not read it from the start time and
does not compute it; no code of the repository writes into it. At each update
it also sets ``interpolatedPowerDensity`` = :math:`q'' a/\alpha` over the
whole mesh (the initial value is the entry ``powerDensity``, which enters no
equation). There is no heat capacity, no guard on :math:`H = 0`, no
evaluation of the power-off criterion, and no field for the neutronics. With
OpenFOAM's default floating-point trapping (``trapFpe 1``) the division 0/0
in ``interpolatedPowerDensity`` stops the run at the first update unless
every cell of the mesh belongs to the zones of the model with
:math:`\alpha > 0`; without trapping the field is NaN in those cells. The
surface temperature :math:`(q'' + HT)/H` stops the run in the same way in a
cell with :math:`H` = 0. No tutorial or test uses the model.

-------------------------------------------------------------------------------

FMU models
----------

These models exist only in a build with the FMI coupling (``Allwmake
--fmi``); they exchange values with FMUs through the communication layer of
the FMI library (``commDataLayer``).

**fixedTemperatureFMU.** The surface temperature of each zone is uniform and
equal to the value of the FMI input ``temperatureNameFromFMU``, read at every
call of ``correctT`` (at construction and after each update); before the
first exchange the input holds the arithmetic average of ``T`` (or of the
field read) over the cells of the zone. The surface temperature of the zone
is set equal to the value received. The model
sends nothing. The heat given to the fluid is :math:`a H (T_s - T^*)`.

**nuclearFuelFMU.** Along sampling lines (one per pin, given by ``xPos`` and
``yPos`` or by the lattice ``xyPosLattice``, see
:ref:`latticeMap <latticeMap>`, at the heights ``axialLocations``) the model
sends to the FMUs the power density per unit volume of fuel,
:math:`f_N Q` divided by ``fuelFraction``, as its average along the line
and its axial profile, and optionally the surface temperature of the structure, the fluid
temperature and the heat-transfer coefficient. It receives at the same
points the heat flux to the fluid :math:`q''`, or the power stored in the
pins :math:`\rho c_p\,dT/dt` per unit cell volume, or both, and optionally
the fuel and cladding temperatures. The values received are interpolated to
the cells with radial basis functions; per unit cell volume
:math:`f_N Q = a q'' + \rho c_p\,dT/dt`, so that with one input the other is
the difference, and with both a factor uniform in each zone, the ratio of
the neutronic power to the total received computed in the previous time
step (set to 1 when outside 2/3 to 1.5), rescales them, so that the totals
match the neutronics to within one time step. The surface temperature is
:math:`T_s = T_c + q''/H`, with :math:`T_c = HT/H`; a value at or below 0 K
is set to 10 K and one at or above 10000 K to 10000 K, with a warning.
Lists are exchanged as strings of numbers with 17 significant digits
separated by spaces
(:ref:`listConversion <listConversion>`). The page
:ref:`nuclearFuelFMU <nuclearFuelFMU>` gives the details, the relaxation and
the restart from *uniform/fmiState*.

-------------------------------------------------------------------------------

Verification
------------

The verification cases in
``tutorials/verificationAndValidation/verification/thermalHydraulics``
(described in :ref:`userguide_thermalhydraulics_verification`) check the
equations of this page as coded; the header of each ``check.py`` states the
discrete equations it compares with.

.. list-table::
   :widths: 24 24 52
   :header-rows: 1

   * - Case
     - Model
     - What is checked
   * - ``structureHeatUp``
     - ``fixedPower``
     - implicit-Euler step against the recursion and the exact solution
       (order 1); heat flux; printed power; heat-up without heat transfer
       with one and three outer iterations; time profile as a ratio, straight
       and restarted during the profile
   * - ``fixedTemperatureRestart``
     - ``fixedTemperature``
     - profile as a ratio, restart during a ramp, profile with a value before
       the start time
   * - ``fuelPin``
     - ``nuclearFuelPin``
     - energy balance of each step with the ring areas; steady cladding
       temperature, gap and fuel drops; cladding drop of order 2; hollow fuel
       against the discrete closed form (order 2 against the analytic
       profile); ``gapHPowerDensity`` at the fuel power density
   * - ``heatedPinSteady``
     - ``heatedPin``
     - steady nodes on the analytic profile; surface temperature, heated area
       :math:`2\alpha/r_o`, heat to the fluid; the trapezoidal average
   * - ``lumpedStructure``
     - ``lumpedNuclearStructure``
     - one node against the recursion and the exact solution; steady one and
       three nodes against the conductances in series, :math:`T_\mathrm{max}`,
       :math:`T_\mathrm{surface}`; energy balance of each step; fields for the
       neutronics; printed power; three outer iterations. ``kappaMatrix`` is
       not tested
   * - ``pebbleSteady``
     - ``nuclearSteadyStatePebble``
     - the six temperatures, ``keffmatrix``, densities and heat flux against
       the closed forms; the constructor; the Maxwell-Eucken limits; the
       heated area :math:`3\alpha/r_s` and the lag during a heat-up
   * - ``powerOffCriterion``
     - ``fixedPower``, ``heatedPin``
     - ``fieldValueThreshold`` with delay, latch and restart from
       *uniform/powerOffCriterion*; ``timeThreshold`` on ``heatedPin``; power
       density set to 0 at the criterion

``fixedTemperatureFMU`` and ``interpolatedNuclearFuelPin`` have no test;
``nuclearFuelFMU`` is tested by ``tutorials/fmuCases/nuclearFuelFMU`` (FMI
build).

-------------------------------------------------------------------------------

.. _userguide_thermalhydraulics_powerModels_limitations:

Limitations
-----------

* The structure of a cell exchanges heat only with the fluid of its cell:
  there is no conduction between cells, except the matrix diffusion of
  ``lumpedNuclearStructure``. The pin models conduct heat only radially, with
  constant properties; the gap of ``nuclearFuelPin`` has no heat capacity.
* The time integration of the structure is first order (implicit Euler)
  whatever the ddt scheme, and the coupling with the fluid lags by one update
  within a time step (see `Coupling to the fluid`_).
* ``nuclearSteadyStatePebble`` has no heat capacity, so that its
  temperatures follow the power and the fluid at each update; its
  :math:`T_{fmax}` is not the hottest particle; its particle conductivity in
  the Maxwell-Eucken form leaves out the kernel; it gives no temperature to
  the neutronics.
* The node temperatures of ``heatedPin``, ``nuclearFuelPin`` and
  ``lumpedNuclearStructure`` are not carried by ``decomposePar`` and
  ``reconstructPar`` (see `Restart`_).
* All the types write their volume fraction as ``alpha.powerModel``; with
  two types in one mesh the file holds the values of one of them.
* The boundary values of ``T.fuelAvForNeutronics`` and
  ``T.cladAvForNeutronics`` are not updated after construction.
* ``fixedPower`` prints, for each zone, the power of all its zones;
  ``fixedPower`` and ``fixedTemperature`` compute :math:`t - \Delta t` of
  their profiles as the output time minus the time step in seconds (the two differ when *controlDict* sets a user time
  unit).
* ``heatedPin`` does not check that ``meshSize`` is at least 2.
* ``lumpedNuclearStructure``: the matrix diffusion is computed over the
  whole mesh, with the values that :math:`T_\mathrm{matrix}` holds outside
  the zones and boundary values one update older than the cell values (see
  `lumpedNuclearStructure`_).
* ``interpolatedNuclearFuelPin``: the heat flux it uses is computed by no
  code of the repository; ``interpolatedPowerDensity`` is computed over the
  whole mesh, including the cells where :math:`a` and :math:`\alpha` are 0;
  :math:`H = 0` is not guarded; the power-off criterion is ignored.
* ``fixedTemperatureFMU``: ``temperatureNameFromFMU`` is optional in the
  constructor and required at the first call of ``correctT``, which follows
  at construction; the power-off criterion is not evaluated, and its
  ``powerOff`` function, which sets :math:`a` to 0, is called by no code.
* Power of ``cellPowerDensityStructure`` in cells where no model reads it
  is not given to the fluid, without a message.
