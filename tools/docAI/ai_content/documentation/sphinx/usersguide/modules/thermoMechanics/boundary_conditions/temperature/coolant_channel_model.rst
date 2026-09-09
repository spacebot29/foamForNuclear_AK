Coolant Channel Model
=====================

The ``coolantChannel`` family of boundary conditions implements a one-dimensional
thermal-hydraulic model that couples a solid-wall patch to a flowing coolant channel.
The model integrates the axial evolution of the bulk coolant state and computes the
local wall heat-transfer coefficient (HTC) using a selectable correlation for each
boiling regime.

-------------------------------------------------------------------------------

Operating modes
---------------

Two operating modes are available. Select the mode using the ``enthalpyModel`` flag
in the boundary-condition dictionary:

.. list-table::
   :widths: 20 80
   :header-rows: 1

   * - Mode
     - Description
   * - ``enthalpyModel true`` *(default)*
     - **HEM integration.** The model integrates the one-dimensional Homogeneous
       Equilibrium Model (HEM) along the pin axis, starting from a user-supplied
       inlet condition (``inletTemperature``, ``coolantPressure``, and
       ``massFlowRate``). The bulk coolant enthalpy, temperature, and vapour quality
       are updated at each time step. This mode requires IF97 steam tables.
   * - ``enthalpyModel false``
     - **Prescribed bulk temperature.** The bulk coolant temperature is read directly
       from a user-supplied time × axial look-up table (``axialProfileDict``). No
       enthalpy integration is performed. This mode is useful when the coolant
       temperature distribution is known from a system code or an experiment.

-------------------------------------------------------------------------------

Boiling-regime map
------------------

In enthalpy-model mode, the local HTC is selected by comparing the current wall
temperature :math:`T_w` with several regime thresholds:

.. code-block:: text

   T0 (bulk)
    │
    ├─── T_w < T_ONB  →  single-phase (forced convection)
    │
    ├─── T_ONB ≤ T_w < T_CHF
    │       ├─ Q < 0  →  subcooled boiling
    │       └─ Q ≥ 0  →  saturated boiling
    │
    ├─── T_w = T_CHF  →  Critical Heat Flux transition
    │
    ├─── T_CHF < T_w < T_Leidenfrost  →  transition boiling
    │
    └─── T_w ≥ T_Leidenfrost  →  film boiling

where *Q* is the local steam quality.

-------------------------------------------------------------------------------

Available correlations
----------------------

All correlations are selected in the ``correlations`` sub-dictionary. Each key has
a C++ default, and the ``correlations {}`` block can be left completely empty to use
all defaults.

.. list-table::
   :widths: 18 28 12 42
   :header-rows: 1

   * - Key
     - Available values
     - Default
     - Notes
   * - ``singlePhase``
     - ``analyticalLaminar``, ``Gnielinski``, ``DittusBoelter``,
       ``TRACETubeNC``, ``TRACERodBundleNC``, ``ChurchillChu``
     - ``Gnielinski``
     - Used below :math:`T_\text{ONB}` and in superheated vapour (:math:`Q \ge 1`).
   * - ``onb``
     - ``Basu``, ``BerglesRohsenow``
     - ``Basu``
     - Determines the onset-of-nucleate-boiling temperature :math:`T_\text{ONB}`.
   * - ``subcooledBoiling``
     - ``Chen``, ``JensLottes``, ``Thom``, ``Rohsenow``
     - ``Rohsenow``
     - Active when :math:`T_\text{ONB} \le T_w < T_\text{CHF}` and :math:`Q < 0`.
   * - ``saturatedBoiling``
     - ``Chen``, ``SchrockGrossman``, ``Rohsenow``
     - ``Rohsenow``
     - Active when :math:`T_\text{ONB} \le T_w < T_\text{CHF}` and :math:`Q \ge 0`.
   * - ``chf``
     - ``EPRI``, ``GroeneveldTable``, ``Zuber``, ``ModifiedZuber``, ``GE``, ``None``
     - ``EPRI``
     - Sets the critical heat flux limit. ``GroeneveldTable`` requires an external
       table loaded through the ``chfDict`` sub-dictionary.
   * - ``leidenfrost``
     - ``GroeneveldStewartCorrected``, ``GroeneveldStewart``, ``Ohnishi``,
       ``Gotovskij``, ``Zuber``
     - ``GroeneveldStewartCorrected``
     - Determines the minimum film-boiling temperature :math:`T_\text{Leid}`.
       The ``Zuber`` variant uses a self-consistent film-boiling solve.
   * - ``transitionBoiling``
     - ``McDonoughMilichKing``, ``None``
     - ``McDonoughMilichKing``
     - Interpolates between the CHF and film-boiling HTC. Set to ``None`` to skip
       the transition regime.
   * - ``filmBoiling``
     - ``GroeneveldAnnular``, ``GroeneveldTubular``, ``BishopSandbergTong``,
       ``Frederking``, ``Sakurai``
     - ``Frederking``
     - Specifies the post-Leidenfrost film-boiling HTC.

-------------------------------------------------------------------------------

Geometry requirements
---------------------

The ``coolantChannel`` BC requires the mesh to contain **wedge patches** so that
the channel cross-section represented by the wedge geometry can be interpreted
consistently. The solver aborts during initialisation if no wedge patch is found.

The axial direction is taken from the ``pinDirection`` entry in the
``globalOptions`` object. If this entry is not present, the direction defaults to
:math:`\hat{z}`.

-------------------------------------------------------------------------------

See also
--------

- :ref:`coolantChannelfvPatchScalarField` — standard LWR coolant channel BC.
- :ref:`coolantChannelRIAfvPatchScalarField` — RIA-transient variant with
  Bessiron film-boiling corrections.
- :ref:`NaCoolantChannelfvPatchScalarField` — sodium-cooled variant using
  liquid-metal correlations.