.. _modules_thermalHydraulics_porousMedium_physicsModelsTwoPhase:

The *physicsModels* sub-dictionary for two-phase flows
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In twoPhase the *physicsModels* sub-dictionary of *phaseProperties* defines
the interaction of each fluid with the structure and of the two fluids with
each other. Its entries are:

- ``dragModels`` and ``heatTransferModels``, with one dictionary per pair:
  ``"<fluid1>.structure"`` and ``"<fluid2>.structure"`` (fluid-structure
  drag and wall heat transfer, one sub-dictionary per cell zone) and
  ``"<fluid1>.<fluid2>"`` (fluid-fluid drag; for the heat transfer one
  sub-dictionary per fluid, named as the fluid, for the two sides of the
  interface);
- ``twoPhaseDragMultiplierModel``: a two-phase friction multiplier, which
  replaces the fluid-structure drag of both fluids;
- ``virtualMassCoefficientModel``: the virtual-mass coefficient;
- ``pairGeometryModels``: for the pair ``"<fluid1>.<fluid2>"`` the
  ``dispersionModel`` and the ``interfacialAreaDensityModel`` (both
  required); for a pair ``"<fluid>.structure"`` the
  ``contactPartitionModel``;
- ``phaseChangeModel``: the mass transfer between the fluids, with its
  sub-dictionaries ``latentHeatModel`` and ``saturationModel``.

A pair dictionary may name the two members in either order
(``"liquid.vapour"`` or ``"vapour.liquid"``). Only the fluid-structure
dictionaries of ``dragModels`` and ``heatTransferModels`` are divided into
cell zones; all the other models apply to the whole mesh and take ``type``
directly. Where a zone dictionary is used, three options exist:

- ``type constant`` with the keyword ``value``;
- a single model chosen among those available;
- ``type byRegime``, with a model for each regime of a
  :ref:`regime map <modules_thermalHydraulics_porousMedium_regimeMapModels>`.

``constant`` and ``byRegime`` are also available for most of the models
that are not divided into zones (see
:ref:`constantModels <constantModels>` and
:ref:`byRegimeModels <byRegimeModels>`). The equations in which these models
enter are given in :ref:`userguide_thermalhydraulics_formulation_twoPhase`.

Available runtime selectable models include (the fluid-structure drag and
heat-transfer models are listed on the pages
:ref:`FSDragCoefficientModel <FSDragCoefficientModel>` and
:ref:`FSHeatTransferCoefficientModel <FSHeatTransferCoefficientModel>`):

.. toctree::
   :maxdepth: 1

   Fluid-fluid drag models <../../../../../cppapi/generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/FFDragCoefficientModel>
   Fluid-fluid heat transfer models <../../../../../cppapi/generated/porousMediaModels/physicsModels/heatTransferModels/FFHeatTransferCoefficientModels/FFHeatTransferCoefficientModel>
   Two-phase drag multiplier models <../../../../../cppapi/generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/twoPhaseDragMultiplierModel>
   Virtual mass coefficient models <../../../../../cppapi/generated/porousMediaModels/physicsModels/virtualMassModels/virtualMassCoefficientModels/virtualMassCoefficientModel>
   Dispersion models <../../../../../cppapi/generated/porousMediaModels/physicsModels/dispersionModels/dispersionModel>
   Interfacial area density models <../../../../../cppapi/generated/porousMediaModels/physicsModels/interfacialAreaModels/interfacialAreaModel>
   Contact partition models <../../../../../cppapi/generated/porousMediaModels/physicsModels/contactPartitionModels/contactPartitionModel>
   Phase change models <../../../../../cppapi/generated/porousMediaModels/physicsModels/phaseChangeModels/phaseChangeModel>
   Latent heat models <../../../../../cppapi/generated/porousMediaModels/physicsModels/latentHeatModels/latentHeatModel>
   Saturation models <../../../../../cppapi/generated/porousMediaModels/physicsModels/saturationModels/saturationModel>

.. raw:: html

   <div style="margin-top: 1.5em;"></div>


Conventions
"""""""""""

**Phase fractions.** ``alpha.<fluid>`` is a fraction of the cell volume, so
that the phase fractions of the two fluids add up to 1 - ``alpha.structure``.
The correlations use the normalised fractions
``normalized.alpha.<fluid>`` (fractions of the free volume) and the
interstitial velocities ``U.<fluid>``.

**Fluid-fluid drag.** The models return a factor :math:`f_d`, and the drag
coefficient is

.. math::

   K_d = (\alpha_1 + \alpha_2)\, \frac{\rho_c\, |\mathbf{U}_1 - \mathbf{U}_2|}{2\, d}\, f_d,
   \qquad
   Re = \max\left( \frac{|\mathbf{U}_1 - \mathbf{U}_2|\, d}{\nu_c},\ Re_\mathrm{min} \right)

with :math:`\rho_c` and :math:`\nu_c` the density and kinematic viscosity of
the continuous fluid, :math:`d` the diameter of the dispersed fluid (from its
``dispersedDiameterModel``) and :math:`Re_\mathrm{min}` =
``residualFluidFluidRe`` (top level of *phaseProperties*, default 10). The
force on fluid 1 per unit volume is :math:`K_d (\mathbf{U}_2 - \mathbf{U}_1)`.
:math:`K_d` is limited from below by ``minKdFF`` (``PIMPLE``, default
1 kg/(m\ :sup:`3` s)), also when no fluid-fluid drag model is given, and,
with ``maxKdFF`` and ``maxAlphaKdFF``, by a limit that rises to ``maxKdFF``
where one phase vanishes. The formula of :math:`f_d` and of the resulting
:math:`K_d` of each model is on its page; for instance ``SchillerNaumann``
gives :math:`K_d = (1-\alpha_s)\,0.75\, C_D \max(a_d, \alpha_r)\, \rho_c
|\mathbf{U}_r|/d`, with :math:`a_d` the normalised fraction of the dispersed
phase and :math:`\alpha_r` the larger ``residualAlpha`` of the two fluids.

**Fluid-structure drag.** Without a multiplier, the drag of each fluid comes
from its own correlation of ``"<fluid>.structure"``, with the prefactor
:math:`(1-\alpha_s)\,\rho_k |\mathbf{U}_k|/(2 D_h)` and the Reynolds number
:math:`\tilde{\alpha}_k |\mathbf{U}_k| D_h/\nu_k` (superficial velocity in
the free volume); it is not multiplied by the contact partition. With a
``twoPhaseDragMultiplierModel``, the drag of the ``multiplierFluid`` gives
the single-phase friction of that fluid alone, the multiplier
:math:`\phi^2` scales it, and the result :math:`K_{tot}U` (field ``KdTotU``)
replaces the drag of both fluids: fluid :math:`k` receives the friction
force :math:`f_k K_{tot}U`, with :math:`f_k` its contact partition. Where
the multiplier fluid vanishes :math:`K_{tot}U` goes to zero, and
``dryoutModel`` gives the other fluid alone its friction on the dry wall
(field ``KdOtherU``), computed with the drag model of that fluid, which is
therefore required (see
:ref:`twoPhaseDragMultiplierModel <twoPhaseDragMultiplierModel>`).

**Martinelli parameter.** The multipliers and the Chen flow enhancement
factor use the turbulent-turbulent Martinelli parameter of each fluid,

.. math::

   X_1 = \left(\frac{\mu_1}{\mu_2}\right)^{0.1}
   \left(\frac{x_1}{x_2}\right)^{0.9}
   \left(\frac{\rho_2}{\rho_1}\right)^{0.5},
   \qquad
   x_k = \frac{\alpha_k \rho_k |\mathbf{U}_k|}{\sum_j \alpha_j \rho_j |\mathbf{U}_j|}

(field ``XLM.<fluid>``; :math:`X_2` with the indices swapped), limited by
``minXLM`` and ``maxXLM`` of the dictionary of each fluid (defaults
:math:`10^{-4}` and 1/``minXLM``) and then scaled so that
:math:`X_1 X_2 = 1`.

**Wall heat transfer.** Every fluid-structure heat-transfer coefficient,
including those of the boiling models, is referred to :math:`T_w - T_k`,
the wall temperature minus the temperature of the fluid of the pair, and is
multiplied by the contact partition :math:`f_k` (field ``f.<k>.structure``).
A fluid-structure pair without ``contactPartitionModel`` gets
``complementary``, :math:`1 - f_j`. With ``constant 1`` for the liquid, as
in the tutorials, the vapour has :math:`f = 0`: its wall heat transfer is
zero whatever its models and, with a multiplier, its wall friction is only
that of ``dryoutModel``.

**Interfacial heat transfer.** The heat received by fluid :math:`k` from
the interface is :math:`a_i H^i_k (T_i - T_k)`, with :math:`a_i` the
interfacial area density, :math:`H^i_k` the coefficient of the
sub-dictionary of fluid :math:`k` in ``heatTransferModels/"<fluid1>.<fluid2>"``
and :math:`T_i` the interfacial temperature (field ``T.interface``). Give
the sub-dictionaries of both fluids: the coefficient of fluid 2 is built
only when that of fluid 1 exists.

**Phase change.** :math:`\dot{m}` (field ``dmdt.<fluid1>.<fluid2>``) is
positive from fluid 1 to fluid 2; the latent heat :math:`L` is positive when
fluid 1 is the liquid and negative otherwise, so that ``heatDriven`` gives
:math:`\dot{m} = (q_1 + q_2)/L` with :math:`q_k = a_i H^i_k (T_k - T_i)`
for either order of the fluids. :math:`T_i` is the saturation temperature
of the ``saturationModel`` at the cell pressure. The fluid that loses mass
loses it at its own energy and the other gains it at its energy at
:math:`T_i`. The energy of the two fluids is conserved only if the fluid
that loses mass is at saturation or ``adjust true`` is set in
``latentHeatModel`` (see :ref:`phaseChangeModel <phaseChangeModel>`); the
tutorials with sodium set ``adjust true``, those with water do not. Energy
balances computed from the enthalpies close only if the enthalpies of the
two fluids at :math:`T_i`, including the formation enthalpies ``Hf`` of the
thermophysical models, differ by :math:`L`; the code checks this once and
warns above 2 % (set ``Hf`` of the vapour accordingly). The solution does
not depend on it.


Wall boiling
""""""""""""

``superpositionNucleateBoiling`` adds a forced-convection and a pool-boiling
coefficient, :math:`F h_{FC} + S h_{PB}`, with no onset of boiling and no
wall vapour generation. The multi-regime models (``multiRegimeBoiling``,
``multiRegimeBoilingTRACE``, ``multiRegimeBoilingTRACECHF``) follow the
boiling curve of TRACE on the liquid side, with the wall temperature
:math:`T_w`:

- below the onset of nucleate boiling :math:`T_{ONB}` (from
  ``nucleateBoilingOnsetModel``, :math:`T_\mathrm{sat}` without it): forced
  convection :math:`F h_{FC}`, or film condensation below
  :math:`T_\mathrm{sat}` with ``filmCondensationModel``;
- nucleate boiling up to the temperature of the critical heat flux
  :math:`T_{CHF}`: :math:`q_{NB} = [q_{FC}^3 + (q_{PB} - q_{BI})^3]^{1/3}`,
  with a part of :math:`q_{NB} - q_{FC}` (``subCooledBoilingFractionModel``)
  producing vapour at the wall;
- ``multiRegimeBoilingTRACECHF`` only: :math:`T_{CHF}` from the
  ``criticalHeatFluxModel`` through the Gorenflo correlation for water,
  transition boiling up to the Leidenfrost temperature of
  ``leidenfrostModel``, and film boiling above it with the
  ``annularFlowModel`` (``CachardLiquid``). ``multiRegimeBoilingVapourTRACE``
  gives the wall heat transfer of the vapour in these two regimes; it needs
  ``multiRegimeBoilingTRACECHF`` on the liquid, the liquid as fluid 1, and a
  non-zero contact partition of the vapour.

The sub-dictionaries are named:

.. list-table::
   :widths: 34 66
   :header-rows: 1

   * - Model
     - Sub-dictionaries
   * - ``superpositionNucleateBoiling``
     - ``forcedConvection``, ``poolBoiling``, ``flowEnhancementFactor``,
       ``suppressionFactor`` (all required; no ``Model`` suffix)
   * - ``multiRegimeBoiling``
     - ``forcedConvectionModel``, ``poolBoilingModel``,
       ``flowEnhancementFactorModel`` (required); ``suppressionFactorModel``,
       ``nucleateBoilingOnsetModel``, ``subCooledBoilingFractionModel``,
       ``filmCondensationModel`` (optional); also ``superpositionExponent``
       and ``heatFluxSuperposition``
   * - ``multiRegimeBoilingTRACE``
     - ``forcedConvectionModel``, ``poolBoilingModel``,
       ``flowEnhancementFactorModel``, ``suppressionFactorModel`` (required;
       the last is not used); ``nucleateBoilingOnsetModel``,
       ``subCooledBoilingFractionModel``, ``filmCondensationModel``
       (optional)
   * - ``multiRegimeBoilingTRACECHF``
     - as ``multiRegimeBoilingTRACE``, plus ``criticalHeatFluxModel``,
       ``leidenfrostModel``, ``annularFlowModel`` (optional) and
       ``absoluteSurfaceRoughness``
   * - ``multiRegimeBoilingVapourTRACE``
     - ``annularFlowModel``

The wall vapour generation of the multi-regime TRACE models is divided by
:math:`|L|`, so that fluid 1 must be the liquid.


Models for one fluid
""""""""""""""""""""

Several models contain constants of a given fluid; they do not check the
fluid:

.. list-table::
   :widths: 25 75
   :header-rows: 1

   * - Fluid
     - Models
   * - water
     - ``Gorenflo`` (critical pressure 22.09 MPa), the critical-heat-flux
       temperature of ``multiRegimeBoilingTRACECHF``, ``GroeneveldStewart``,
       saturation ``water`` and ``waterTRACE``, latent heat ``water``
   * - sodium
     - ``Shah`` (critical pressure 35 MPa), saturation ``BrowningPotter``,
       latent heat ``FinkLeibowitz``, multipliers ``Kaiser74``,
       ``Kaiser88``, ``KottowskiSavatteri``, drag ``Autruffe``,
       ``NoKazimi`` (drag, interfacial area, heat transfer)
   * - potassium
     - multiplier ``ChenKalish``

``lookUpTableCHF``, ``CachardLiquid`` and ``CachardVapour`` look up fields
by name and need the fluids to be named ``liquid`` and ``vapour``. The
regime map ``twoParameters`` stops the run where the point of the two fields
is outside all its polygons (see
:ref:`twoParameters <twoParameters>`); extend the map beyond the range the
fields can reach.


Example
"""""""

Sodium boiling in a pin bundle (from the tutorial ``1D_boiling``, shortened):

.. code :: cpp

   physicsModels
   {
      dragModels
      {
         "liquid.vapour"
         {
               type    SchillerNaumann;
         }

         "liquid.structure"
         {
               "low:mid:top"
               {
                  type    ReynoldsPower;
                  coeff   2;      // coeff A in A*Re^b
                  exp     -0.125; // coeff b in A*Re^b
               }
         }

         "vapour.structure"     // vapour alone, used by dryoutModel
         {
               "low:mid:top"
               {
                  type    ReynoldsPower;
                  coeff   2;
                  exp     -0.125;
               }
         }
      }

      twoPhaseDragMultiplierModel
      {
         type                Kaiser88;
         multiplierFluid     liquid;
         dryoutModel         vapourFloor;  // default
      }

      heatTransferModels
      {
         "liquid.vapour"
         {
               "liquid"
               {
                  type    NusseltReynoldsPrandtlPower;
                  const   10;
                  coeff   0;
                  expRe   0;
                  expPr   0;
               }
               "vapour"
               {
                  type    NusseltReynoldsPrandtlPower;
                  const   10;
                  coeff   0;
                  expRe   0;
                  expPr   0;
               }
         }

         "liquid.structure"
         {
               "mid"
               {
                  type                superpositionNucleateBoiling;
                  forcedConvection
                  {
                     type            NusseltReynoldsPrandtlPower;
                     const           7.48467;
                     coeff           0.02994;
                     expRe           0.77;
                     expPr           0.77;
                  }
                  poolBoiling
                  {
                     type                    Shah;
                     useExplicitHeatFlux     false;
                  }
                  flowEnhancementFactor
                  {
                     type            COBRA-TF;
                  }
                  suppressionFactor
                  {
                     type            COBRA-TF;
                  }
               }
         }
      }

      virtualMassCoefficientModel
      {
         type    constant;
         value   0.1;
      }

      pairGeometryModels
      {
         "liquid.vapour"
         {
               dispersionModel
               {
                  type        byRegime;
                  regimeMap   "slugMist";
                  "slug"
                  {
                     type            constant;
                     dispersedPhase  "vapour";
                  }
                  "mist"
                  {
                     type            constant;
                     dispersedPhase  "liquid";
                  }
               }

               interfacialAreaDensityModel
               {
                  type        spherical;
               }
         }

         "liquid.structure"
         {
               contactPartitionModel
               {
                  type        byRegime;
                  regimeMap   "slugMist";
                  "slug"
                  {
                     type        constant;
                     value       1.0;
                  }
                  "mist"
                  {
                     type        constant;
                     value       0.1;
                  }
               }
         }
      }

      phaseChangeModel
      {
         type                heatDriven;
         mode                conductionLimited;

         latentHeatModel
         {
               type        FinkLeibowitz;
               adjust      true;
         }

         saturationModel
         {
               type        BrowningPotter;
         }
      }
   }


.. note::

    Anisotropic pressure drops can be set using three different
    correlations for the three local axes (see
    :ref:`the physicsModels sub-dictionary <modules_thermalHydraulics_porousMedium_physicsModels>`).
    The hydraulic diameter can be made anisotropic in the directional
    Reynolds numbers with the keyword ``localDhAnisotropy`` of
    :ref:`the structureProperties sub-dictionary <modules_thermalHydraulics_porousMedium_structureProperties>`.
