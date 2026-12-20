.. _userguide_thermalhydraulics_formulation:

Formulation
===========

This page gives the equations of the porous-medium solver ``onePhase`` as
the code assembles them, with the field or keyword of each symbol and the
place of each term in the code. The algorithm that solves them is described
in :ref:`userguide_thermalhydraulics_solvers` and
:ref:`userguide_thermalhydraulics_discretizationSolution`. The equations of
``rhoPimpleFoam`` are those of OpenFOAM's rhoPimpleFoam (see
:ref:`userguide_thermalhydraulics_solvers`). All quantities are in SI
units.

File names refer to *applications/modules/thermalHydraulics/onePhase/include/equations/*
(``UEqn_1p.H``, ``pEqn_1p.H``, ``pEqnf_1p.H``, ``EEqn_1p.H`` and the
routines in *pEqnRoutines/*) and to *src/porousMediaModels/*.

-------------------------------------------------------------------------------

Porous-medium variables
-----------------------

Each cell holds a fluid and, in the zones of *structureProperties*, a
stationary structure that the mesh does not resolve (pins, tubes, plates).
The structure occupies the volume fraction :math:`\alpha_s` (field
``alpha.structure``, keyword ``volumeFraction``), constant in time. The
fluid fraction is

.. math::

   \alpha = 1 - \alpha_s

(``onePhase.C``, constructor). In cells of no zone of *structureProperties*
:math:`\alpha = 1` (clear fluid) and the equations below reduce to those of
a compressible, buoyant, clear fluid.

The solved velocity :math:`\mathbf{U}` (field ``U``) is the interstitial
velocity, the mean velocity of the fluid in the pores. The superficial
(Darcy) velocity is :math:`\alpha \mathbf{U}`. Three face fluxes are kept:

* :math:`\phi = \mathbf{U}_f \cdot \mathbf{S}_f` [m\ :sup:`3`/s], field
  ``phi.fluid``: the interstitial flux, with :math:`\mathbf{S}_f` the face
  area vector;
* :math:`\phi_\alpha = \alpha_f\,\phi` [m\ :sup:`3`/s], field ``alphaPhi``:
  the volume of fluid that crosses the face per unit time;
* :math:`\dot{m} = \rho_f\,\phi_\alpha` [kg/s], field ``alphaRhoPhi``: the
  mass flow rate through the face (used by function objects such as
  ``massFlow`` and ``TBulk``).

The subscript :math:`f` denotes the linear interpolation to the faces.

The hydraulic diameter :math:`D_h` (field ``Dh``, keyword ``Dh`` of the zone
dictionary) is that of the structure, constant in time; it is
:math:`10^{-15}` m in cells of no zone. The Reynolds and Prandtl numbers of
the fluid-structure correlations are (``FSPair::correct``, ``fluid.C``)

.. math::

   Re = \frac{\rho\,|\mathbf{U}|\,D_h}{\mu}, \qquad
   Pr = \frac{c_p\,\mu}{\kappa}

with :math:`\mu`, :math:`c_p` and :math:`\kappa` the viscosity, heat
capacity and thermal conductivity of the fluid. The code writes
:math:`Re = \tilde{\alpha}\,|\mathbf{U}|\,D_h/\nu`, with
:math:`\tilde{\alpha}` = ``fluid_.normalized()`` the fraction of the fluid
volume occupied by the phase, :math:`\alpha/(1-\alpha_s)`, which is 1 in
onePhase (it differs from 1 in twoPhase only). :math:`Re` is limited from
below by ``residualFluidStructureRe`` (default 10) and written as field
``Re``. The directional Reynolds numbers of the local axes :math:`i = x, y,
z` of a zone are

.. math::

   Re_i = \max\left( \frac{\rho\,|(\mathbf{R}\,\mathbf{U})_i|\,a_i D_h}{\mu},
   \ Re_\mathrm{min} \right)

with :math:`\mathbf{R}` the rotation from the global to the local frame
(field ``R.globalToLocal``, set by ``localX`` and ``localZ``),
:math:`a_i` the components of ``localDhAnisotropy`` (default 1) and
:math:`Re_\mathrm{min}` = ``residualFluidStructureRe``. They are used only by
the drag models of the directional form (``localX``, ``localY``,
``localZ``; see `Drag`_).

-------------------------------------------------------------------------------

Notation
--------

.. list-table::
   :widths: 16 40 18 26
   :header-rows: 1

   * - Symbol
     - Meaning
     - Unit
     - Field or keyword
   * - :math:`\alpha_s`, :math:`\alpha`
     - structure and fluid volume fractions
     - \-
     - ``alpha.structure``; ``volumeFraction``
   * - :math:`\mathbf{U}`
     - interstitial velocity
     - m/s
     - ``U``
   * - :math:`p`, :math:`p_{rgh}`
     - pressure, pressure minus :math:`\rho\,gh`
     - Pa
     - ``p``, ``p_rgh``
   * - :math:`gh`
     - :math:`\mathbf{g}\cdot\mathbf{x} + |\mathbf{g}|\,h_\mathrm{ref}`
     - m\ :sup:`2`/s\ :sup:`2`
     - ``g``, ``hRef`` (*constant/<region>*)
   * - :math:`\rho`, :math:`\psi`
     - density, compressibility :math:`\partial\rho/\partial p`
     - kg/m\ :sup:`3`, s\ :sup:`2`/m\ :sup:`2`
     - ``thermo:rho``; thermophysical model
   * - :math:`h`, :math:`e`, :math:`T`
     - specific enthalpy or internal energy, temperature
     - J/kg, K
     - ``h`` or ``e``, ``T``
   * - :math:`\nu_\mathrm{eff}`, :math:`\alpha_\mathrm{eff}`
     - effective kinematic viscosity, effective thermal diffusivity of the
       energy variable (:math:`\kappa/c_p + \alpha_t` for :math:`h`)
     - m\ :sup:`2`/s, kg/(m s)
     - turbulence model, thermophysical model
   * - :math:`\boldsymbol{\tau}`
     - tortuosity tensor
     - \-
     - ``localTortuosity``
   * - :math:`D_h`
     - hydraulic diameter
     - m
     - ``Dh``
   * - :math:`\mathbf{K}_d`
     - fluid-structure drag tensor
     - kg/(m\ :sup:`3` s)
     - ``Kd``
   * - :math:`f`, :math:`f_i`
     - Darcy friction factor, of the local axis :math:`i`
     - \-
     - ``dragModels``
   * - :math:`\mathbf{S}_p`
     - momentum source of a pump
     - N/m\ :sup:`3`
     - ``pump/momentumSource``
   * - :math:`H`
     - fluid-structure heat-transfer coefficient
     - W/(m\ :sup:`2` K)
     - ``htc``; ``heatTransferModels``
   * - :math:`a_k`
     - heated area per unit volume of the active structure, the passive
       structure or a heat exchanger
     - 1/m
     - ``volumetricArea.activeStructure``, ``volumetricArea.passiveStructure``,
       ``iA.HX``
   * - :math:`T_k`
     - surface temperature of structure :math:`k`
     - K
     - ``T.activeStructure``, ``T.passiveStructure``, ``T.HX``
   * - :math:`q'''_\ell`
     - power per unit cell volume deposited in the fluid
     - W/m\ :sup:`3`
     - ``cellPowerDensityLiquid``
   * - :math:`\dot{m}_\mathrm{err}`
     - continuity error
     - kg/(m\ :sup:`3` s)
     - ``contErr``

-------------------------------------------------------------------------------

Continuity
----------

The fluid mass balance is

.. math::

   \frac{\partial (\alpha \rho)}{\partial t}
   + \nabla \cdot (\alpha \rho \mathbf{U}) = S_m

with :math:`S_m` the mass source of the fvOptions. It is not solved as a
separate equation: it is the pressure equation (see
:ref:`userguide_thermalhydraulics_discretizationSolution`). Its residual
with the present fields is the continuity error (``onePhase::correctContErr``)

.. math::

   \dot{m}_\mathrm{err} = \frac{\partial (\alpha \rho)}{\partial t}
   + \nabla \cdot \dot{m} - S_m

which enters the momentum and energy equations so that they are solved in
advective form: a continuity error does not then create a source of
momentum or energy. The log reports its volume average divided by
:math:`\rho` and, at the final outer iteration, its cumulative integral
over the domain divided by the domain volume.

-------------------------------------------------------------------------------

Momentum
--------

The momentum balance of the fluid, per unit volume of the cell, is

.. math::

   \frac{\partial (\alpha \rho \mathbf{U})}{\partial t}
   + \nabla \cdot (\alpha \rho \mathbf{U}\mathbf{U})
   - \dot{m}_\mathrm{err}\,\mathbf{U}
   - \nabla \cdot \left[ \alpha \rho \nu_\mathrm{eff}\,\boldsymbol{\tau} \cdot
     \left( \nabla \mathbf{U} + (\nabla \mathbf{U})^T
     - \tfrac{2}{3} (\nabla \cdot \mathbf{U})\,\mathbf{I} \right) \right]
   + \mathbf{K}_d \cdot \mathbf{U}
   = - \alpha \nabla p_{rgh} - \alpha\, gh\, \nabla \rho_b
   + \alpha\,\mathbf{S}_p + \mathbf{S}_U

with :math:`p = p_{rgh} + \rho\, gh`. The terms are assembled as follows.

.. list-table::
   :widths: 30 70
   :header-rows: 1

   * - Term
     - Code
   * - time derivative
     - ``UEqn_1p.H``, ``fvm::ddt(alpha, rho, U)``, in the modes
       ``cellCentered`` and ``cellCenteredFaceReconstruction``. In the mode
       ``faceCentered`` it is a first-order implicit time derivative of the
       face flux in ``pEqnf_1p.H`` (see
       :ref:`userguide_thermalhydraulics_discretizationSolution`).
   * - convection, continuity error
     - ``UEqn_1p.H``, ``fvm::div(alphaRhoPhi, U)`` (scheme
       ``div(alphaRhoPhi,U)``) and ``fvm::SuSp(-contErr, U)``
   * - viscous and turbulent stress
     - ``UEqn_1p.H``: implicit Laplacian of :math:`\alpha\rho\nu_\mathrm{eff}
       \boldsymbol{\tau}` and explicit divergence of the transpose part
       (scheme ``div(alphaRhoPhiNu,U)``); :math:`\boldsymbol{\tau} =
       \mathbf{I}` when no zone sets ``localTortuosity``
   * - drag
     - ``UEqn_1p.H``: implicit isotropic part ``fvm::Sp(tr(Kd)/3, U)`` and
       explicit deviatoric part ``dev(Kd) & U``
   * - pressure, buoyancy, pump
     - in the face fluxes of the pressure equation only (there is no
       momentum predictor): ``pEqnRoutines/calcPhiSbyA_1p.H`` (buoyancy,
       pump) and ``pEqnRoutines/solveP_rgh_1p.H`` (pressure); they enter
       the cell velocity through its reconstruction from the corrected
       fluxes
   * - :math:`\mathbf{S}_U`
     - fvOptions, ``fvOptions_(alpha, rho, U)`` in ``UEqn_1p.H``

**Gravity.** The buoyancy term is the face flux
:math:`-gh_f\,(\nabla \rho_b)_f \cdot \mathbf{S}_f` of OpenFOAM's
buoyantPimpleFoam, with :math:`gh` from ``g`` and the optional ``hRef``
(:ref:`userguide_thermalhydraulics_g`). :math:`\rho_b` is the density of the
thermophysical model. With the Boussinesq equation of state (detected from
the type of ``equationOfState``), :math:`\rho_b` follows the temperature
while :math:`\rho` in all the other terms, in :math:`\mathbf{K}_d` and in
:math:`p = p_{rgh} + \rho\, gh` is the constant ``rho0`` of
*thermophysicalProperties* (``fluid::rho(bool)``). Otherwise both are the
density of the thermophysical model.

**Pump.** :math:`\mathbf{S}_p` is the ``momentumSource`` of the ``pump``
sub-dictionary of a zone (see :ref:`pump <pump>`), times its time profile.
It enters the face flux as :math:`\alpha\,\mathbf{S}_p`, so that it acts as
a pressure gradient in the fluid: :math:`|\mathbf{S}_p|` is the pressure rise
per unit length of the pump zone [Pa/m].

Drag
~~~~

The drag tensor is computed by ``FSPair::correct`` and
``FSDragFactor::correctField`` in the cells of each zone of ``dragModels``,
and is zero elsewhere. With an isotropic model (``type`` in the zone
dictionary)

.. math::

   \mathbf{K}_d = \frac{\alpha\,\rho\,\max(|\mathbf{U}|, u_\mathrm{min})}{2 D_h}
   \, f(Re)\;\mathbf{I}

The factor :math:`(1-\alpha_s)` of the code (``alphas_`` is the structure)
is :math:`\alpha`, the fluid fraction; in twoPhase it is the total fluid
fraction. :math:`u_\mathrm{min}` is ``minMagU`` of ``PIMPLE`` (default 0).
:math:`f` is a Darcy friction factor: with :math:`\mathbf{K}_d` balanced by
the pressure term :math:`\alpha \nabla p` in fully developed flow, the
pressure gradient in the fluid is

.. math::

   |\nabla p| = \frac{f}{D_h}\,\frac{\rho\,|\mathbf{U}|^2}{2}

with the interstitial velocity, as in the correlations of
:ref:`modules_thermalHydraulics_porousMedium_physicsModels` (for a laminar
circular tube :math:`f = 64/Re`; a Fanning factor must be multiplied by 4).

With the directional form (``localX``, ``localY``, ``localZ`` in the zone
dictionary) the tensor is diagonal in the local frame of the zone:

.. math::

   \mathbf{K}_{d,\mathrm{local}} =
   \frac{\alpha\,\rho\,\max(|\mathbf{U}|, u_\mathrm{min})}{2 D_h}\,
   \mathrm{diag}\left( f_x(Re_x),\ f_y(Re_y),\ f_z(Re_z) \right),
   \qquad
   \mathbf{K}_d = \mathbf{R}^T\, \mathbf{K}_{d,\mathrm{local}}\, \mathbf{R}

The prefactor uses the magnitude of the velocity and the scalar
:math:`D_h`; each :math:`f_i` uses the directional Reynolds number
:math:`Re_i`, so that ``localDhAnisotropy`` changes the drag only through
the friction factors. A direction without a dictionary keeps its previous
component (zero, or that of the field ``Kd`` read from the start time).
Before the models, the tensor of
the previous call is rotated back to the local frame and reduced to its
diagonal, so that the relaxation acts on the local components. Each local
diagonal component is limited from below by ``minKdFS`` of ``PIMPLE`` (0:
no limit), and :math:`\mathbf{K}_d` is relaxed with the field relaxation
factor of ``Kd``, if one is given. In the final outer iteration OpenFOAM
looks up ``KdFinal`` instead, so a factor given as ``Kd`` alone does not act
there (the written field is then unrelaxed); ``"Kd.*"`` sets both.
Off-diagonal terms arise only from the
rotation, and enter the momentum equation explicitly.

-------------------------------------------------------------------------------

Energy
------

The energy balance of the fluid, with :math:`h` or :math:`e` as the energy
variable (``energy`` in *thermophysicalProperties*), is (``EEqn_1p.H``)

.. math::

   \frac{\partial (\alpha \rho h)}{\partial t}
   + \nabla \cdot (\dot{m}\, h) - \dot{m}_\mathrm{err}\, h
   - \nabla \cdot \left( \alpha\, \boldsymbol{\tau}\, \alpha_\mathrm{eff}
     \nabla h \right)
   + W_p + W_K
   = \alpha \rho\, \mathbf{U} \cdot \mathbf{g} + Q_s
   + q'''_\ell + S_h

with :math:`h` replaced by :math:`e` for the internal energy. The diffusion
coefficient is the product of the face values of :math:`\alpha` and of
:math:`\boldsymbol{\tau}\,\alpha_\mathrm{eff}`, with
:math:`\alpha_\mathrm{eff}` = ``thermo.alphaEff(alphat)`` (the turbulent
part :math:`\alpha_t` from the turbulence model). The convection term uses
the scheme ``div(alphaRhoPhi,he)``. :math:`S_h` is the fvOptions source.

**Pressure work** :math:`W_p`. With :math:`h`,
:math:`W_p = -\alpha\, \partial p / \partial t`, included when ``dpdt`` is
true in *thermophysicalProperties*. With :math:`e`,

.. math::

   W_p = \nabla \cdot (\phi_\alpha\, p)
   + \left( \frac{\partial \alpha}{\partial t}
   - \frac{\dot{m}_\mathrm{err}}{\rho} \right) p

as in OpenFOAM's AnisothermalPhaseModel (scheme ``div(alphaPhi,p)``).
Both are explicit.

**Kinetic energy** :math:`W_K`. With ``includeKineticEnergy`` true in
*controlDict* (the default), with :math:`K = |\mathbf{U}|^2/2`,

.. math::

   W_K = \frac{\partial (\alpha \rho K)}{\partial t} + \nabla \cdot
   (\dot{m}\, K) - \dot{m}_\mathrm{err}\, K

explicit, with the scheme ``div(alphaRhoPhi,K)``. The gravity work
:math:`\alpha \rho\, \mathbf{U} \cdot \mathbf{g}` is included in any case,
as in buoyantPimpleFoam.

**Power deposited in the fluid.** :math:`q'''_\ell` is the field
``cellPowerDensityLiquid``, a power per unit cell volume (liquid fuel, or the
secondary power of a solid-fuel reactor), mapped from the neutronics or read
from the start time.

**Heat exchanged with the structure** (``structure::linearizedSemiImplicitHeatSource``).
The heat received by the fluid per unit cell volume is

.. math::

   Q_s = \sum_k a_k\, H\, (T_k - T)

summed over the active structure (power model), the passive structure and
the heat exchangers of the cell, with :math:`H` the heat-transfer
coefficient ``htc`` of ``heatTransferModels``. The fluid temperature is
linearised around the previous iterate (:math:`T^*`, :math:`h^*`) with
:math:`T \approx T^* + (h - h^*)/c_p`:

.. math::

   Q_s = \sum_k a_k H \left( T_k - T^* + \frac{h^*}{c_p} \right)
   - \left( \sum_k \frac{a_k H}{c_p} \right) h

so that the second part is implicit in :math:`h` (``fvm::Sp``). The
linearisation uses :math:`c_p` also when :math:`e` is solved; it changes
the convergence, not the converged solution. The heat exchangers enter only
after their temperature has been set once (``T.HX`` above
:math:`10^{-69}` somewhere), that is from the second energy solve on.

The heat-transfer coefficient of the single-phase correlations is
:math:`H = Nu\,\kappa / D_h`, with :math:`Nu` a function of :math:`Re` and
:math:`Pr` (see
:ref:`FSHeatTransferCoefficientModel <FSHeatTransferCoefficientModel>`); it
is zero in the cells of no zone of ``heatTransferModels``, and it is relaxed
with the field relaxation factor of ``htc``, if one is given (``htcFinal`` in
the final outer iteration, as for ``Kd``).

-------------------------------------------------------------------------------

Structure
---------

The structure exchanges heat only with the fluid of its own cell: there is
no conduction between cells. The solver passes to the structure the
products :math:`H\,T^*` and :math:`H` of each cell, with the fluid
temperature :math:`T^*` from before the energy solve of the iteration
(``structure::correct``, called at the end of ``EEqn_1p.H``).

* **Active structure.** The power model of the zone (``powerModel``)
  computes the temperature distribution of the structure (for instance
  the radial conduction in a fuel pin, ``nuclearFuelPin``), with its power
  (``cellPowerDensityStructure``, a power per unit cell volume, or its own
  input; ``nuclearFuelPin`` divides it by the fuel fraction of its pins,
  :math:`\alpha (r_{fo}^2 - r_{fi}^2)/r_{co}^2`, ``lumpedNuclearStructure`` by
  :math:`\alpha`), and returns the
  surface temperature :math:`T_\mathrm{act}` (field ``T.activeStructure``)
  and the heated area per unit volume :math:`a_\mathrm{act}`. With
  ``implicitWallHeatFlux`` (``fixedPower``), the model also receives the
  derivative of the wall heat flux with respect to the wall temperature,
  :math:`H + (\partial H/\partial T_w)(T_w - T^*)`. The equations of each
  model, the power it reads and per which volume, the fields it gives to the
  neutronics and what it reads at a restart are on the page
  :ref:`userguide_thermalhydraulics_powerModels`; the entries are on the
  pages of the models (:doc:`powerModel <../../../cppapi/generated/porousMediaModels/phaseModels/structureModels/powerModels/powerModel>`).
* **Passive structure** (``passiveProperties``): a heat capacity per unit
  volume :math:`C = \alpha_\mathrm{pas}\,(\rho c_p)_\mathrm{pas}` (limited
  from below by :math:`10^{-69}` J/(m\ :sup:`3` K)) at uniform temperature,

  .. math::

     C\, \frac{T_\mathrm{pas}^{n+1} - T_\mathrm{pas}^n}{\Delta t}
     = a_\mathrm{pas}\, H \left( T^* - T_\mathrm{pas}^{n+1} \right)

  solved cell by cell (implicit Euler, whatever the ddt scheme).
* **Heat exchangers** (``heatExchangers``): the temperature ``T.HX`` of the
  secondary side, from the heat exchanger model (see
  :ref:`heatExchanger <heatExchanger>`).

The wall temperature ``T.wall`` is :math:`T_\mathrm{act}`, and the field
``heatFlux.structure`` is :math:`H\,(T_\mathrm{wall} - T^*)` [W/m\ :sup:`2`].

-------------------------------------------------------------------------------

Thermophysical properties
-------------------------

:math:`\rho`, :math:`\psi`, :math:`\mu`, :math:`c_p`, :math:`\kappa` and
:math:`T` come from the thermophysical model of
*thermophysicalProperties* (see
:ref:`userguide_thermalhydraulics_thermophysicalProperties`), updated from
the energy and the pressure after each energy solve. Within the pressure
correctors the density follows the pressure through
:math:`\rho \leftarrow \rho + \psi\, \delta p_{rgh}`. A fluid whose
:math:`\psi` averages below :math:`10^{-8}` s\ :sup:`2`/m\ :sup:`2` over the
domain is treated as incompressible in closed domains (see
:ref:`userguide_thermalhydraulics_discretizationSolution`).

-------------------------------------------------------------------------------

Units of the main fields
------------------------

.. list-table::
   :widths: 30 25 45
   :header-rows: 1

   * - Field
     - Unit
     - Written
   * - ``p``, ``p_rgh``
     - Pa
     - yes
   * - ``U``
     - m/s
     - yes (interstitial velocity)
   * - ``T``, ``T.passiveStructure``, ``T.HX``
     - K
     - yes (``T.passiveStructure`` only with ``passiveProperties``, ``T.HX``
       only with ``heatExchangers``)
   * - ``T.activeStructure``, ``T.wall``
     - K
     - no; the power models write their own temperatures (for instance
       ``T.fuelAvForNeutronics``, ``T.cladAvForNeutronics``)
   * - ``h`` or ``e``
     - J/kg
     - with ``writeRestartFields``
   * - ``alpha.structure``
     - \-
     - yes; read if present, else from ``volumeFraction``
   * - ``Dh``
     - m
     - no
   * - ``phi.fluid``, ``alphaPhi``
     - m\ :sup:`3`/s
     - with ``writeRestartFields``
   * - ``alphaRhoPhi``
     - kg/s
     - with ``writeRestartFields``
   * - ``contErr``
     - kg/(m\ :sup:`3` s)
     - with ``writeRestartFields``
   * - ``Re``
     - \-
     - yes
   * - ``Kd``
     - kg/(m\ :sup:`3` s)
     - yes
   * - ``htc``
     - W/(m\ :sup:`2` K)
     - yes
   * - ``volumetricArea.activeStructure``, ``volumetricArea.passiveStructure``
     - 1/m
     - no
   * - ``heatFlux.structure``
     - W/m\ :sup:`2`
     - yes
   * - ``cellPowerDensityStructure``, ``cellPowerDensityLiquid``
     - W/m\ :sup:`3`
     - yes
   * - ``kappaEff``
     - W/(m K)
     - yes (effective conductivity of the fluid, used by ``CHTLoop`` and
       ``FSILoop``)
