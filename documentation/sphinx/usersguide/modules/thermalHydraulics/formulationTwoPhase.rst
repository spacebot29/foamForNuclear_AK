.. _userguide_thermalhydraulics_formulation_twoPhase:

Formulation and algorithm of twoPhase
=====================================

This page gives the equations of the two-fluid porous-medium solver
``twoPhase`` as the code assembles them, how they are discretized and the
order in which they are solved in a time step. The symbols of the
single-phase page :ref:`userguide_thermalhydraulics_formulation` keep their
meaning; the index :math:`k` denotes a fluid and :math:`j` the other fluid.
The models of *phaseProperties* that provide the closure terms are described
in :ref:`modules_thermalHydraulics_porousMedium_physicsModelsTwoPhase` and
on their class pages. All quantities are in SI units.

File names refer to *applications/modules/thermalHydraulics/twoPhase/*
(``twoPhase.C`` and, in *include/*, ``alphaEqns_2p.H``,
``alphaEqnsRoutines/solveAlphaMULES.H``,
``alphaEqnsRoutines/solveAlphaImplicitUpwind.H``, ``UEqns_2p.H``,
``pEqnf_2p.H`` for the mode ``faceCentered``, ``pEqn_2p.H`` for the
cell-centred modes, ``EEqns_2p.H`` and the routines in *pEqnRoutines/*) and
to *src/porousMediaModels/*.

-------------------------------------------------------------------------------

Variables
---------

Each cell holds two fluids, named by ``fluid1`` and ``fluid2`` in
*phaseProperties*, and the stationary structure of volume fraction
:math:`\alpha_s`. The phase fraction :math:`\alpha_k` of fluid :math:`k`
(field ``alpha.<k>``) is a fraction of the cell volume, so that

.. math::

   \alpha_1 + \alpha_2 = \alpha = 1 - \alpha_s, \qquad
   \tilde{\alpha}_k = \frac{\alpha_k}{\alpha}

with :math:`\tilde{\alpha}_k` (field ``normalized.alpha.<k>``) the fraction of
the free volume. Each fluid has its interstitial velocity
:math:`\mathbf{U}_k` (field ``U.<k>``), its energy :math:`h_k` or
:math:`e_k`, its thermophysical model (*thermophysicalProperties.<k>*) and its
turbulence model (*turbulenceProperties.<k>*). The face fluxes are:

* :math:`\phi_k` [m\ :sup:`3`/s], field ``phi.<k>``: the interstitial flux of
  fluid :math:`k`;
* :math:`\phi_{\alpha,k}` [m\ :sup:`3`/s], field ``alphaPhi.<k>``: the volume
  flow rate of fluid :math:`k` through the face;
* :math:`\dot{m}_k = \rho_{k,f}\,\phi_{\alpha,k}` [kg/s], field
  ``alphaRhoPhi.<k>``;
* :math:`\phi = \phi_{\alpha,1} + \phi_{\alpha,2}` [m\ :sup:`3`/s], field
  ``phi``: the mixture (superficial) volume flux.

The mixture density is :math:`\rho_m = (\alpha_1\rho_1 + \alpha_2\rho_2)/\alpha`
and :math:`p = p_{rgh} + \rho_m\, gh`.

.. list-table:: Symbols of the two-phase terms
   :widths: 18 42 18 22
   :header-rows: 1

   * - Symbol
     - Meaning
     - Unit
     - Field or keyword
   * - :math:`K_d`
     - fluid-fluid drag coefficient
     - kg/(m\ :sup:`3` s)
     - ``Kd.<fluid1>.<fluid2>``
   * - :math:`\mathbf{K}_{d,k}`
     - fluid-structure drag tensor of fluid :math:`k`
     - kg/(m\ :sup:`3` s)
     - ``Kd.<k>.structure``
   * - :math:`\dot{m}`
     - mass transfer from fluid 1 to fluid 2
     - kg/(m\ :sup:`3` s)
     - ``dmdt.<fluid1>.<fluid2>``
   * - :math:`L`
     - latent heat, positive when fluid 1 is the liquid
     - J/kg
     - ``L.<fluid1>.<fluid2>``
   * - :math:`T_i`
     - interfacial temperature
     - K
     - ``T.interface``
   * - :math:`a_i`
     - interfacial area density
     - 1/m
     - ``areaDensity.interface``
   * - :math:`H^i_k`
     - interfacial heat-transfer coefficient of fluid :math:`k`
     - W/(m\ :sup:`2` K)
     - ``htc.<k>.interface``
   * - :math:`H_k`
     - wall heat-transfer coefficient of fluid :math:`k` (contact
       partition included)
     - W/(m\ :sup:`2` K)
     - ``htc.<k>.structure``
   * - :math:`f_k`
     - contact partition of fluid :math:`k`
     - \-
     - ``f.<k>.structure``
   * - :math:`\gamma_k`
     - volumetric source of fluid :math:`k` (compressibility and phase
       change)
     - 1/s
     - ``dgdt.<k>``
   * - :math:`\dot{m}_{\mathrm{err},k}`
     - continuity error of fluid :math:`k`
     - kg/(m\ :sup:`3` s)
     - ``contErr.<k>``

At start-up, a missing ``alpha.<k>`` is set to 1 minus the other, and both
are scaled so that their sum is :math:`\alpha`.

-------------------------------------------------------------------------------

Mass balances and continuity errors
-----------------------------------

The mass balance of each fluid is

.. math::

   \frac{\partial (\alpha_1 \rho_1)}{\partial t} + \nabla \cdot (\alpha_1
   \rho_1 \mathbf{U}_1) = -\dot{m} + S_{m,1}, \qquad
   \frac{\partial (\alpha_2 \rho_2)}{\partial t} + \nabla \cdot (\alpha_2
   \rho_2 \mathbf{U}_2) = \dot{m} + S_{m,2}

with :math:`S_{m,k}` the mass sources of the fvOptions. Their residuals with
the present fields are the continuity errors (``twoPhase::correctContErrs``)

.. math::

   \dot{m}_{\mathrm{err},1} = \frac{\partial (\alpha_1 \rho_1)}{\partial t}
   + \nabla \cdot \dot{m}_1 - S_{m,1} + \dot{m}, \qquad
   \dot{m}_{\mathrm{err},2} = \frac{\partial (\alpha_2 \rho_2)}{\partial t}
   + \nabla \cdot \dot{m}_2 - S_{m,2} - \dot{m}

They are recomputed after the phase fractions and after the pressure
correctors, and the log prints their volume averages divided by
:math:`\rho_k` ("Instantaneous relative continuity errors", 1/s) and, at the
final outer iteration, the cumulative integrals divided by the domain volume
(kg/m\ :sup:`3`), which restart from zero at each run.

Divided by :math:`\rho_k`, the mass balance is solved as a volume balance
for the phase fraction:

.. math::

   \frac{\partial \alpha_k}{\partial t} + \nabla \cdot (\alpha_k \mathbf{U}_k)
   = \gamma_k

where :math:`\gamma_k` (field ``dgdt.<k>``) is the value at the solution of
the compressibility part of the pressure equation (see `Pressure equation`_):
:math:`-(\alpha_k/\rho_k)\, D\rho_k/Dt` plus :math:`-\dot{m}/\rho_1` for
fluid 1 and :math:`+\dot{m}/\rho_2` for fluid 2. It lags by one outer
iteration, since it is computed by the pressure correctors that follow the
phase-fraction solution.

-------------------------------------------------------------------------------

Phase fractions
---------------

The phase fractions are solved first in each outer iteration
(``alphaEqns_2p.H``), with the solver set by ``solver`` in ``solvers/alpha``
of *fvSolution*.

**Source split.** The source is written as
:math:`\gamma_k = \alpha_k S_p + S_u`. With ``MULES``, where
:math:`\gamma_k < 0`, :math:`S_p = \gamma_k/\max(\alpha_k, \alpha_{Sp})`
(implicit), and elsewhere :math:`S_u = \gamma_k` (explicit), with
:math:`\alpha_{Sp}` = ``minAlphaSp`` (default :math:`10^{-6}`; 0 makes the
whole source explicit). With ``implicitUpwind``,
:math:`S_p = \gamma_k/\alpha_k` where :math:`\gamma_k < 0` and
:math:`\alpha_k \ge \alpha_{Sp}` (default :math:`10^{-4}`; 0 is replaced by
:math:`10^{-69}`), and :math:`S_u = \gamma_k` elsewhere.

**MULES** (``solveAlphaMULES.H``, explicit). The flux of fluid 1 is written
as in OpenFOAM's twoPhaseSystem, with a term for the structure:

.. math::

   \phi^c_{\alpha,1} = \alpha_{1,f}\,\phi + \alpha_{1,f}\,\alpha_{2,f}\,
   (\phi_1 - \phi_2) + \alpha_{1,f}\,\alpha_{s,f}\,\phi_1

with the face values from the schemes ``div(phi,alpha)`` (first term) and
``div(phir,alpha)`` (the others); with consistent face values it equals
:math:`\alpha_{1,f}\phi_1`. The boundary values are set to
:math:`\alpha_{1,b}\phi_{1,b}` on non-coupled patches.

* ``solvePhase both`` (default): each flux is limited by the MULES limiter
  of its fraction between 0 and :math:`\min(\alpha, 1)`, with the bounded
  (upwind) flux taken from the mixture flux :math:`\phi`; the two limited
  fluxes are then corrected so that they add up to :math:`\phi`, by
  subtracting :math:`\Delta\,\alpha_{k,u}` with
  :math:`\Delta = (\phi_{\alpha,1} + \phi_{\alpha,2} - \phi)/(\alpha_{1,u} +
  \alpha_{2,u})` (:math:`\alpha_{k,u}` upwind by :math:`\phi`). Each
  fraction is advanced explicitly with its flux and sources, limited to
  [0, 1], and both are scaled so that :math:`\alpha_1 + \alpha_2 = \alpha`
  (where both are 0 their old values are restored first).
* ``solvePhase <fluid>``: only that fraction is advanced, with the limiter
  bounds [0, :math:`\alpha`]; the other is
  :math:`\min(\max(\alpha - \alpha_k, 0), \alpha)` and its flux
  :math:`\phi - \phi_{\alpha,k}`.

The field relaxation factor of ``alpha.<k>`` is applied after each
explicit solution. The limiter reads ``nLimiterIter``, ``smoothLimiter`` and
``extremaCoeff`` from ``solvers/alpha``.

**Sub-cycles.** The explicit solution is repeated :math:`N` times with the
time step :math:`\Delta t/N`, the fluxes are averaged over the sub-cycles,
and the old-time fractions are restored at the end. :math:`N` =
``nSubCycles`` (default 1) or, with ``adjustSubCycles true`` and both
fluids present somewhere in the domain,
:math:`N = \min(\lceil Co/Co_\alpha \rceil, N_\mathrm{max})`, with
:math:`Co` the Courant number computed at the end of the previous time step
(see `Time step`_), :math:`Co_\alpha` = ``alphaMaxCo`` and
:math:`N_\mathrm{max}` = ``maxSubCycles`` (default 50). The log prints
:math:`N` and :math:`Co/N`.

**Implicit upwind** (``solveAlphaImplicitUpwind.H``). The fraction of the
fluid ``solvePhase`` (required) is solved implicitly, with the ddt scheme of
``alpha.<k>`` (below in its Euler form) and the upwind scheme by its own
flux :math:`\phi_k`:

.. math::

   \frac{\alpha_k - \alpha_k^0}{\Delta t} + \nabla \cdot (\phi_k\,
   \alpha_{k,u}) = S_p\,\alpha_k + S_u

with the equation and field relaxation factors of ``alpha.<k>``; it is then
limited to [0, :math:`\alpha`], the other fraction is
:math:`1 - \alpha_s - \alpha_k`, :math:`\phi_{\alpha,k} = \alpha_{k,u}\phi_k`
and the other flux is :math:`\phi - \phi_{\alpha,k}`. The face fractions of
the pressure equation are upwinded by the mixture flux :math:`\phi`.

After either solver, :math:`\dot{m}_k = \rho_{k,f}\,\phi_{\alpha,k}`
(:math:`\rho_{k,f}` linear with MULES, upwind with implicit upwind), the
continuity errors and the normalised fractions are updated, and the log
prints the range of :math:`\alpha_1`, :math:`\alpha_2` and of their sum
with :math:`\alpha_s`.

-------------------------------------------------------------------------------

Momentum
--------

The momentum balance of fluid :math:`k`, per unit cell volume, is

.. math::

   \frac{\partial (\alpha_k \rho_k \mathbf{U}_k)}{\partial t}
   + \nabla \cdot (\alpha_k \rho_k \mathbf{U}_k \mathbf{U}_k)
   - c\, \dot{m}_{\mathrm{err},k}\, \mathbf{U}_k
   - \nabla \cdot \boldsymbol{\sigma}_k
   + \mathbf{K}_{d,k} \cdot \mathbf{U}_k
   + K_d\, (\mathbf{U}_k - \mathbf{U}_j) + \mathbf{F}_{vm,k}
   = - \alpha_k \nabla p_{rgh} - \alpha_k\, gh\, \nabla \rho_{m,b}
   + \alpha_k \frac{\alpha_j}{\alpha} (\rho_{k,b} - \rho_{j,b})\, \mathbf{g}
   + \alpha_k \mathbf{S}_p + \mathbf{S}_{U,k}

with :math:`\boldsymbol{\sigma}_k` the viscous and turbulent stress of the
single-phase page written with :math:`\alpha_k \rho_k \nu_{\mathrm{eff},k}`,
:math:`c` = ``continuityErrorScaleFactor`` (default 1), :math:`\rho_b` the
densities of the buoyancy (Boussinesq densities with that equation of state)
and :math:`\rho_{m,b} = (\alpha_1\rho_{1,b} + \alpha_2\rho_{2,b})/\alpha`.
The two gravity terms are :math:`-\alpha_k \nabla p + \alpha_k \rho_k
\mathbf{g}` rewritten with :math:`p = p_{rgh} + \rho_m gh`.

.. list-table::
   :widths: 30 70
   :header-rows: 1

   * - Term
     - Code
   * - time derivative
     - ``UEqns_2p.H``, ``fvm::ddt(alpha, rho, U)``, in the cell-centred
       modes; in ``faceCentered`` it is a first-order implicit derivative of
       the face flux in ``pEqnf_2p.H``
   * - convection
     - ``fvm::div(alphaRhoPhi, U)``, scheme ``div(alphaRhoPhi,U)``
   * - continuity error
     - ``UContinuityErrorCompensationMode`` (or
       ``continuityErrorCompensationMode``): ``SuSp`` (default),
       ``Sp``, ``Su`` or ``none``
   * - stress
     - as onePhase, per fluid (scheme ``div(alphaRhoPhiNu,U)``)
   * - fluid-structure drag
     - ``fvm::Sp(tr(Kd)/3, U)`` and ``dev(Kd) & U``; with a two-phase
       friction multiplier,
       :math:`\mathbf{K}_{d,k} = (f_k K_{tot}U + \delta_{ko} K_oU)/|\mathbf{U}_k|`,
       with :math:`K_oU` the friction of the other fluid :math:`o` alone at
       dryout
       (see :ref:`twoPhaseDragMultiplierModel <twoPhaseDragMultiplierModel>`)
   * - fluid-fluid drag
     - ``fvm::Sp(Kd, U)`` in the matrix, except with
       ``partialEliminationMode implicit``; the term
       :math:`-K_d \mathbf{U}_j` in the face fluxes (see
       `Pressure equation`_)
   * - virtual mass
     - ``FFPair::addVirtualMassForce`` (see :ref:`virtualMass <virtualMass>`)
   * - pressure, buoyancy, pump
     - face fluxes of the pressure equation only
       (``pEqnRoutines/calcPhiS_2p.H``)
   * - :math:`\mathbf{S}_{U,k}`
     - fvOptions

The turbulence models of both fluids are corrected at the start of the
momentum step, with the phase fractions temporarily limited from below by
``residualAlpha`` of each fluid. The momentum matrices are relaxed only with
an equation relaxation factor of ``U.<k>`` (``U.<k>Final`` in the final outer
iteration) below 1, and are not solved.

**Phase change.** The mass that changes phase carries the velocity of the
fluid that loses it, as in OpenFOAM's
``MomentumTransferPhaseSystem::addMassTransferMomentumTransfer``: with
:math:`\dot{m}_{12} = \max(\dot{m}, 0)` and
:math:`\dot{m}_{21} = \max(-\dot{m}, 0)`, the momentum equation of fluid 1
gets :math:`\dot{m}_{12}\mathbf{U}_1` (implicit) and
:math:`-\dot{m}_{21}\mathbf{U}_2`, that of fluid 2
:math:`\dot{m}_{21}\mathbf{U}_2` (implicit) and
:math:`-\dot{m}_{12}\mathbf{U}_1`, on the side of the time derivative. Since
the continuity error contains :math:`\dot{m}`, the equations solved with the
default compensation are, for evaporation of fluid 1 (:math:`\dot{m} > 0`)
and in advective form,
:math:`\alpha_1\rho_1 D\mathbf{U}_1/Dt = \mathbf{F}_1`
and
:math:`\alpha_2\rho_2 D\mathbf{U}_2/Dt = \mathbf{F}_2 + \dot{m}\,(\mathbf{U}_1 - \mathbf{U}_2)`,
and the symmetric form for :math:`\dot{m} < 0`; the momentum of the mixture
is conserved.

-------------------------------------------------------------------------------

Pressure equation
-----------------

Each pressure corrector (at most ``nCorrectors`` per outer iteration) sets
:math:`\rho_m` and :math:`p_{rgh} = p - \rho_m gh`, sets the fluxes of the
fixed-value flux patches from the boundary velocities, and builds for each
fluid the explicit source flux (``calcPhiS_2p.H``)

.. math::

   \phi_{S,k} = -\alpha_{k,f} \left[ gh_f\, (\nabla \rho_{m,b})_f \cdot
   \mathbf{S}_f - \frac{\alpha_{j,f}}{\alpha_f}\, (\rho_{k,b} -
   \rho_{j,b})_f\, \mathbf{g} \cdot \mathbf{S}_f \right]
   + \alpha_{k,f}\, (\mathbf{S}_p)_f \cdot \mathbf{S}_f

with :math:`\alpha_f = \alpha_{1,f} + \alpha_{2,f}`. The face phase fractions
are linear interpolates with MULES and upwind by :math:`\phi` with implicit
upwind. Below, :math:`A_k` and :math:`\mathbf{H}_k` are the diagonal and the
off-diagonal part with the explicit sources of the momentum matrix of fluid
:math:`k`, :math:`\alpha_r` its ``residualAlpha`` (default :math:`10^{-6}`)
and :math:`G` the face-normal gradient of :math:`p_{rgh}` times the face
area.

Mode ``faceCentered``
~~~~~~~~~~~~~~~~~~~~~

The time derivative is applied to the face fluxes (``pEqnf_2p.H``):

.. math::

   A_{k,f} = (A_k)_f + \frac{(\max(\alpha_k, \alpha_r)\,\rho_k)_f}{\Delta t},
   \qquad
   \phi_{H,k} = (\mathbf{H}_k)_f \cdot \mathbf{S}_f + \phi_{S,k}
   + \frac{(\max(\alpha_k^0, \alpha_r)\,\rho_k^0)_f}{\Delta t}\, \phi_k^0

so that the face momentum balance of fluid :math:`k` reads

.. math::

   A_{k,f}\, \phi_k = \phi_{H,k} - \alpha_{k,f}\, G
   + K_{d,f}\, (\phi_j - \phi_k)

where, except with ``implicit``, :math:`K_{d,f}\phi_k` is already in
:math:`A_k`. ``partialEliminationMode`` sets how the coupling term is
treated:

* ``none``: :math:`K_{d,f}\phi_j` is taken from the previous iterate,
  :math:`\phi^*_k = r_k (\phi_{H,k} + K_{d,f}\phi_j)`, with
  :math:`r_k = 1/A_{k,f}` and pressure coefficient
  :math:`D_k = \alpha_{k,f} r_k`;
* ``explicit``: as ``none`` for the mixture flux, while the predicted phase
  fluxes leave out the coupling; after the pressure solution the phase
  fluxes are rebuilt from the mixture flux and the relative flux
  :math:`\phi_r = [(\phi_2 + r_2 K_{d,f}\phi_1) - (\phi_1 + r_1 K_{d,f}\phi_2)]
  /(1 - r_1 r_2 K_{d,f}^2)` as
  :math:`\phi_1 = (\phi - \alpha_{2,f}\phi_r)/\alpha_f`,
  :math:`\phi_2 = (\phi + \alpha_{1,f}\phi_r)/\alpha_f`
  (the partial elimination of OpenFOAM's reactingTwoPhaseEulerFoam);
* ``implicit``: the two face balances are solved together for
  :math:`\phi_1`, :math:`\phi_2`:

  .. math::

     \phi_k = r_k \left[ \left(1 + \frac{K_{d,f}}{A_{j,f}}\right) \phi_{H,k}
     + \frac{K_{d,f}}{A_{j,f}}\, \phi_{H,j} \right]
     - r_k \left[ \alpha_{k,f} + \frac{K_{d,f}}{A_{j,f}}\, \alpha_f \right] G,
     \qquad
     r_k = \frac{1}{A_{k,f} + K_{d,f} (1 + A_{k,f}/A_{j,f})}

  so that :math:`D_k = r_k\,(\alpha_{k,f} + \alpha_f K_{d,f}/A_{j,f})`.

The velocities are reconstructed from the corrected fluxes with the blend of
``porousInterfaceSharpness`` (see
:ref:`userguide_thermalhydraulics_discretizationSolution`), after the field
relaxation of ``phi.<k>``.

Cell-centred modes
~~~~~~~~~~~~~~~~~~

In the modes ``cellCentered`` and ``cellCenteredFaceReconstruction``
(``pEqn_2p.H``) the time derivative is in the momentum matrix and

.. math::

   r_k = \frac{1}{A_k + \max(\alpha_r - \alpha_k, 0)\, \rho_k/\Delta t},
   \qquad
   \phi^*_k = (r_k \mathbf{H}_k)_f \cdot \mathbf{S}_f + r_{k,f}\, \phi_{S,k}
   + \phi_{t,k},
   \qquad D_k = (\max(\alpha_k, \alpha_r)\, r_k)_f

with the same three treatments of the coupling (for ``implicit``,
:math:`r_k` and :math:`D_k` as above with the cell coefficients, interpolated
to the faces). :math:`\mathbf{H}_k` includes the source
:math:`\max(\alpha_r - \alpha_k, 0)\,\rho_k \mathbf{U}_k^o/\Delta t` that
matches the residual-fraction term of the diagonal, so that the velocity of a
nearly absent fluid keeps its old value instead of going to zero.
:math:`\phi_{t,k}` is the time-step-consistent flux correction (ddtCorr,
``pEqnRoutines/ddtCorr_2p.H``), as in onePhase and in OpenFOAM's Euler
multiphase solvers:
:math:`\phi_{t,k} = (\alpha_k^o \rho_k^o r_k)_f
\,[\phi_k^o - (\mathbf{U}_k^o)_f\cdot\mathbf{S}_f]/\Delta t`
on the faces where the face phase fraction of the fluid is at least 0.99
(clear fluid with that fluid nearly alone), on interior, processor and
cyclic faces only, and zero with the ``steadyState`` scheme; with
``implicit`` it goes through the inverse of the coupling as
:math:`\mathbf{H}_k` does. Without it, transient results in clear fluid
depend on the time step. In ``cellCentered`` the cell velocity is
:math:`\mathbf{U}_k = r_k\mathbf{H}_k + R(\ldots)` as in onePhase; in
``cellCenteredFaceReconstruction`` it is reconstructed from the fluxes. No
tutorial uses these modes.

Equation and flux correction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With :math:`\phi^* = \alpha_{1,f}\phi^*_1 + \alpha_{2,f}\phi^*_2` and
:math:`D_p = |\alpha_{1,f} D_1 + \alpha_{2,f} D_2|`, the pressure equation
(``solveP_rgh_2p.H``, ``calcComp_2p.H``) is

.. math::

   \sum_k \underbrace{\left[ \frac{1}{\rho_k}\left(
   \frac{\partial (\alpha_k \rho_k)}{\partial t} + \nabla \cdot \dot{m}_k
   - \rho_k \left( \frac{\partial \alpha_k}{\partial t}
   + \nabla \cdot \phi_{\alpha,k} \right) \right)
   + \frac{\alpha_k \psi_k}{\rho_k}\, \delta_t p_{rgh}
   \pm \frac{\dot{m}}{\rho_k} \right]}_{\text{pEqnComp}_k}
   + \nabla \cdot \phi^* - \nabla \cdot (D_p \nabla p_{rgh}) = 0

with :math:`+` for fluid 1 and :math:`-` for fluid 2 (the phase-change terms
only with a phase-change model), solved ``nNonOrthogonalCorrectors`` + 1
times. The ``fixedFluxPressure`` patches get the gradient that matches the
boundary fluxes :math:`\alpha_{1,f}\phi_1 + \alpha_{2,f}\phi_2`. The
reference cell (``pRefCell`` or ``pRefPoint``, ``pRefValue``) is applied
whenever ``p_rgh`` has no fixed-value boundary, or with ``forcePRef``. In a
closed domain, as in onePhase, at the last corrector: if the fluids are
incompressible (mean of :math:`\alpha_1\psi_1 + \alpha_2\psi_2` over the
domain below :math:`10^{-8}` s\ :sup:`2`/m\ :sup:`2`), :math:`p` is shifted
uniformly to ``pRefValue`` in the reference cell (the densities do not see
the shift); if they are compressible, the reference holds :math:`p_{rgh}` at
its current value, so that it adds no mass, and no uniform correction is
applied (as in the Foundation's multiphaseEuler; see
:ref:`userguide_thermalhydraulics_limitations`). At the last
non-orthogonal corrector:

.. math::

   \phi = \phi^* - D_p\, G, \qquad
   \phi_k = \phi^*_k - D_k\, G, \qquad
   \gamma_k = -\,\text{pEqnComp}_k\, p_{rgh}

(with ``explicit`` the phase fluxes are then rebuilt as above), ``p_rgh`` is
relaxed with its field factor (in
every mode), the velocities and :math:`|\mathbf{U}_k|` are updated.

At the end of each pressure corrector (``updatePP_rghRho_2p.H``):
:math:`p = \max(p_{rgh} + \rho_m gh,\ p_\mathrm{min})`,
:math:`p_{rgh} = p - \rho_m gh`,
:math:`\rho_k \leftarrow \rho_k + \psi_k\,(p_{rgh} - p_{rgh}^0)`, and
:math:`p_{rgh}` is recomputed with the new :math:`\rho_m`. The
``p_rghFinal`` solver settings and ``correctUntilConvergence`` act as in
onePhase. The log reports the largest initial residual of the ``p_rgh``
solves to the loops.

-------------------------------------------------------------------------------

Energy
------

The energy balance of fluid :math:`k` (``EEqns_2p.H``) is

.. math::

   \frac{\partial (\alpha_k \rho_k h_k)}{\partial t}
   + \nabla \cdot (\dot{m}_k h_k) - c\, \dot{m}_{\mathrm{err},k}\, h_k
   - \nabla \cdot \left( \alpha_{k,f}\, (\boldsymbol{\tau}
   \alpha_{\mathrm{eff},k})_f\, \nabla h_k \right)
   - \alpha_k \left[ \frac{\partial p}{\partial t} \right]_{\pm \mathrm{maxDpdt}}
   + W_{K,k}
   = \alpha_k \rho_k\, \mathbf{U}_k \cdot \mathbf{g} + Q_{s,k} + Q_{i,k}
   + Q_{pc,k} + Q_{st,k} + \frac{\alpha_k}{\alpha_1 + \alpha_2}\, q'''_\ell + S_{h,k}

with :math:`h_k` replaced by :math:`e_k` for the internal energy. The terms:

* convection with the scheme ``div(alphaRhoPhi,he)``; continuity error
  according to ``heContinuityErrorCompensationMode`` (or
  ``continuityErrorCompensationMode``, default ``SuSp``);
* pressure work :math:`-\alpha_k\,\partial p/\partial t`, with
  :math:`\partial p/\partial t` limited to :math:`\pm` ``maxDpdt`` (default
  :math:`10^6` Pa/s), included when ``dpdt`` is true in the
  *thermophysicalProperties* of the fluid; with :math:`e`, always,
  :math:`\nabla\cdot(\alpha_k \mathbf{U}_k\, p) + (\partial\alpha_k/\partial t
  - \dot{m}_{\mathrm{err},k}/\rho_k)\, p`, evaluated explicitly, the form of
  OpenFOAM's AnisothermalPhaseModel and of onePhase;
* kinetic energy :math:`W_{K,k}` as in onePhase, only with
  ``includeKineticEnergy true`` in *controlDict* (default false for
  twoPhase);
* :math:`q'''_\ell`, the power per unit cell volume deposited in the fluid
  (``cellPowerDensityLiquid``), only for a fluid with ``stateOfMatter
  liquid``, with the share of its phase fraction in the fluid (the share of a
  gas phase is not given to any fluid);
* :math:`Q_{s,k} = \sum a\, H_k (T_s - T_k)`, the heat from the structure,
  linearised in :math:`h_k` as in onePhase, with :math:`H_k` the wall
  heat-transfer coefficient of the pair ``<k>.structure`` multiplied by the
  contact partition :math:`f_k`;
* :math:`Q_{i,k} = a_i H^i_k (T_i - T_k)`, the interfacial heat transfer,
  linearised in :math:`h_k` (``FFPair::correct``);
* :math:`Q_{pc,k}`, the energy of the phase change (below);
* :math:`Q_{st,k}`, the stabilisation of a vanishing fluid (below).

The two equations are relaxed, solved one after the other (``h`` and
``hFinal`` solvers of each fluid, for instance ``"h.*"``) and the solutions
relaxed with the field factors; the thermophysical models then update the
temperatures, densities and properties, and the structure is updated with
:math:`H_1 T_1 + H_2 T_2` and :math:`H_1 + H_2`, with the temperatures after
the solve (onePhase uses those of before the solve). The log prints the
ranges of :math:`T_i`, :math:`T_1`, :math:`T_2` and of :math:`\dot{m}`.

**Phase change.** With the conventions of
:ref:`phaseChangeModel <phaseChangeModel>`, :math:`q_k = a_i H^i_k (T_k -
T_i)` the heat flow from fluid :math:`k` to the interface,
:math:`\dot{m} = \dot{m}_I + \dot{m}_W` (interfacial and wall parts) and
:math:`f = \dot{m}_I L/(q_1 + q_2)`:

.. math::

   Q_{pc,1} = -c_1 - \max(\dot{m}, 0)\, h_1 + \max(-\dot{m}, 0)\, h_1(p, T_i),
   \qquad
   Q_{pc,2} = -c_2 - \max(-\dot{m}, 0)\, h_2 + \max(\dot{m}, 0)\, h_2(p, T_i)

.. math::

   c_1 = \dot{m}_I L - f q_2 + \max(\dot{m}_W, 0)\, L, \qquad
   c_2 = \dot{m}_I L - f q_1 + \min(\dot{m}_W, 0)\, L

The fluid that loses mass loses it at its own energy (implicit), the fluid
that gains mass gains it at its energy at :math:`T_i` (explicit). The terms
:math:`c_k` are applied, and :math:`Q_{i,k}` is removed, only in the cells
with :math:`|\dot{m}| > 10^{-2}` kg/(m\ :sup:`3` s). In the other cells
:math:`Q_{i,k}` is applied; where there :math:`\dot{m}` is smaller than
:math:`(q_1 + q_2)/L` (the fluid that would lose mass absent, the mass
transfer limited or relaxed, or a model that does not follow the heat
balance), the coefficient :math:`H_k` of the larger of the two heat flows is
reduced so that :math:`q_1 + q_2 = \dot{m} L` (where the limited transfer
needs less than the smaller flow, the larger coefficient is set to zero and
the other reduced), and the coefficient of an absent fluid is never reduced.
The mass transfer is limited, before its relaxation, to
:math:`S \alpha_k \rho_k/\Delta t` minus the outflow of the fluid
:math:`k` that loses mass, with :math:`S` = ``massTransferSafetyFactor``
(default 1). With :math:`f = 1`
(``heatDriven``, ``conductionLimited``) each fluid gives :math:`q_k` to the
interface. Summed over the two fluids, for :math:`\dot{m} > 0`,

.. math::

   Q_{pc,1} + Q_{pc,2} = \dot{m} \left[ h_2(p, T_i) - h_1 - L \right]

With enthalpies referred consistently (the energies of the two fluids at
:math:`T_i`, with their formation enthalpies, differ by :math:`L`; checked
once at start-up, warning above 2 %; the solution does not depend on the
references), this is :math:`\dot{m}\,[h_1(p, T_i) - h_1]`: zero when the
fluid that loses mass is at saturation, or with ``adjust true`` in
``latentHeatModel`` (the default), which adds :math:`h_1(p, T_i) - h_1` to
:math:`L` (the same for :math:`\dot{m} < 0` with the indices swapped).

**Vanishing fluid.** With ``thermoResidualAlpha`` :math:`t_k > 0` in the
dictionary of fluid :math:`k`, where :math:`\tilde{\alpha}_k < t_k`
(``enthalpyStabilizationMode``):

* ``cutoff`` (default): after the solution :math:`h_k = h_k(p, T_i)`; in
  this mode the energies of both fluids are then limited from below by
  ``enthalpyCutoff`` (``PIMPLE``, default 100 J/kg) in every cell, also
  without ``thermoResidualAlpha``;
* ``source``: :math:`Q_{st,k} = C\,(h_k(p, T_i) - h_k)`, implicit in
  :math:`h_k`, with :math:`C = t_k \rho_k/\tau` and :math:`\tau = 10^{-12}` s.

-------------------------------------------------------------------------------

Time step
---------

At the end of each time step (``twoPhase::maxDeltaT``) the solver computes
the Courant numbers

.. math::

   Co = \frac{\Delta t}{2} \max_P \frac{\sum_f |\phi|}{\alpha_P V_P},
   \qquad
   Co_r = \frac{\Delta t}{2} \max_P \frac{\sum_f |\phi_1 - \phi_2|}{V_P}

and uses :math:`\max(Co, Co_r)`. :math:`\phi_k` are fluxes of the
interstitial velocities, so that :math:`Co_r` is not divided by the fluid
fraction (as in OpenFOAM's reactingTwoPhaseEulerFoam). The proposed time
step is

.. math::

   \Delta t_\mathrm{new} = \max\left[ \min\left( \Delta t \min\left(
   \frac{Co_\mathrm{max}}{Co},\ 1 + f\frac{Co_\mathrm{max}}{Co},\ 1 + f
   \right),\ \Delta t_\mathrm{max} \right),\ \Delta t_\mathrm{min} \right]

with :math:`f` = ``maxDeltaTMaxRelInc`` (default 0.1, so that the step grows
by at most 10 %), :math:`\Delta t_\mathrm{max}` = ``maxDeltaT`` (default no
limit) and :math:`\Delta t_\mathrm{min}` = ``minDeltaT`` (default
:math:`10^{-69}` s). :math:`Co_\mathrm{max}` = ``maxCo`` (default 1), or
``maxCoTwoPhase`` when both fluids are present somewhere in the domain
(largest phase fraction of each at least :math:`10^{-6}`) or, with
``marginToPhaseChange``, when only one fluid is present and its temperature
is within that margin of :math:`T_i` in some cell of the domain (over all
processors in a parallel run). GeN-Foam then takes the smallest proposal
of all the solvers (see :ref:`userguide_thermalhydraulics_timeStep`).

-------------------------------------------------------------------------------

One time step
-------------

``twoPhase::correctPhysics``:

#. ``solveEnergy`` and ``solveFluidMechanics`` are read from ``PIMPLE``.
#. Outer loop (``customPimpleControl::loop``), at most ``nOuterCorrectors``
   iterations, ended earlier by ``residualControl``. In each iteration:

   #. Models (``twoPhase::correctModels``), whatever the two switches: the
      regime maps; the fluid-fluid pair (dispersion, diameters, interfacial
      area, Reynolds number, flow qualities and Martinelli parameters,
      :math:`K_d`, the virtual-mass coefficient, :math:`H^i_k`, then
      :math:`T_i`, :math:`L`, :math:`\dot{m}` and the phase-change energy
      sources); the two fluid-structure pairs (Reynolds numbers, drag,
      contact partition, wall heat-transfer coefficients and wall mass
      transfer); the two-phase friction multiplier, if any.
   #. If ``solveFluidMechanics``: the phase fractions (with sub-cycles), the
      turbulence models, the momentum matrices, the pressure correctors
      (``pEqnf_2p.H`` or ``pEqn_2p.H``), and the continuity errors.
   #. If ``solveEnergy``: the two energy equations, the thermophysical
      models, the structure and the properties.

#. GeN-Foam calls ``twoPhase::maxDeltaT`` (Courant numbers, see
   `Time step`_) and writes the fields.

Because the models are corrected at the start of the iteration, the drag,
heat-transfer coefficients and mass transfer of an iteration use the fields
of the previous one, :math:`\dot{m}` contains the wall mass transfer of the
previous iteration (the fluid-fluid pair is corrected before the
fluid-structure pairs), and :math:`\gamma_k` in the phase-fraction equation
is that of the previous pressure solution. ``correctTightlyCoupledPhysics``,
called by ``picardLoopNoFluid``, corrects the models and solves the energy
equations only. ``getResidual`` returns the largest initial residual of the
``p_rgh`` and energy solves since the last ``correctPhysics`` began,
``getThermalResidual`` that of the energy solves. ``CHTLoop`` and
``FSILoop`` do not accept twoPhase.
