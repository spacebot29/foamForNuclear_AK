.. _userguide_neutronics_formulation:

Formulation
===========

This page gives the equations of the four spatial solvers as they are
implemented, with the keyword or field name of each symbol. The point-kinetics
equations are on the page :ref:`userguide_neutronics_pointKinetics`. All
quantities are in SI units.

-------------------------------------------------------------------------------

Notation
--------

Groups are numbered from 0 in field names and keyword lists: energy group
:math:`g = 0 \dots G-1` with :math:`G` = ``energyGroups``, precursor group
:math:`k = 0 \dots K-1` with :math:`K` = ``precGroups``.

.. list-table::
   :widths: 18 32 20 30
   :header-rows: 1

   * - Symbol
     - Meaning
     - Unit
     - Keyword or field
   * - :math:`\phi_g`
     - scalar flux of group :math:`g`
     - 1/(m\ :sup:`2` s)
     - field ``flux<g>``
   * - :math:`f_g`
     - discontinuity factor
     - \-
     - ``discFactor`` (*nuclearData*)
   * - :math:`\phi^*_g = f_g \phi_g`
     - flux solved for (continuous across zones)
     - 1/(m\ :sup:`2` s)
     - field ``fluxStar<g>``
   * - :math:`1/v_g`
     - inverse neutron velocity
     - s/m
     - ``IV``
   * - :math:`D_g`
     - diffusion coefficient
     - m
     - ``D``
   * - :math:`\Sigma_{r,g}`
     - removal cross-section (total minus within-group scattering)
     - 1/m
     - ``sigmaRemoval``
   * - :math:`\nu\Sigma_{f,g}`
     - neutron production cross-section
     - 1/m
     - ``nuSigmaEff``
   * - :math:`\Sigma_{p,g}`
     - fission energy production cross-section (energy per fission times
       fission cross-section)
     - J/m
     - ``sigmaPow``
   * - :math:`\Sigma^{(l)}_{g' \to g}`
     - scattering from group :math:`g'` to group :math:`g`, Legendre order
       :math:`l`
     - 1/m
     - ``scatteringMatrixP<l>``, row :math:`g'`, column :math:`g`
   * - :math:`\Sigma_{t,g}`
     - total cross-section, :math:`\Sigma_{r,g} + \Sigma^{(0)}_{g \to g}`
     - 1/m
     - computed (SP3, SN)
   * - :math:`\chi_{p,g}`, :math:`\chi_{d,g}`
     - prompt and delayed fission spectra
     - \-
     - ``chiPrompt``, ``chiDelayed``
   * - :math:`\beta_k`, :math:`\beta`
     - delayed neutron fraction of group :math:`k`, and their sum
     - \-
     - ``Beta``; the sum is computed
   * - :math:`\lambda_k`
     - precursor decay constant
     - 1/s
     - ``lambda``
   * - :math:`C_k`
     - precursor density per unit volume of the region
     - 1/m\ :sup:`3`
     - field ``prec<k>``
   * - :math:`k_\mathrm{eff}`
     - multiplication factor
     - \-
     - ``keff`` (*reactorState*)
   * - :math:`P_t`
     - target power (eigenvalue mode)
     - W
     - ``power`` (*reactorState*)
   * - :math:`e`
     - 1 in eigenvalue mode, 0 in transient mode
     - \-
     - ``eigenvalueNeutronics``

The total fission neutron source is
:math:`F = \sum_{g'} \nu\Sigma_{f,g'} \phi_{g'}` and the delayed neutron source
is :math:`S_d = \sum_k \lambda_k C_k`. The cross-sections are evaluated in each
cell from the *nuclearData* states and the coupling fields at every call of the
solver (see :ref:`userguide_neutronics_nuclearData`).

-------------------------------------------------------------------------------

Multigroup diffusion
--------------------

``diffusionNeutronics`` solves, for each group,

.. math::

   (1-e)\,\frac{1}{v_g f_g}\frac{\partial \phi^*_g}{\partial t}
   - \nabla \cdot \left( \frac{D_g}{f_g} \nabla \phi^*_g \right)
   + \frac{\Sigma_{r,g}}{f_g}\,\phi^*_g
   = \frac{(1-\beta)\,\chi_{p,g}}{k_\mathrm{eff}}\,F
   + \chi_{d,g}\,S_d
   + \sum_{g' \neq g} \Sigma^{(0)}_{g' \to g}\,\phi_{g'}
   + m(t)\,S_{\mathrm{ext},g}

and sets :math:`\phi_g = \phi^*_g / f_g`. The diagonal of
``scatteringMatrixP0`` is not used by this solver. :math:`S_{\mathrm{ext},g}` is
the external source field ``externalSourceFlux<g>`` [1/(m\ :sup:`3` s)] and
:math:`m(t)` the modulation of the *externalSource* dictionary; the term is
present only with ``externalSourceNeutronics true`` (see
:ref:`userguide_neutronics_externalSource`).

The groups are solved one after the other with the latest available fluxes. In
transient mode the fission term of group :math:`g` itself is implicit and the
sweep over the groups, followed by the precursor equations, is repeated until
the largest initial residual of the group equations is below
``neutronIterationResidual`` or ``maxNeutronIterations`` sweeps are done (the
first call of a run that stops at that limit with the residual above
``neutronIterationResidual`` prints a warning). In
eigenvalue mode :math:`F` is taken from the previous time step and one sweep is
made per time step (see `Eigenvalue mode`_).

Discontinuity factors are described in
:ref:`Fiorina et al. (2016) <FIORINA2016212>`. Boundary conditions apply to
:math:`\phi^*_g`.

-------------------------------------------------------------------------------

Simplified P3 (SP3)
-------------------

``SP3Neutronics`` solves two moments per group, :math:`\Phi_0` (field
``fluxStar<g>``) and :math:`\Phi_2` (field ``fluxStar2<g>``), and sets
:math:`\phi_g = (\Phi_{0,g} - 2\Phi_{2,g})/f_g`
(:ref:`Fiorina et al., 2017 <FIORINA2017419>`). With :math:`f_g = 1` the
equations are

.. math::

   (1-e)\,\frac{1}{v_g}\frac{\partial (\Phi_{0,g} - 2\Phi_{2,g})}{\partial t}
   - \nabla \cdot \left( D_g \nabla \Phi_{0,g} \right)
   + \Sigma_{r,g}\,(\Phi_{0,g} - 2\Phi_{2,g}) = Q_g

.. math::

   (1-e)\,\frac{3}{v_g}\frac{\partial \Phi_{2,g}}{\partial t}
   - \nabla \cdot \left( \frac{3}{7\,\Sigma_{t,g}} \nabla \Phi_{2,g} \right)
   + \left( \tfrac{5}{3}\Sigma_{t,g} + \tfrac{4}{3}\Sigma_{r,g} \right) \Phi_{2,g}
   = \tfrac{2}{3}\left( \Sigma_{r,g}\,\Phi_{0,g} - Q_g \right)
   + (1-e)\,\tfrac{2}{3}\,\frac{1}{v_g}\frac{\partial \Phi_{0,g}}{\partial t}

with :math:`Q_g = (1-\beta)\chi_{p,g} F/k_\mathrm{eff} + \chi_{d,g} S_d +
\sum_{g' \neq g} \Sigma^{(0)}_{g' \to g}\phi_{g'}`. With :math:`f_g \neq 1`
both equations divide every term in :math:`\Phi_0` and :math:`\Phi_2` by
:math:`f_g`, as in diffusion; :math:`Q_g` is not divided. :math:`\Sigma_{t,g}`
must be positive in every cell: SP3 cannot be used in void zones (where it is
0 the solver stops with an error naming the group and the zones; where it is
negative it warns, once per group and run). SP3 has no external source.

Each sweep solves, group after group, the equation of :math:`\Phi_0` and then
that of :math:`\Phi_2`, once each, with the latest available moments. In
transient mode :math:`F` follows the sweeps as in diffusion: the contribution
of group :math:`g` is taken out before its two solves and added with its new
:math:`\phi_g` after them; the prompt fission of the group itself is implicit
in :math:`\Phi_{0,g}` (its part in :math:`\Phi_{2,g}` explicit), and the
equation of :math:`\Phi_{2,g}` uses :math:`\phi_g` from the new
:math:`\Phi_{0,g}`. The sweeps are repeated as in diffusion. Since the two
moments are solved one after the other, a time step needs more sweeps than in
diffusion, the more so the closer a reactivity step is to :math:`\beta` (see
:ref:`userguide_neutronics_limitations`).
Earlier versions evaluated :math:`F` once per call of the solver in transient
mode and kept it during the sweeps, so that the computed power depended on the
number of time steps and of coupling iterations.

-------------------------------------------------------------------------------

Discrete ordinates (SN)
-----------------------

``SNNeutronics`` solves, for each group :math:`g` and direction
:math:`\boldsymbol{\Omega}_d` of the quadrature set (field
``angularFlux_<g>_d<d>``),

.. math::

   (1-e)\,\frac{1}{v_g}\frac{\partial \psi_{g,d}}{\partial t}
   + \nabla \cdot \left( \boldsymbol{\Omega}_d\,\psi_{g,d} \right)
   + \Sigma_{t,g}\,\psi_{g,d}
   = \sum_{g'} \left[ \frac{(1-\beta)\,\chi_{p,g}\,\nu\Sigma_{f,g'}}{k_\mathrm{eff}}
     + \Sigma^{(0)}_{g' \to g} \right] \phi_{g'}
   + \sum_{l=1}^{L} (2l+1) \sum_{g'} \Sigma^{(l)}_{g' \to g}
     \sum_{d'} w_{d'}\,P_l(\boldsymbol{\Omega}_{d'} \cdot \boldsymbol{\Omega}_d)\,\psi_{g',d'}
   + \chi_{d,g}\,S_d

with :math:`\phi_g = \sum_d w_d\,\psi_{g,d}`. The weights :math:`w_d` are
normalised to a sum of 1 over the sphere, so :math:`\psi` has the unit of
:math:`\phi` and isotropic sources carry no factor :math:`1/4\pi`. :math:`L` is
``legendreMoments`` (*neutronicsProperties*); :math:`P_l` is the Legendre
polynomial of order :math:`l`. The streaming term uses the face flux
``facePhi`` :math:`= \boldsymbol{\Omega}_d \cdot \mathbf{S}_f` and the scheme
``div(facePhi_,angularFlux_)``.

For each group, the sweep over the directions is repeated (inner iterations)
until the largest inner residual is below ``innToOutTolerance`` times the outer
residual or ``maxInnerIter`` sweeps are done. The outer iterations over the
groups follow the diffusion solver. SN does not use discontinuity factors and
has no external source. The precursors are solved before the outer iterations,
with the fluxes of the previous call; in transient mode they are solved again
after each outer iteration, with its scalar fluxes, so that the delayed source
of the next outer iteration follows the flux of the time step.

-------------------------------------------------------------------------------

Adjoint diffusion
-----------------

``adjointDiffusionNeutronics`` solves the adjoint of the diffusion operator for
the importance :math:`\phi^\dagger_g` (fields ``adjointFluxStar<g>`` and
``adjointFlux<g>``) and the adjoint precursors :math:`C^\dagger_k` (fields
``adjointPrec<k>``, ``adjointPrecStar<k>``):

.. math::

   - \nabla \cdot \left( \frac{D_g}{f_g} \nabla \phi^{\dagger *}_g \right)
   + \frac{\Sigma_{r,g}}{f_g}\,\phi^{\dagger *}_g
   = \frac{\nu\Sigma_{f,g}}{k_\mathrm{eff}}
     \left[ (1-\beta) \sum_{g'} \chi_{p,g'}\,\phi^\dagger_{g'}
     + \sum_k \beta_k\,C^\dagger_k \right]
   + \sum_{g' \neq g} \Sigma^{(0)}_{g \to g'}\,\phi^\dagger_{g'}

.. math::

   \lambda_k\,C^\dagger_k = \lambda_k \sum_g \chi_{d,g}\,\phi^\dagger_g

For liquid fuel the adjoint precursor equation has the transport terms of the
forward equation below with the face flux reversed (:math:`-\varphi`) and
without the continuity correction, which makes its convection the adjoint of
the corrected forward convection. :math:`C^\dagger_k` has the
unit of :math:`\phi^\dagger`, 1/(m\ :sup:`2` s). The solver is meant for
eigenvalue mode only.

-------------------------------------------------------------------------------

Delayed neutron precursors
--------------------------

Solid fuel (all four spatial solvers):

.. math::

   (1-e)\,\frac{\partial C_k}{\partial t} + \lambda_k C_k
   = \frac{\beta_k}{k_\mathrm{eff}}\,F

Liquid fuel (``liquidFuel true``) in the spatial solvers: the precursors are
transported with the fuel. The solved variable is the density per unit fuel
volume :math:`\tilde{C}_k` (field ``precStar<k>``) and
:math:`C_k = \alpha \tilde{C}_k`:

.. math::

   (1-e)\left[\frac{\partial (\alpha \tilde{C}_k)}{\partial t}
   - \tilde{C}_k\,\frac{\partial \alpha}{\partial t}\right]
   + \lambda_k\,\alpha \tilde{C}_k
   + \nabla \cdot \left( \varphi\,\tilde{C}_k \right)
   - \tilde{C}_k\,\nabla \cdot \varphi
   - \nabla \cdot \left( \alpha_f\,D_{C,f}\,\nabla \tilde{C}_k \right)
   = \frac{\beta_k}{k_\mathrm{eff}}\,F,
   \qquad
   D_C = \frac{\nu_t}{\mathrm{Sc}_t} + \frac{\mu}{\rho_\mathrm{cool}\,\mathrm{Sc}}

where :math:`\alpha` is the fuel volume fraction (field ``alpha``, mapped from
the fluid region), :math:`\varphi` the face flux of the fuel [m\ :sup:`3`/s],
:math:`\nu_t` the field ``nut`` [m\ :sup:`2`/s], the turbulent kinematic
viscosity mapped from the fluid region (0 when no mapping fills it, as for a
laminar fluid), :math:`\mathrm{Sc}_t` the keyword ``ScNoTurbulent``,
:math:`\mu` the field ``mu`` [kg/(m s)], :math:`\mathrm{Sc}` the keyword
``ScNo`` (both in *neutronicsProperties*, default 1) and
:math:`\rho_\mathrm{cool}` the field ``rhoCool`` [kg/m\ :sup:`3`].
With ``ScNo`` 1 the molecular term equals the kinematic viscosity
:math:`\mu/\rho_\mathrm{cool}`; a physical molecular Schmidt number of the
precursors in a molten salt is about 1000. Earlier versions
added a field ``alphat`` [kg/(m s)] to :math:`\mu/\mathrm{Sc}` and divided
the sum by :math:`\rho_\mathrm{cool}`; the liquid-fuel tutorials mapped
into it the laminar thermal diffusivity ``thermo:alpha`` of the fluid. A
mapping into ``alphat`` now stops the run at start-up with an error that
explains the change. In the 2D_MSFR steady state (600 eigenvalue
iterations) the turbulent term (``nut`` 4e-5 to 5e-3 m\ :sup:`2`/s, against
about 3e-6 m\ :sup:`2`/s before) moves up to 0.6 % of the precursors of a
group out of the core zone and lowers :math:`k_\mathrm{eff}` by 1.4 pcm. The
subscript :math:`f` denotes the linear interpolation to the faces, so that the
precursors diffuse only through the fuel. The terms with
:math:`\tilde{C}_k\,\partial \alpha/\partial t` and
:math:`\tilde{C}_k\,\nabla \cdot \varphi` are the continuity correction:
zero for a conservative flux and a fixed fuel fraction, they remove the
spurious source of a flux that is not exactly conservative (and any dilution
by thermal expansion of the fuel). In eigenvalue mode (:math:`e = 1`) the
equation has no time derivative and the correction is
:math:`-\tilde{C}_k\,\nabla \cdot \varphi`.

:math:`\varphi` is the conservative flux ``alphaPhi`` of the fluid region,
copied face by face when the fluid mesh is identical to the neutronics mesh
(on every processor in a parallel run), else the face flux of
:math:`\mathbf{U}\alpha` interpolated from the mapped cell values of ``U``
and ``alpha``. The conditions, the log line ``updatePrecursorFlux: ...`` and
the fluid region (``fluidRegionName`` of *nuclearData*, else of
*neutronicsProperties*, default ``fluidRegion``) are those of point kinetics:
see :ref:`userguide_neutronics_pointKinetics`. The convection term uses the
scheme ``div(phi_,precStar_)``.

Point kinetics solves the same equation for the precursor powers. Earlier
versions solved the spatial equation without the continuity correction, with
:math:`D_C` instead of :math:`\alpha_f D_{C,f}` in the diffusion term (2.5
times larger in the 2D_MSFR heat exchanger, :math:`\alpha = 0.4`) and with
the interpolated flux also on identical meshes. Their convection term then
contained :math:`\tilde{C}_k\,\nabla \cdot \varphi` of the interpolated
flux, a source or sink of precursors: in the 2D_MSFR steady state (600
eigenvalue iterations) the precursors were negative in 73 to 1,657 of the 8,595
cells depending on the group, and the decays of a group were 0.11 (longest
lived) to 2.9 times its production. With the present form no cell is
negative, the decays equal the production within :math:`10^{-5}` in every
group, and :math:`k_\mathrm{eff}` is 39.5 pcm higher.

-------------------------------------------------------------------------------

Power and power density
-----------------------

The power is :math:`P = \int_V \sum_g \Sigma_{p,g}\,\phi_g \, dV` [W]. The
fields written for the other regions are, with :math:`q = \sum_g \Sigma_{p,g}
\phi_g` [W/m\ :sup:`3`] and the zone keywords :math:`\varepsilon_f` =
``fuelFraction``, :math:`\varepsilon_2` = ``secondaryPowerVolumeFraction``,
:math:`f_2` = ``fractionToSecondaryPower``:

.. math::

   \mathtt{secondaryPowerDensity} = \frac{f_2\,q}{\max(\varepsilon_2,\ 10^{-15})},
   \qquad
   \mathtt{powerDensity} = \frac{(1 - f_2)\,q}{\max(\varepsilon_f,\ 10^{-15})}

``powerDensity`` is the power per unit volume of fuel: with
``fuelFraction 0.3`` and :math:`f_2 = 0` it is :math:`q/0.3`. The power is
therefore :math:`P = \int_V (\varepsilon_f\,\mathtt{powerDensity} +
\varepsilon_2\,\mathtt{secondaryPowerDensity})\,dV`, which is
:math:`\int_V \varepsilon_f\,\mathtt{powerDensity}\,dV` for :math:`f_2 = 0`,
and the volume integral of ``powerDensity`` alone is larger than :math:`P`
wherever :math:`\varepsilon_f < 1 - f_2`. The thermal-hydraulics and
thermo-mechanics power models multiply ``powerDensity`` by their own fuel
fraction, which must therefore describe the same geometry.

-------------------------------------------------------------------------------

Eigenvalue mode
---------------

With ``eigenvalueNeutronics true`` the time derivatives are dropped and each
time step of the run is one power iteration:

1. the fluxes of the previous step (at the first step of a run, the initial
   fluxes) are scaled so that :math:`P = P_t` on the cross sections and cell
   volumes of the current step, which feedback and mesh deformation change
   between steps;
2. the precursors (solid and liquid fuel) are computed from the steady
   precursor equations with :math:`F` from the previous step, which gives
   :math:`S_d`, and one sweep over the groups is made with these :math:`F`
   and :math:`S_d`. The precursors are solved once per step (earlier
   versions of diffusion and SP3 solved the solid-fuel precursors again after
   the sweep, with the same :math:`F` and the same result); the adjoint solves
   its precursors after the sweep only;
3. :math:`k_\mathrm{eff} \leftarrow k_\mathrm{eff}\,P/P_t`, limited to the
   interval [0.1, 5] with a warning in the log;
4. fluxes, ``powerDensity`` and ``secondaryPowerDensity`` scaled by
   :math:`P_t/P`; ``keff`` and :math:`P_t` (as ``power``) written to
   *reactorState* (the adjoint solver keeps the ``power`` read);
   discontinuity factors adjusted if ``adjustDiscFactors true`` (diffusion,
   SP3, adjoint).

The power densities are computed between steps 2 and 3, from the fluxes
before the scaling of step 4, and scaled with them, so the written fluxes,
power densities and ``power`` all correspond to :math:`P_t`. The log lines
``power:`` and ``pow:`` give :math:`P`, which differs from :math:`P_t` by the
last change of :math:`k_\mathrm{eff}`. In a coupled run the other regions
receive power densities that correspond to :math:`P_t` at every iteration.

The update uses the power :math:`P` (computed with ``sigmaPow``) instead of a
neutron production integral; both give the same converged
:math:`k_\mathrm{eff}`. Since step 1 normalises on the operator of the step,
:math:`P/P_t` is the ratio of the powers of two successive fluxes on one
operator, and a restarted eigenvalue run continues the uninterrupted one
(:ref:`neutronics_the-reactorstate-dictionary`). The number of time steps of
the run sets the number of power iterations; the run continues after
:math:`k_\mathrm{eff}` has converged, and the convergence is checked in the log
(lines ``keff_ = ...``). In a coupled run, the other regions advance at the
same time steps, so the coupled steady state and the eigenvalue converge
together.

-------------------------------------------------------------------------------

Transient mode
--------------

With ``eigenvalueNeutronics false``, :math:`k_\mathrm{eff}` keeps the value
read from *reactorState* and divides the fission source in every equation
above. A transient normally restarts from the time written by an eigenvalue
run, so that the initial state is critical with the :math:`k_\mathrm{eff}` of
that run. The time discretisation is set by ``ddtSchemes`` in *fvSchemes*: the
transient tutorials use ``Euler``, and
``featureCases/2D_externalSourceDiffusion`` uses ``steadyState`` for
fixed-source iterations (:ref:`userguide_neutronics_externalSource`). The
neutronics solvers use the fields mapped from the other regions at the
beginning of the time step, unless they are inside a coupling loop of
``regionsDict`` (:ref:`Achieving coupled solutions <couplingGF>`).
