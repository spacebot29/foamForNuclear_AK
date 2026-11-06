.. _usersguide_MHD_limitations:

Limitations
===========

This page lists the known limitations of the MHD module. Items marked with a
class name are also given on the page of that class.

-------------------------------------------------------------------------------

.. rubric:: Physical model

* **Inductionless approximation.** Valid for :math:`\mathrm{Rm} \ll 1`. Not
  valid for plasma transients or for flows where the induced field matters.
* **Static imposed field.** ``B0`` is read once; a field that varies in time
  is not supported.
* **Turbulence.** No MHD turbulence model is implemented. The RAS and LES
  models of OpenFOAM can be selected in ``turbulenceProperties``; the solver
  updates them after the pressure correctors, as the other PIMPLE solvers
  do. They have no MHD damping and are not validated with a field. Without a
  field, ``kOmegaSST`` in a square duct at Re = 16 000 gave a friction
  factor of 0.0265 (Blasius with the laminar-equivalent diameter of the duct:
  0.0273). A RANS run of a turbulent pipe flow without field
  (Re ≈ 16 000) was reported to diverge; not investigated.
* **Single phase.** No free-surface, multiphase or porous-medium MHD.
* **Solid walls** (``electricalConduction``, with ``extendedThermoMechanics``
  for the temperature) are at rest, apart from the thermal expansion and
  stresses that OFFBEAT computes. The Joule heating of the wall reaches its
  temperature only if ``jouleHeating`` is mapped to the field ``Q`` of the
  thermal region, which then replaces the nuclear heating there (OFFBEAT's
  constant heat source holds one field). The Lorentz force on the wall is not
  applied to its mechanics.
* **No MHD-specific thermal wall conditions.** The thin-wall conditions have
  no thermal counterpart.

-------------------------------------------------------------------------------

.. rubric:: Numerics of the fluid solver

* **Lorentz force and face fluxes** (``onePhaseMHD``). The Lorentz force
  enters the cell-centre momentum equation but not the face fluxes of the
  pressure equation. With a field oblique to the walls this produces a
  spurious secondary flow: 5-7 % of the mean velocity with the field tilted
  by 30° in a duct at Ha = 1000.
* **Isotropic damping term.** The semi-implicit term
  :math:`\sigma|\mathbf{B}_0|^2\mathbf{u}` also acts on the velocity parallel
  to the field. It cancels at convergence but changes the pressure-velocity
  coupling during the iterations.
* **Transients are limited by the iterations** (``onePhaseMHD``). The
  Lorentz force is explicit within the PIMPLE loop, and at high Ha the
  potential and the velocity converge slowly against each other: in
  ``2D_HuntFlow`` (Ha = 1000) the change of the pressure gradient decreased
  by a factor of only about 0.9-0.96 per outer corrector. A transient then
  follows the number of outer iterations rather than the time: from the
  uniform initial flow, the pressure gradient after 1 s was 18 041, 14 632,
  12 105 and 11 410 Pa/m with time steps and outer correctors (0.05 s, 4),
  (0.025 s, 4), (0.05 s, 20) and (0.025 s, 20), while runs with the same
  number of outer iterations agreed within 1 % at different times. Steady
  states are not affected. Transients are not verified.
* **Two-dimensional meshes.** OpenFOAM does not solve the velocity along an
  ``empty`` direction, so a 2-D mesh holds only a flow in its plane. Model a
  duct cross-section, with the flow normal to the plane, with one ``cyclic``
  cell along the flow, as the tutorials do: with an ``empty`` flow direction,
  ``2D_HuntFlow`` was wrong from the first steps (the pressure gradient of
  ``meanVelocityForce`` grew without bound, to :math:`7\times10^7` Pa/m after
  5 s against :math:`1.1\times10^4`). The current flows through the faces,
  so a 2-D mesh carries no current normal to its plane either: the part of
  :math:`\mathbf{u}\times\mathbf{B}_0` normal to the plane drives no current
  and gives no Lorentz force, and only the part of :math:`\mathbf{B}_0`
  normal to the plane acts on the flow. A flow in the plane, across an
  in-plane field, is not braked: in a plane channel at Ha = 100 the
  pressure-drop coefficient stayed that of Poiseuille flow (3.2 at the end of
  the run, against 3). ``onePhaseMHD`` warns once for each of the two cases,
  at start-up or when the flow develops it, if the velocity or
  :math:`\mathbf{u}\times\mathbf{B}_0` has a part along an ``empty``
  direction above 1 % of its largest value. A ``cyclic`` third direction,
  also with one cell, carries the current, but its periodic potential has no
  mean gradient along it: a net current along it flows as through a short
  circuit. The channel then gave the Hartmann flow with short-circuited
  current (10 100, analytically 10 101). That is right only if this current
  closes outside the domain at negligible resistance. If it must close
  inside the device, e.g. through insulating side walls, the net current is
  zero and the braking much weaker (for Hartmann flow the pressure-drop
  coefficient is about Ha instead of Ha²): mesh the third direction with its
  walls, in 3-D.
* **Skewed meshes.** The Lorentz force uses the interpolated cell centres in
  place of the face centres, an error of the order of the skewness.
* **Joule heating** uses the cell-centre current reconstructed from the face
  currents, not a conservative cell average.
* **Non-orthogonal meshes.** The face currents are conservative on any mesh.
  With a ``corrected`` or ``limited`` Laplacian of the potential the solver
  is stable, and the flow rate is within 0.002 % of that of the orthogonal
  mesh, in a 2-D duct up to 39° of non-orthogonality; beyond, it is not
  verified: at 50-60° the potential coupling needs at least one
  non-orthogonal corrector, and a spurious in-plane flow of up to 3-6 times
  the mean velocity developed in the field-carrying runs, with or without
  the correction (cause not identified). 3-D and polyhedral meshes are not
  verified. ``uncorrected`` is inconsistent and unstable on non-orthogonal
  meshes (:ref:`usersguide_MHD_numerics`).
* **Time step.** The solver limits the Courant number and, optionally, the
  magnetic damping number (``maxMagneticDampingNumber``), only with
  ``adjustTimeStep yes`` and from the second time step on. No value of the
  damping number has been verified as a stability limit.
* **Closed domains** (:math:`p_{rgh}` needs a reference). The solver fixes
  :math:`p_{rgh}` in the reference cell also for a compressible fluid, and it
  does not compute :math:`p_{rgh}` from :math:`p` at start-up. Give
  consistent initial fields, :math:`p = p_{rgh} + \rho\,gh`.

-------------------------------------------------------------------------------

.. rubric:: Boundary conditions

* **Corners** (``thinConductiveWall``, ``integralHartmann``). A cell with
  current-carrying thin-wall conditions on two faces is not supported; the
  run stops at start-up unless ``allowThinWallCorners`` is set. A cell with
  one such face and a fixed-value or electrically coupled potential face
  gives a warning only (not verified). Convex corners and thin-wall patches
  that end next to a fluid cell are not detected. Model conducting walls
  that meet at a corner as solid regions
  (:ref:`usersguide_MHD_wallTreatments`).
* **Field nearly parallel to the wall** (``integralHartmann``). The condition
  is valid only on walls with a large normal field component. It warns once
  per patch about faces with
  :math:`|\mathbf{B}_0\cdot\hat{\mathbf{n}}| < 0.3\,|\mathbf{B}_0|` (a
  recommended bound, not a verified threshold) and about faces where the
  Hartmann layer is resolved by the mesh; it does not stop the run.
* **Integral-layer bias** (``integralHartmann``): of order
  :math:`1/\mathrm{Ha}` on the flow rate.
* **Fields of onePhaseMHD** (thin-wall conditions). The conditions need the
  fields registered by ``onePhaseMHD``. In a region of another solver they
  keep their stored gradient and print one warning per patch once the time
  index has advanced.
* **Thin, uniform walls** (thin-wall conditions): no mapped interfaces, and a
  side-jet peak about 10 % low at :math:`c = 10^{-3}` in the thesis.
* **Slip and moving walls** (``electricallyCoupledMixed``): the
  :math:`\mathbf{u}\times\mathbf{B}_0` part of the normal current is not in
  the interface balance.
* **Thin walls on non-orthogonal wall cells** (``thinConductiveWall``,
  ``integralHartmann``). ``thinConductiveWall`` diverged from the first time
  step when the cells next to the thin wall were not orthogonal to it (2-D
  duct, 6-29° of non-orthogonality, also without skewness), with or without
  the non-orthogonal correction. ``integralHartmann`` uses the same formula
  and was not tested on such cells. Use cells orthogonal to thin walls
  (hexahedral or prism layers).
* **Convergence of the thin-wall conditions** (``thinConductiveWall``,
  ``integralHartmann``). The wall-normal gradient is set from the last
  potential solution. When the conductance ratio of the wall cell,
  :math:`c_l = \Sigma_w/(\sigma_f \Delta n)`, is large, as on meshes that
  resolve the Hartmann layer, the wall current converges over many potential
  solves: with the flow frozen, on the mesh of ``2D_HuntFlow`` (Ha = 1000),
  the potential residual decreased by a factor e every 122 solves at
  :math:`c = 0.01` and every 4300 solves at :math:`c = 1`, against one solve
  with a perfectly conducting wall. Steady states need correspondingly more
  iterations, and transients lag behind. ``integralHartmann`` uses the same
  update (not measured). An implicit formulation, with the wall conduction in
  the potential matrix, is planned.

-------------------------------------------------------------------------------

.. rubric:: Region coupling

* **Explicit electric coupling.** Each region sees the potential of the
  other from its last solution. With ``picardLoopNoFluid`` the potentials
  are exchanged once per time step, unless ``tightPotentialCoupling`` is
  set. The coupled potential converges slowly without relaxation (about
  0.97 per sweep at Ha = 500, :math:`c = 0.01`); the relaxation of the
  interface potential (``relaxation IQN-ILS`` of ``electricallyCoupledMixed``)
  converges it within each time step (:ref:`usersguide_MHD_multiRegion`).
  The relaxation acts in ``picardLoopNoFluid`` only. It works per patch:
  several relaxed patches in one field converge more slowly than one patch.
  It was verified on two-dimensional ducts; on the three-dimensional WCLL
  cell it converged the coupling only with ``freeLevel`` and
  ``reuseSteps``. Columns kept from earlier time steps (``reuseSteps``) let
  a free potential level drift unless ``freeLevel`` is set.
* **Large three-dimensional interfaces** (``electricallyCoupledMixed``).
  The explicit coupling needs 25 to 45 sweeps per time step, after a
  warm-up of four steps, even with ``freeLevel`` and ``reuseSteps`` (WCLL
  cell, 23 784 interface faces): the explicit exchange has many slowly
  converging modes on a two-dimensional interface.
* **Open outlets.** A ``zeroGradient`` potential at an open outlet lets
  current cross the outlet, into or out of the coupled regions. If no
  condition fixes the potential, part of the interface residual then cannot
  be removed by any iteration; without ``freeLevel`` the coupling residual
  stalls on it. With ``cwall uniform 0``,
  :ref:`thinConductiveWall <thinConductiveWallFvPatchField>` imposes
  :math:`\nabla_n\phi = (\mathbf{u}\times\mathbf{B}_0)\cdot\hat{\mathbf{n}}`,
  that is, no current through the outlet (WCLL cell: :math:`5\times10^{-8}` A,
  against 0.5 A with ``zeroGradient``).
* **freeLevel and separate conductors** (``electricallyCoupledMixed``).
  ``freeLevel`` assumes that the fluid and the walls form one connected
  conductor; this is not checked. With the walls of separate conductors on
  one patch (e.g. two ducts that touch no common fluid) the coupling stalls
  as without ``freeLevel``, and the levels of the conductors can drift
  against each other. The part that ``freeLevel`` removes is exactly the
  same in every sweep only with converged solves, conditions on the other
  patches that do not depend on the interface potential, conductivities
  that do not change between the two solves of a sweep, and matching faces;
  otherwise it drifts a little.
* **Convergence check.** The coupling loops check the potential residual of
  the fluid only with ``tightPotentialCoupling``; ``picardLoopNoFluid``
  checks that of the solid only with the same option in the solid region.
  These residuals do not measure the coupling error; the coupling residual
  of a relaxed interface does (from the fourth sweep of a time step), but it
  can understate the error of the interface potential. The loop residuals
  do not measure the distance from the steady state.
* **Further sweeps of picardLoopNoFluid.** The flow is not solved again, so
  the Lorentz force stays that of the first sweep. Without
  ``tightPotentialCoupling`` the Joule heating keeps the current density of
  the first sweep while :math:`\sigma(T)` is updated.
* **Potential level.** The solid potential has no reference; with insulating
  external boundaries the level of the coupled system floats (the currents
  are not affected).
* **Solid potential and non-orthogonality.** ``electricalConduction`` has no
  non-orthogonal corrector loop for the potential.

-------------------------------------------------------------------------------

.. rubric:: Cost

* The potential equation dominates the cost of a time step.
* ``onePhaseMHD`` keeps a copy of the conductivity field, refreshed after
  every energy solution. The copy stays: its assignment also refreshes the
  neighbour values that ``cyclicAMI`` patches cache when their AMI is
  distributed over processors. The boundary conditions and
  ``electricalConduction`` use the field itself.
* The thin-wall conditions are evaluated at every use: their coefficients
  are recomputed each time the potential equation is assembled.
* The relaxation of ``electricallyCoupledMixed`` rebuilds the QR
  factorisation of its columns at every update, with one global reduction
  per inner product: about :math:`n^2/2` reductions for :math:`n` columns.
  With ``reuseSteps`` and a few hundred columns this costs about a third
  more CPU time on 4 ranks (+35 % with 200 columns on the WCLL cell), and
  more on many ranks. A faster QR is planned.
* Resolving the boundary layers at fusion-relevant Ha leads to large meshes
  and small time steps (:ref:`usersguide_MHD_numerics`). The 3-D validation
  cases of the thesis needed up to about 14,000 CPU hours each.

-------------------------------------------------------------------------------

.. rubric:: Related OpenFOAM limitation

* ``meanVelocityForce`` (OpenFOAM v2606) does not read back its pressure
  gradient at a restart of a GeN-Foam case: it starts from zero. With
  ``relaxation 1`` the first pressure correction restores it; otherwise copy
  its state file before restarting (:ref:`usersguide_MHD_caseSetup`).
