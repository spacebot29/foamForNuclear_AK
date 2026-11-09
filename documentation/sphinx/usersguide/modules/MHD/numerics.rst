.. _usersguide_MHD_numerics:

Mesh, time step and solution control
====================================

MHD flows at high Hartmann number have thin boundary layers that carry a
large part of the current, and the Lorentz force limits the stable time step.
Most of the cost of an MHD case comes from these two facts. This page
collects the guidance of the thesis (:ref:`Morozov, 2026 <MOROZOV2026>`,
§2.3.2) and the resolution that was verified in October 2026
(:ref:`usersguide_MHD_VnV`).

-------------------------------------------------------------------------------

.. rubric:: Boundary layers

With :math:`L` the half-width of the duct along :math:`\mathbf{B}_0`:

* **Hartmann layers** form on walls normal to the field. Thickness
  :math:`\delta_{Ha} \approx L/\mathrm{Ha}`.
* **Side layers** form on walls parallel to the field. Thickness
  :math:`\delta_S \approx L/\sqrt{\mathrm{Ha}}`. Next to conducting walls
  they carry high-velocity jets.

The viscous effect of the layers is small, but the current that flows in them
changes the current, and the Lorentz force, in the whole domain. They must be
resolved, unless a wall condition replaces them (``integralHartmann`` for
Hartmann layers).

-------------------------------------------------------------------------------

.. rubric:: Mesh resolution

The thesis suggests 3-10 cells across the Hartmann layers and 10-30 across
the side layers, with a graded or unstructured transition to a coarse core
mesh. Different Hartmann numbers may need different meshes. The October 2026
duct tests give the following resolution and errors on the flow rate:

.. list-table::
   :widths: 28 42 30
   :header-rows: 1

   * - Wall
     - Resolution
     - Error on the flow rate
   * - Conducting Hartmann wall (explicit or ``thinConductiveWall``)
     - At least 3 cells inside :math:`\delta_{Ha}`, first cell
       :math:`\le \delta_{Ha}/4`
     - +0.1 % to +0.2 %
   * - Insulating Hartmann wall
     - About 9 cells inside :math:`\delta_{Ha}`, first cell
       :math:`\approx \delta_{Ha}/14`
     - +0.26 % (4 cells: +1.05 %)
   * - Side wall
     - At least 6 cells inside :math:`\delta_S`, first cell
       :math:`\le \delta_S/8`, growth ratio :math:`\le` 1.12
     - doubling to 12 cells changed it by :math:`\le` 0.06 %
   * - Hartmann wall with ``integralHartmann`` (U ``slip``)
     - 20 cells along :math:`\mathbf{B}_0`, graded 10:1 toward the
       Hartmann walls
     - within 0.35 % for :math:`c \le 0.01`; 0.5-0.7 % for :math:`c = 0.05`

The cases behind these rows were re-run with the code described in this
guide, with the same results (:ref:`usersguide_MHD_VnV`), except the
side-wall study, which comes from the first October 2026 runs only. With
resolved walls the flow rate converged at second order (observed order 1.78
on three meshes, at Ha = 500).

* **Non-orthogonal and skewed meshes.** All meshes of the duct verification
  were orthogonal. The face current is taken from the flux of the potential
  equation, so the face currents of a cell balance to the solver tolerance
  on any mesh, with the exceptions given in
  :ref:`usersguide_MHD_formulation`; the accuracy of the potential still
  depends on the non-orthogonal correction. On non-orthogonal meshes use
  corrected Laplacian schemes and non-orthogonal correctors (below). The
  non-orthogonal correction was tested separately, on 2-D duct meshes with
  6° to 60° of non-orthogonality: the solver is verified up to 39°, not
  beyond (section *Non-orthogonal correction of the face current* below).
  On skewed meshes the Lorentz force uses the interpolated cell centres
  instead of the face centres, an error of the order of the skewness.
  The thin-wall conditions were verified on wall cells not orthogonal to
  the wall: in a 2-D duct with sinusoidally distorted cells (5.7° to 38.7°)
  ``thinConductiveWall`` gave the pressure gradient of the orthogonal mesh.
  The wall cells of neighbouring thin-wall faces must share a face
  (hexahedral or prism layers along the wall).
* **Two-dimensional and symmetric models.** A mesh one cell thick with
  ``cyclic`` ends is valid for fully developed (quasi-2-D) duct flow. The
  thesis found symmetry planes and 2-D reductions generally invalid for MHD
  flows: the currents are not symmetric even when the velocity is, and the
  end walls of real geometries produce jets that 2-D models miss. Where the
  potential is antisymmetric, the plane needs ``Pot`` ``fixedValue`` (not
  ``zeroGradient``): in the fully developed duct with :math:`\mathbf{B}_0`
  along :math:`y`, a half duct cut by the plane :math:`x = 0`, with ``Pot``
  ``fixedValue 0`` and ``U`` ``slip`` there, reproduced the full duct with
  thin conducting Hartmann walls (velocity within :math:`5\cdot10^{-6}`).

-------------------------------------------------------------------------------

.. rubric:: Time step

* **Courant number.** With ``adjustTimeStep yes`` in ``system/controlDict``,
  ``onePhaseMHD`` limits the Courant number to ``maxCo`` and the step to
  ``maxDeltaT``; the step grows by at most 20 % per step. The Courant number
  is printed only in this mode. GeN-Foam takes the smallest ``maxDeltaT()``
  of all regions (``electricalConduction`` sets no limit;
  ``extendedThermoMechanics`` returns those of its OFFBEAT models), but not less than
  ``minDeltaT``, and calls it after each step to set the next one. The
  limits therefore do not act on the first time step of a run: it is
  ``deltaT`` of ``controlDict``, or at a restart the smaller of that and
  the last step of the previous run (with ``useStoredDeltaT yes`` in
  ``controlDict``, the last step of the previous run). The thin cells of
  the boundary layers and buoyant jets near walls often need ``maxCo`` well
  below 1. In the thesis enclosure case at Ha = 2001: Co < 0.2,
  :math:`\Delta t \approx 0.005` s.
* **MHD stability.** For duct flow the stable step scales as
  :math:`1/N \propto \mathrm{Ha}^{-2}`; at fusion-relevant Ha it can be
  :math:`10^{-6}` to :math:`10^{-7}` s (thesis, p. 10). The relevant time
  scale is the magnetic damping time :math:`\tau_m = \rho/(\sigma B_0^2)`.
  ``maxMagneticDampingNumber`` in ``system/controlDict`` (default: no limit)
  caps the step at that number times the shortest damping time of the
  region, :math:`\min_c \rho_c/(\sigma_c|\mathbf{B}_{0,c}|^2)`. Like
  ``maxCo``, it acts only with ``adjustTimeStep yes``, and not on the first
  time step. Without ``adjustTimeStep`` the solver warns at start-up that the
  key has no effect. A value :math:`\le 0` is a fatal error, raised at
  start-up. While the limit
  is active the log prints ``Magnetic damping number max`` after every step.
  No value of this number has been verified as a stability limit.
* **Steady states.** For a steady target, a pseudo-transient run with
  :math:`\Delta t` much larger than :math:`\tau_m` can be stable thanks to
  the semi-implicit damping term (leave ``maxMagneticDampingNumber`` unset).
  The duct verification (PbLi, Ha = 500-5000,
  :math:`\tau_m` = 3.3 ms to 33 µs) used :math:`\Delta t` = 0.05 s with 4
  outer and 4 inner correctors (resolved walls), and :math:`\Delta t` = 1 s
  with 1 outer and 1 inner corrector (``integralHartmann`` cases). Such runs
  are not time-accurate. Check that the steady result does not depend on
  :math:`\Delta t`.
* **Start-up.** The first time steps are the most fragile: the fluid reacts
  quickly to the field. Tighten the ``Pot`` tolerances and add outer
  iterations during the first part of the run, then relax them (the thesis
  did this for the first 10 s of the enclosure case).

-------------------------------------------------------------------------------

.. rubric:: Discretisation schemes

.. code-block:: cpp

   // system/<region>/fvSchemes (excerpt)
   ddtSchemes
   {
       default         backward;
   }
   gradSchemes
   {
       default         Gauss linear;
   }
   divSchemes
   {
       default         none;
       div(phi,U)      Gauss upwind;
       div(phi,K)      Gauss upwind;
       div(phi,h)      Gauss upwind;
       div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
   }
   laplacianSchemes
   {
       default         Gauss linear corrected;
   }
   interpolationSchemes
   {
       default         linear;
   }
   snGradSchemes
   {
       default         corrected;
   }

* Use ``corrected`` Laplacian and ``snGrad`` schemes on non-orthogonal
  meshes, together with ``nNonOrthogonalCorrectors`` > 0; the same loop is
  applied to :math:`p_{rgh}` and to the potential. ``uncorrected`` is
  acceptable only on orthogonal meshes: on non-orthogonal meshes it is
  inconsistent, and with the potential formulation unstable. The face current of the potential
  comes from the flux of its Laplacian, so it depends on the Laplacian
  scheme, not on ``snGradSchemes``.
* The ``default`` entries of the excerpt cover the schemes of the
  potential and of the Lorentz force. Without them, the potential equation
  needs ``laplacian(interpolate(sigma),Pot)``,
  ``interpolate(sigma)``, ``interpolate(U)`` and ``interpolate(B0)``; the
  Lorentz force needs ``interpolate(C)`` (cell centres); a restart without
  ``JnonOrth`` with a ``corrected`` or ``limited`` Laplacian needs
  ``grad(Pot)``.
* With ``solveEnergy yes`` the energy equation needs ``div(phi,h)`` (or
  ``div(phi,e)`` and ``div(phiv,p)``) and ``div(phi,K)``.

-------------------------------------------------------------------------------

.. rubric:: Non-orthogonal correction of the face current

With a ``corrected`` or ``limited`` Laplacian of the potential, ``onePhaseMHD``
builds the non-orthogonal part of the face current from the cell current
(field ``JnonOrth``) instead of the Gauss gradient of the potential. The
OpenFOAM form made the solver unstable on non-orthogonal meshes: in a 2-D
duct at Ha = 500 from about 11° of non-orthogonality, with a growth rate that
scales with :math:`Ha^2`.

* **Relaxation.** The cell current is under-relaxed from sweep to sweep
  (``nonOrthCurrentRelaxation`` in ``fvSolution/onePhaseMHD``): 0.5 up to
  45° and :math:`\cos^2\theta_{max}` beyond. At start-up the solver prints
  the largest non-orthogonality :math:`\theta_{max}` and this default; a
  value set with ``nonOrthCurrentRelaxation`` replaces the default but is
  not printed.
* **Verified range** (2-D duct, Ha 250-1000, :math:`\Delta t` 0.005-0.05 s,
  1-10 outer correctors): stable up to 39° with any number of
  non-orthogonal correctors; at Ha = 500 the flow rate was within 0.002 % of
  that of the orthogonal mesh (0.001 % at 29°). At 50-60° the potential
  coupling needs
  ``nNonOrthogonalCorrectors`` of 1 or more (with 0 it diverged whatever the
  relaxation; the solver warns). There, however, a spurious in-plane flow of
  up to 3-6 times the mean velocity developed after 15-35 s, also without
  this correction (all Laplacians ``limited``) but not without a magnetic
  field: beyond 39° the solver is not verified.
* **Transients.** The correction lags behind the flow. From rest at 29°,
  with one potential sweep per time step (``nOuterCorrectors 1``,
  ``nNonOrthogonalCorrectors 0``) the pressure gradient was off by up to 2 %
  in the first 0.25 s (5 steps) and by less than 0.1 % after 1 s; with 4 outer
  and 2 non-orthogonal correctors by less than 0.02 % after the first step.
  Use at least 2 non-orthogonal or outer correctors for transients.
* **Restarts.** ``JnonOrth`` is written and read back, so a restart continues
  the iteration. Delete it after a mesh change (``mapFields``, a new mesh): a
  field of the same size from another mesh would be used silently. Without
  the file, a restart starts from
  :math:`\sigma(\mathbf{u}\times\mathbf{B}_0 - \nabla\phi)` of the restart fields.
* **Other schemes.** ``uncorrected`` and ``orthogonal`` have no correction;
  ``faceCorrected``, ``skewCorrected``, ``relaxed`` and the fit schemes keep
  OpenFOAM's correction, which is unstable on non-orthogonal meshes (the
  solver warns).

-------------------------------------------------------------------------------

.. rubric:: Linear solvers and relaxation

* The potential matrix is symmetric: use ``PCG`` with ``DIC``, or ``GAMG``.
  The potential solution dominates the cost of a time step (about 100 PCG
  iterations on 3.3 k cells and 180-195 on 13 k cells in the duct tests);
  ``GAMG`` is the natural choice for large meshes (not yet benchmarked).
* Use a tight absolute tolerance for ``Pot`` (e.g. :math:`10^{-10}` V for
  potentials of the order of :math:`10^{-4}` V) and ``relTol 0`` in
  ``PotFinal``. The potential level is small: set the tolerance relative to
  :math:`u_0 B_0 L`. ``PotFinal`` is also used in the further sweeps of a
  coupling loop with ``tightPotentialCoupling``. The coupling residual of a
  relaxed wall interface cannot fall below the tolerances of the potential
  solvers of the two regions: keep the ``maxResidual`` of the loop about 10
  times above them (:ref:`usersguide_MHD_multiRegion`).
* The resolved-wall duct cases of the verification used equation
  relaxation 0.7 on ``U`` and field relaxation 0.3 on :math:`p_{rgh}`; the
  ``integralHartmann`` cases used factors of 1. None of the reported cases
  relaxed the potential equation.
* The potential equation is not under-relaxed. Entries of
  ``relaxationFactors/equations`` that match ``Pot`` or ``PotFinal``,
  including ``default`` or a wildcard, are ignored, and the solver warns at
  start-up. The equation relaxation of OpenFOAM assumes a positive
  diagonal, while the potential matrix
  (:math:`\nabla\cdot(\sigma_f\nabla\phi)` on the left-hand side) has a
  negative one: before this was changed, a matching entry, even a factor of
  1, flipped the sign of the diagonal.

-------------------------------------------------------------------------------

.. rubric:: Convergence checks

* ``Pot`` initial residual and the printed ``Total current divergence
  error`` (normalise it before quoting it). The divergence error measures
  only the residual of the potential solution, plus, when the potential has
  a reference cell, the net current through the boundary that this cell
  collects (:ref:`usersguide_MHD_formulation`). It does not reveal
  inconsistent boundary conditions: in an October 2026 test where the
  stored thin-wall gradients were dropped at a restart, it was
  :math:`3.4\cdot10^{-4}`, against 735 with the earlier code, which
  recomputed the face current with ``snGrad``; the pressure drop and the
  ``Pot`` residual showed the defect. Use them, not the divergence error,
  to detect such defects.
* The pressure gradient (periodic cases) or the pressure drop between
  interior planes, and probes of ``U`` and ``Pot`` at a few points: their
  relative change over the last 10 % of the run should be below about
  :math:`10^{-4}`.
* For coupled fluid-solid cases, the convergence of the coupling itself
  (:ref:`usersguide_MHD_multiRegion`). The potential residuals do not
  measure it: with ``maxResidual`` :math:`10^{-6}` and no relaxation,
  single-sweep time steps alternated with full ones and the pressure
  gradient oscillated by 0.6 % in a test. With the relaxation of
  ``electricallyCoupledMixed`` (``relaxation IQN-ILS`` on the fluid side),
  the condition prints a coupling residual from the fourth sweep of a time
  step on, and ``picardLoopNoFluid`` stops on it.

The outer-loop convergence rate of the fluid solver alone was about 300 to
900 outer iterations per e-fold of the pressure gradient in the duct tests
(4 outer × 4 inner correctors); a larger time step did not help.
