.. _usersguide_MHD_VnV:

Verification and validation
===========================

This page summarises the evidence available for the MHD module: the
verification and validation in the thesis of I. Morozov
(:ref:`Morozov, 2026 <MOROZOV2026>`, chapter 4), a verification against
the duct-flow benchmark of Smolentsev et al. (:ref:`2015 <SMOLENTSEV201565>`)
carried out by the foamForNuclear developers in October 2026, and a
comparison with the three-dimensional benchmark B2 of the same paper in
November 2026 (both not published).
The October 2026 tests were first run with the code of the
``developments/MHD`` branch with the first fixes of October 2026 (written
pressure, :math:`p_{rgh}` fluxes and thin-wall restart in the fluid solver;
properties, sources and residuals of ``solidConduction``, the former wall
solver). They were then re-run with the code described in this guide, after
the later changes to the potential equation, the wall conditions and the
coupling loops, and with the walls of the explicit-wall cases converted to
``electricalConduction`` (and ``extendedThermoMechanics`` for the heated
wall). The flow rates of the re-runs agree with the first runs to
:math:`10^{-8}` or better, and their velocity and potential fields to
:math:`4\cdot10^{-9}`: the October 2026 numbers below hold for this code.
The thin-wall and ``integralHartmann`` cases were re-run once more after the
change to the implicit thin-wall formulation. Their flow rates agree with
the previous runs to :math:`3\cdot10^{-7}` or better, except an
inlet/outlet duct at :math:`c = 0.1` that the previous formulation did not
converge (not quoted here).
The thesis results (first two tables and the validation) were obtained with
the code of the thesis, before all these changes.

Results are compared with analytical or semi-analytical solutions. The
signs give simulation minus reference.

-------------------------------------------------------------------------------

.. rubric:: Fully developed duct flow (thesis)

Square duct of half-width :math:`a`, field normal to two walls (the Hartmann
walls), insulating side walls. Shercliff's flow has insulating Hartmann walls
(:ref:`Shercliff, 1953 <SHERCLIFF1953136>`), Hunt's flow perfectly
conducting ones (:ref:`Hunt, 1965 <HUNT1965577>`). Periodic duct one cell
long; the thesis does not give the cross-section mesh of these runs.
Pressure-drop coefficient :math:`K`, analytical values from
:ref:`Müller and Bühler (2001) <MULLER2001>`:

.. list-table::
   :widths: 10 15 15 12 15 15 12
   :header-rows: 1

   * - Ha
     - Shercliff, analytical
     - Shercliff, simulation
     - error
     - Hunt, analytical
     - Hunt, simulation
     - error
   * - 10
     - 15.34
     - 15.26
     - −0.52 %
     - 63.50
     - 63.53
     - +0.05 %
   * - 100
     - 110.4
     - 110.1
     - −0.27 %
     - 2562
     - 2567
     - +0.20 %
   * - 1000
     - 1029
     - 1021
     - −0.78 %
     - 95860
     - 96110
     - +0.26 %

Finite-conductivity Hartmann walls at Ha = 1000, wall conductance ratio
:math:`c = \sigma_w t_w/(\sigma a)`, analytical values after Sloan and Smith
(:ref:`1966 <SLOAN1966439>`). Explicit wall: 80 × 80 fluid cells and a solid
5 cells thick; thin wall: the same fluid mesh; core flow
(``integralHartmann`` with ``slip``): 80 × 40 cells without Hartmann-layer
refinement.

.. list-table::
   :widths: 10 13 19 19 20 19
   :header-rows: 1

   * - :math:`c`
     - :math:`K`, analytical
     - explicit wall
     - ``thinConductiveWall``
     - ``thinConductiveWall``, re-run
     - ``integralHartmann``
   * - :math:`10^{-3}`
     - 2021
     - 1977 (−2.18 %)
     - 2019 (−0.10 %)
     - 2012 (−0.44 %)
     - 2040 (+0.94 %)
   * - 10
     - 94980
     - 96110 (+1.19 %)
     - 95660 (+0.72 %)
     - 95874 (+0.94 %)
     - 101900 (+7.29 %)

At :math:`c = 10^{-3}` the thin-wall and core-flow velocity profiles
under-predict the side-jet peak (thesis, Fig. 4.5). The explicit-wall value
at :math:`c = 10` equals the Hunt value of the first table; this may be a
transcription error in the thesis. The re-run column (October 2026) is the
implicit thin-wall formulation on the mesh of ``2D_HuntFlow`` (80 × 80
cells). At :math:`c = 10^{-3}` the earlier explicit formulation gave the
same value. At :math:`c = 10` it had not converged after 1000 time steps
(:math:`K` = 94942 at 50 s, still rising), while the implicit formulation
converged from about 32 s; its +0.94 % is the error of the perfectly
conducting case on this mesh (``2D_HuntFlow`` README).

-------------------------------------------------------------------------------

.. rubric:: Benchmark of Smolentsev et al. (October 2026)

Case A of the benchmark (:ref:`Smolentsev et al., 2015 <SMOLENTSEV201565>`):
fully developed flow in a square duct, PbLi properties, insulating side
walls; A1 with insulating and A2 with thin conducting Hartmann walls
(:math:`c = 0.01`). Periodic duct one cell long, flow rate imposed with
``meanVelocityForce``. The reference is a series solution that reproduces
Table I of the benchmark to :math:`2.5\cdot10^{-4}`; the errors are on the
non-dimensional flow rate at the computed pressure gradient.

.. list-table::
   :widths: 30 14 26 30
   :header-rows: 1

   * - Configuration
     - Ha
     - Mesh
     - Error
   * - A2, ``thinConductiveWall``, resolved walls
     - 500
     - 3.3 k, 6.7 k, 13.3 k cells
     - +0.107 %, +0.055 %, +0.027 %; extrapolated −0.002 % (observed order
       1.78)
   * - A1, insulating walls, resolved
     - 500
     - 3.3 k, 13.3 k cells
     - +1.05 %, +0.26 %
   * - A2, resolved, 3 cells in :math:`\delta_{Ha}`
     - 1000
     - 3.7 k cells
     - +0.21 %
   * - :math:`c = 0.1`, ``thinConductiveWall``
     - 500
     - 3.3 k cells
     - −0.70 %
   * - A1, ``integralHartmann`` + ``slip``
     - 500, 1000, 5000
     - 20 cells along :math:`\mathbf{B}_0`
     - +0.37 %, +0.18 %, +0.03 %
   * - A2, ``integralHartmann`` + ``slip``
     - 500, 1000, 2000, 5000
     - 20 cells along :math:`\mathbf{B}_0`, graded 10:1
     - +0.30 %, +0.03 %, −0.14 %, −0.34 %
   * - A2, ``integralHartmann``, uniform mesh
     - 500, 1000, 5000
     - 20 cells along :math:`\mathbf{B}_0`
     - −0.39 %, −0.88 %, −2.13 %

The velocity profiles, side jets included, agreed with the series solution
to within 0.05-0.64 % of the peak velocity.

-------------------------------------------------------------------------------

.. rubric:: Explicit walls and conjugate heat transfer (October 2026)

* **Explicit Hartmann walls** (``electricalConduction`` regions coupled by
  ``electricallyCoupledMixed``), :math:`c = 0.01`, Ha = 500, compared with
  the same case with ``thinConductiveWall``: +0.24 % for a wall thickness
  :math:`t_w/a = 0.02` and +1.34 % for :math:`t_w/a = 0.05`, i.e. within the
  :math:`O(t_w/a)` difference expected between a finite and a thin wall.
  These runs used a one-cell inlet/outlet set-up, not the periodic one; the
  set-up adds about +1 % to the flow rate against the series solution. At
  Ha = 1000 and :math:`c = 10^{-3}`, in the periodic set-up of the tutorial
  ``2D_HuntFlowExplicitWalls``, an explicit wall with :math:`t_w/a = 0.02`
  gave a pressure-drop coefficient 0.16 % below that of
  ``thinConductiveWall`` on the same fluid mesh (below).
* **Wall restructure (October 2026).** The cases above were first run with
  the former ``solidConduction`` wall, then converted to the two- and
  three-region walls (``electricalConduction``, with
  ``extendedThermoMechanics`` for the temperature) and re-run on the same
  code base: see :ref:`usersguide_MHD_multiRegion`, section 5.
* **Conjugate heat transfer**: a 10 mm steel-like wall
  (``extendedThermoMechanics``) with :math:`k(T)` and a uniform heat source
  of 8 MW/m³, next to 20 mm of PbLi at rest (``onePhaseMHD``), against the
  analytical solution. The largest wall temperature error, 1.35 mK, is close
  to the expected cell-centre offset of the discretisation (1.37 mK); the
  energy balance closes to about :math:`10^{-7}`; serial and 2-rank runs agree to
  :math:`1.1\cdot10^{-6}` K. The former ``solidConduction`` wall gave
  1.38 mK.

-------------------------------------------------------------------------------

.. rubric:: Three-dimensional benchmark B2 (November 2026)

Benchmark B2 of Smolentsev et al. (:ref:`2015 <SMOLENTSEV201565>`) is the
flow out of a magnet measured in the ALEX facility at Argonne National
Laboratory (:ref:`Reed et al., 1987 <REED1987>`;
:ref:`Hua et al., 1988 <HUA1988TM228>`): NaK in a square stainless-steel
duct of half-width :math:`a` = 4.39 cm, with walls 6.6 mm thick
(:math:`c = 0.07`), leaving the fringing field of a dipole magnet at
Ha = 2900 and :math:`N = \sigma a B_0^2/(\rho u_0) = 540`, both based on
the field in the magnet, :math:`B_0` = 1.1 T.

* **Model.** The measured field along the duct is imposed,
  :math:`\mathbf{B}_0 = B_0 f(x/a)\,\hat{\mathbf{y}}`, with :math:`x = 0` at
  the edge of the pole face. The fluid has the conductivity and density of
  NaK, with the viscosity and the velocity set to give these Ha and
  :math:`N`. The walls are an ``electricalConduction`` region of their real
  thickness, coupled by ``IQN-ILS``: two thin walls are not connected where
  they meet at a corner of the duct. A quarter of the duct is modelled, from
  :math:`x = -25a` to :math:`15a`, with a plane of symmetry normal to the
  field and a plane of antisymmetry of the potential (``Pot``
  ``fixedValue 0``); the outlet carries no current (``thinConductiveWall``
  with ``cwall uniform 0``). The mesh has 395 000 fluid and 93 000 wall
  cells, with a first cell of :math:`3\cdot10^{-4}a` at the Hartmann walls
  (about the thickness of the Hartmann layer) and axial cells of
  :math:`0.1a` in the fringing field. The flow was advanced over 20 s, 3.7
  flow-through times, with the MHD code of this guide (explicit walls: the
  implicit thin-wall formulation does not change these results).
* **Results**, against the measurements at :math:`N = 540` and the
  three-dimensional inertialess code of the experimenters, both digitised
  from :ref:`Hua et al. (1988) <HUA1988TM228>`:

  .. list-table::
     :widths: 46 18 18 18
     :header-rows: 1

     * - Quantity
       - FFN
       - 1988 code
       - Measured
     * - Axial pressure gradient at the side wall in the uniform field
         [:math:`\sigma u_0 B_0^2`]
       - 0.0508
       - 0.0520
       - 0.0551
     * - Peak of the axial voltage along the side wall
         [:math:`u_0 a B_0`], at :math:`x/a`
       - 0.339 at 0.20
       - 0.331 at 0.07
       - 0.354 at −0.27
     * - Peak of the pressure difference between the side wall and the
         plane of antisymmetry [:math:`\sigma a u_0 B_0^2`]
       - 0.0430 (0.0574 with the tap correction)
       - 0.0496 (corrected)
       - 0.0536

  In the uniform field both computations lie below the measured pressure
  gradient, FFN by 8 % and the 1988 code by 6 %. The voltage along the side
  wall differs from the 1988 prediction by 2.6 % of the measured peak (rms
  over :math:`-8 \le x/a \le 4.2`). The transverse pressure difference,
  which vanishes in fully developed flow, is largely an effect of the
  measurement: the side pressure was taken through a NaK-filled hole across
  the side wall, along which the axial current of the wall and the field
  produce a pressure difference. Estimated from the axial electric field in
  the wall, with the current density in the hole reduced by the factor
  :math:`2\sigma_w/(\sigma_w + \sigma)` of a cylindrical hole across a
  uniform field, this correction raises the computed peak to 0.0574, 7 %
  above the measured one; the 1988 code applied a correction of a form that
  is not given.
* **Mesh.** On a mesh with half the cells across the duct (104 000 fluid
  cells) the three quantities change by 0.1 %, 0.6 % and 0.7 %. Finer
  cross-sections diverged in the field-free outflow
  (:ref:`usersguide_MHD_limitations`), so the mesh sensitivity is shown
  only towards a coarser mesh.

-------------------------------------------------------------------------------

.. rubric:: Validation: buoyant flow around two heated cylinders (thesis)

The thesis compares ``onePhaseMHD`` with the experiment of Courtessole et al.
(:ref:`2024 <COURTESSOLE2024A6>`) and the simulations of Mistrangelo et al.
(:ref:`2023 <MISTRANGELO20232005>`): buoyant GaInSn flow around two
differentially heated horizontal cylinders in a box, with a vertical
magnetic field, :math:`\mathrm{Gr} = 2.5\cdot10^7` and Ha = 502, 716, 1001
and 2001.

* 3-D mesh of 7.3 million cells with boundary-layer refinement on all walls;
  500 s of simulated time to the steady state; up to about 14,000 CPU hours
  per case.
* The steady temperature on the centre line agrees well with the
  thermocouple data; the error is larger on the wall profile. Velocity
  profiles and peak velocities agree with the simulations of Mistrangelo et
  al. The thesis gives no quantitative error measure.

The thesis also applies the module to a 2-D slice of a WCLL breeding blanket
and calls the result qualitative only.

-------------------------------------------------------------------------------

.. rubric:: Verified envelope

.. list-table::
   :widths: 40 60
   :header-rows: 1

   * - Covered
     - Not covered (yet)
   * - Fully developed duct flow, Ha = 10-1000 (resolved walls) and up to
       5000 (``integralHartmann``); one 3-D duct flow out of a fringing
       field, Ha = 2900 (benchmark B2), against measurements and the 3-D
       code of the experimenters
     - Other 3-D duct flows; refined meshes in the weakly damped outflow
       of B2 (diverged); time-accurate transients; turbulent flows
   * - Insulating, perfectly conducting and thin conducting walls
       (:math:`c = 10^{-3}` to 10); explicit Hartmann walls, two-dimensional,
       with the relaxed coupling of ``electricallyCoupledMixed``; the
       convergence of the relaxed coupling on one 3-D breeding-blanket cell,
       with ``freeLevel`` and ``reuseSteps`` (pressure drop against a
       converged-coupling reference, :ref:`usersguide_MHD_multiRegion`)
     - Explicit side walls; corners between explicit walls; thin-wall
       conditions at corners (not verified); convergence of the relaxed
       coupling on other 3-D cases
   * - Uniform :math:`\sigma`; orthogonal meshes; serial and 2 MPI ranks.
       Non-orthogonal 2-D duct meshes with sinusoidally distorted cells up
       to 39°, with the flow rate within 0.002 % of that of the orthogonal
       mesh (tests of the fixes, :ref:`usersguide_MHD_numerics`), also with
       thin conducting walls (38.7°). Thin walls on 2 MPI ranks (decomposed
       across the walls), continued across cyclic patches, and ending on a
       plane of antisymmetry of the potential (half duct). Conservation of
       the current with
       :math:`\sigma(T)` varying by ±30 % in the fluid (face currents
       balanced to the solver tolerance; no reference solution)
     - Temperature-dependent :math:`\sigma` in the fluid against a reference
       solution; non-orthogonal meshes beyond 39°, and uniformly sheared
       meshes beyond 20° (diverged at 28.8°); 3-D and polyhedral meshes;
       periodic ducts decomposed along the periodic direction (wrong
       results, :ref:`usersguide_MHD_limitations`)
   * - Buoyant MHD flow, qualitative (thesis); conjugate heat transfer
       without flow; heated walls with :math:`\sigma_w(T)` and conduction
       across a duct flow, without buoyancy (2-D tutorial)
     - Buoyant MHD flow with quantitative error measures; convective heat
       transfer with MHD flow
   * - Field normal to the Hartmann walls
     - Oblique field (spurious secondary flow of 5-7 % of the mean velocity
       at 30°, in a test of the first October 2026 runs, not re-run)

-------------------------------------------------------------------------------

.. rubric:: Tutorials and regression tests

The MHD tutorials are regression tests, all three in the fast list of
``tutorials/Alltest``. Each ``Alltest`` runs the case and computes the
pressure-drop coefficient
:math:`K = -(a^2/\mu u_0)\,\mathrm{d}p/\mathrm{d}z` from the pressure
gradient that ``meanVelocityForce`` prints. The first two fail if the run
fails or if :math:`K` is more than 1.5 % from the analytical value of the
thesis; the checks of the third are listed below the table.

.. list-table::
   :widths: 30 34 18 18
   :header-rows: 1

   * - Tutorial
     - Case
     - Reference
     - Result
   * - ``featureCases/2D_HuntFlow``
     - Hunt's flow, Ha = 1000, periodic duct, 80 × 80 cells, 30 s
     - :math:`K` = 95860 (thesis)
     - 96780 (+0.96 %)
   * - ``featureCases/2D_HuntFlowExplicitWalls``
     - Hartmann walls of :math:`c = 10^{-3}` as an ``electricalConduction``
       region (:math:`t_w/a = 0.02`, 1 cell across), ``IQN-ILS`` with 6
       sweeps per time step, 40 s
     - :math:`K` = 2021 (thesis)
     - 2010.8 (−0.50 %)
   * - ``featureCases/2D_HuntFlowHeatedWalls``
     - The same walls with heat conduction, as two regions on one wall mesh:
       ``extendedThermoMechanics`` (temperature, ``polynomial``
       :math:`k_w(T)`) and ``electricalConduction`` (:math:`\sigma_w(T)`,
       temperature mapped with ``mapNearest``); one wall heated by
       :math:`5\cdot10^8` W/m³, the other cooled; ``IQN-ILS`` with 6 sweeps
       per time step, 40 s
     - :math:`K/K_{uniform} - 1` = −5.293 % (thin-wall series, two
       different Hartmann walls)
     - −5.287 %

* ``2D_HuntFlow``: on meshes of 60 × 60, 80 × 80 and 120 × 120 cells the
  difference from the analytical value decreases at second order (observed
  order 2.0-2.1); the +0.96 % of the tutorial mesh is a discretisation error.
  The test fails for the bias of an inlet/outlet set-up (−22 %) and for
  insulating Hartmann walls (−99 %).
* ``2D_HuntFlowExplicitWalls``: run to 150 s, :math:`K` converges to 2009.0
  (−0.59 %); ``thinConductiveWall`` on the same fluid mesh gives 2012.2
  (−0.44 %, the discretisation error). The test fails for insulating
  Hartmann walls (−49 %) and for one exchange of the potentials per time
  step (+19 %).
* ``2D_HuntFlowHeatedWalls``: the ``Alltest`` makes 7 checks. Three
  temperatures (the peak of the heated wall and the two fluid-wall
  interfaces) against a 1-D Kirchhoff solution: within 2.2·10⁻³ K,
  tolerance 10⁻² K; the heat flux through the cooled face and the energy
  balance: 9.8·10⁻⁶, tolerance 10⁻⁴; :math:`K` against a two-region run
  with :math:`\sigma_w(T)` frozen at the converged wall temperature:
  3.6·10⁻⁵, tolerance 2·10⁻⁴;
  :math:`K/K_{uniform}`, with :math:`K_{uniform}` of
  ``2D_HuntFlowExplicitWalls``, against the thin-wall series: −5.287 %
  against −5.293 %, tolerance 0.1 %. At 40 s the temperatures are still
  2.2·10⁻³ K from their steady values: the relaxation acts on the electric
  coupling only, and the thermal coupling of the thin wall converges
  slowly (:ref:`usersguide_MHD_multiRegion`, section 6); at 150 s the
  difference is 3.2·10⁻⁵ K, the boundary conductivity :math:`k(T_{cell})`
  of OFFBEAT and the Joule heating. Without the heat source the three
  regions give the :math:`K` of ``2D_HuntFlowExplicitWalls``.
* The Python API writes the three cases (``pythonapi/tutorials/featureCases``,
  :ref:`MHD page of the Python API <pythonapi_mhd>`): the meshes and fields
  are identical to those of the tutorials, and the dictionaries differ only
  by entries that the solvers do not read or that repeat a default value.
