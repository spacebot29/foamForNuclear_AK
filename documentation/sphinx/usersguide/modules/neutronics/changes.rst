.. _userguide_neutronics_changes:

Changes from earlier versions
=============================

This page lists what changes for a case prepared for an earlier version of the
neutronics module: the inputs that now stop the run or are read differently,
with what to write instead, and the numerical changes that move results, with
their size where it was measured on a tutorial or a test case. The other pages
of this guide describe the code of this version only. Input checks that stop a
run on an inconsistent input (for example those of the states of
*nuclearData*) are described on the pages of the inputs and are not repeated
here.

-------------------------------------------------------------------------------

Inputs that stop the run or are read differently
------------------------------------------------

* ``pTarget`` in *reactorState*
  (:ref:`neutronics_the-reactorstate-dictionary`). ``pTarget`` was the name
  of ``power`` until January 2026. The versions from January 2026 ignored it
  without a message: the spatial solvers took a target power of 1 W, and point
  kinetics stopped on the missing ``power``. It now stops the run at start-up
  with an error that names ``power``. Write ``power``.

* ``liquidFuel`` in ``system/controlDict``
  (:ref:`userguide_neutronics_neutronicsProperties`,
  :ref:`userguide_neutronics_coupling`). The entry was read there until
  January 2026. The versions from January 2026 ignored it without a message
  and took the fuel type of *neutronicsProperties*. The entry, ``true`` or
  ``false``, now stops the run at start-up with an error that names
  ``liquidFuel`` of ``constant/<region>/neutronicsProperties``. Write
  ``liquidFuel`` in *neutronicsProperties*.

* ``power`` of a start time written by an earlier version in eigenvalue mode
  (:ref:`neutronics_the-reactorstate-dictionary`). Earlier versions wrote
  ``power`` and the power densities before the normalisation (in a 20-step
  2D_MSFR test :math:`3.4 \times 10^{-4}` above the target :math:`P_t`), and
  an eigenvalue run restarted from such a time took that ``power`` as its
  target. Set ``power`` to the target in a start time written by an earlier
  version.

* ``GEMReferenceFlow`` in *reactorState*, point kinetics with a GEM term
  (:ref:`GEMFeedback <GEMFeedback>`). Earlier versions wrote the GEM
  reference flow as ``GEMReferenceFlow``, the sum over the zone of the face
  flux times the face area (m5/s with a volumetric ``phi``). This version
  writes ``GEMReferencePhi``, the sum of the face flux ``phi``, and does not
  read ``GEMReferenceFlow``. A restart (``fissionPower`` present) with an
  active GEM term that finds ``GEMReferenceFlow`` without ``GEMReferencePhi``
  stops at start-up with an error naming both keys, since the old value cannot
  be converted without the face fluxes at the start of the transient. Restart
  such a transient from its steady state.

* ``coolantFeedbackZones`` in *nuclearData*, point kinetics
  (:ref:`userguide_neutronics_pointKinetics_flatKeywords`). The entry was
  written in earlier versions of the tutorials ``2D_FFTF``,
  ``1D_MSR_pointKinetics`` and ``1D_thermalMSR_pointKinetics`` and of this
  guide, but no version read it: the coolant temperature and density were
  averaged over the whole mesh. It now stops the run at start-up, with or
  without the block ``reactivityFeedback``, with an error that names
  ``coolFeedbackZones`` and the ``zones`` of the ``TCool`` and ``rhoCool``
  terms. Write ``coolFeedbackZones``, or the ``zones`` of the ``TCool`` and
  ``rhoCool`` terms of ``reactivityFeedback``. In ``2D_FFTF``, whose coolant
  zones ``DRI_GPL DRI_IFU DRI_OFU`` hold 17.8 % of the volume, the coolant
  density reactivity after 2 s of a shortened transient is 0.17 pcm with the
  whole mesh and 0.39 pcm with the zones.

* ``externalReactivityNameFromFMU`` in *nuclearData*, point kinetics
  (:ref:`userguide_neutronics_pointKinetics`). The entry of earlier inputs is
  read by no code and gives a warning at start-up. Give a value received from
  an FMU with a ``timeProfileReactivity`` term with ``timeProfile { type fmi;
  nameFromFMU <port>; }``, or with the flat keyword
  ``externalReactivityTimeProfile`` of the same form. The other keywords that
  no code reads, and the warnings they give, are listed in
  :ref:`neutronics_tipsAndTricks`.

* ``zones`` at the top level of *nuclearData*, spatial solvers
  (:ref:`XS <XS>`). This format of earlier versions stops the run with an
  error that shows the ``states`` format. Give the zones in the states of the
  list ``states`` (:ref:`userguide_neutronics_nuclearData`).

* ``polyharmonicSplineMode 4`` in *neutronicsProperties*
  (:ref:`userguide_neutronics_nuclearData`). Earlier versions accepted mode 4,
  :math:`\phi(r) = r^4 \ln r`, whose system is singular for some spacings of
  the states. It now stops the run at start-up with an error. Use 1, 2 or 3.

* Mapping into ``alphat``, liquid fuel (:ref:`userguide_neutronics_coupling`).
  Earlier versions had a field ``alphat`` [kg/(m s)] in the precursor
  diffusion coefficient, into which the liquid-fuel tutorials mapped the
  laminar thermal diffusivity ``thermo:alpha`` of the fluid. A mapping into
  ``alphat`` now stops the run at start-up with an error that names ``nut``.
  Map ``nut`` from a turbulent fluid region, as ``2D_MSFR`` and
  ``1D_MSR_pointKinetics`` do, and nothing from a laminar one. The change of
  the results is given in the next section (precursor diffusion coefficient).

* SN angular-flux files ``angularFlux_<g>_<d>``
  (:ref:`userguide_neutronics_initialAndBC`,
  :ref:`SNNeutronics <SNNeutronics>`). Earlier versions named the angular
  fluxes ``angularFlux_<g>_<d>``; their names are now
  ``angularFlux_<g>_d<d>``. A start time with files of the old names and none
  of the new names stops with an error that gives the new names. Rename them
  in the time directory of the region (of each processor directory if
  decomposed), for example with

  .. code-block:: bash

     for f in $(ls | grep -E '^angularFlux_[0-9]+_[0-9]+'); do mv $f $(echo $f | sed -E 's/^(angularFlux_[0-9]+)_/\1_d/'); done

* Linear-solver patterns ``"adjoint_flux.*"`` and ``"adjoint_prec.*"`` in
  *fvSolution*, adjoint (:ref:`userguide_neutronics_numerics`). The tutorials
  and the Python API of earlier versions wrote these patterns, which match no
  field of the adjoint solver, so that an adjoint run that has only these
  patterns stops at its first solve (``Entry 'adjointFluxStar0' not found``).
  Write ``"adjointFlux.*"`` and ``"adjointPrec.*"``.

* Option ``-legacy`` of GeN-Foam (:ref:`userguide_neutronics_coupling`). The
  option converted the input of GeN-Foam V1 (``solveNeutronics``,
  ``solveFluidMechanics`` and the other entries of ``system/controlDict``); it
  now stops with an error that points to ``system/regionsDict``. Select the
  region solvers in ``regionSolvers`` of ``system/regionsDict``.

-------------------------------------------------------------------------------

Numerical changes that move results
-----------------------------------

* SN in eigenvalue mode, fission source
  (:ref:`userguide_neutronics_formulation`). Earlier versions took the prompt
  fission of the other groups from their latest fluxes and that of the group
  itself into the inner iterations, with :math:`k_\mathrm{eff}` from the power
  ratio: a one-group problem did not converge (the converged inner problem
  gives :math:`k' = \beta k_\infty/(1 - (1-\beta) k_\infty/k)`, slope
  :math:`-(1-\beta)/\beta` at :math:`k_\infty`). This version takes the
  fission source of the start of each call, as diffusion and SP3: converged
  eigenvalues are unchanged (a 2-D Godiva box, 60 iterations: 1.3095471885 in
  every digit) and the iterations converge at the rate of the power method,
  more slowly in that case (keff error after 20 iterations
  :math:`1.2 \times 10^{-6}`, earlier :math:`1.1 \times 10^{-7}`); results
  after a few iterations change (Godiva box after one iteration: 0.878,
  earlier 0.996).

* Adjoint diffusion, order of the groups
  (:ref:`userguide_neutronics_formulation`). Earlier versions swept the
  groups of ``adjointDiffusionNeutronics`` from the first to the last, which
  lags the down-scattering terms of its transposed scattering matrix: with
  more than one group :math:`k_\mathrm{eff}` did not converge. On a two-group
  infinite medium (:math:`k_\infty` = 1.1838791) it ended between the
  limits 0.1 and 5 (0.354 after 500 iterations); in the eigenvalue stage of
  ``2D_MSFR`` with solid fuel it was 0.898 after 20 iterations and still
  changing by 0.9 % per iteration. This version sweeps from the last group to
  the first and gives :math:`k_\infty` in every digit.

* Adjoint diffusion with liquid fuel, scheme of the precursor convection
  (:ref:`userguide_neutronics_numerics`). Earlier versions used the
  ``default`` divergence scheme for it (``Gauss linear`` in the tutorials):
  in the eigenvalue stage of ``2D_MSFR`` most of the precursor solves stopped
  at 1000 iterations with a final residual above the initial one, and
  :math:`k_\mathrm{eff}` reached the limits 0.1 and 5 (0.317 after 20
  iterations). This version uses the entry of the forward convection,
  ``div(phi_,precStar_)`` (``Gauss upwind`` in the tutorials), and gives
  0.973009102 after 150 iterations, against 0.973009105 from diffusion on the
  same state.

* Boundary condition ``albedoSP3`` (:ref:`userguide_neutronics_initialAndBC`,
  :ref:`albedoSP3FvPatchField <albedoSP3FvPatchField>`). Earlier versions
  applied the condition with the value :math:`\phi^*_P` of the boundary cell
  instead of the face value, which made the boundary current larger by the
  factor :math:`1 + \gamma\,d/D` on the zeroth moment (:math:`1 - a\,d` in the
  notation of the class page), a :math:`k_\mathrm{eff}` error of first order
  in the size of the boundary cells. On the bare slab of the
  boundary-condition page (one group, 1.5 m, :math:`\gamma = 0.5`,
  :math:`D` = 0.1275 m) :math:`k_\mathrm{eff}` differed from the analytical
  value by -556 pcm (diffusion) and -457 pcm (SP3) with 15 cells, decreasing
  as :math:`d`, where this version gives +18 and +26 pcm, decreasing as
  :math:`d^2`. In the eigenvalue stage of 2D_MSFR that form gave
  :math:`k_\mathrm{eff}` lower by 104 pcm with both forms converged (107 pcm
  at the end of the 600 steps of the tutorial), in the stage steadyStateN of
  3D_KIWI-B-4E by 182 pcm.

* Face values of ``albedoSP3`` on a restart
  (:ref:`userguide_neutronics_initialAndBC`). Earlier versions recomputed the
  face values of every field when it was read, so that SP3 with the condition
  on both moments changed at the first iteration after a restart: a 30-cell
  slab in SP3 with ``albedoSP3`` on both moments gave -42.7 pcm at the first
  iteration, where this version restarts with the same ``keff`` in every
  digit.

* Eigenvalue iteration of the spatial solvers
  (:ref:`neutronics_the-reactorstate-dictionary`). Earlier versions scaled the
  fluxes on the current cross sections and volumes only at the first
  iteration of a run, so that before convergence ``keff`` also contained the
  change of the power of the previous fluxes between two iterations: in
  3D_SmallESFR up to 136 pcm lower with diffusion and 357 pcm lower with SN,
  whose single outer iteration per call accumulates it, and a restart after 5
  iterations differed from the uninterrupted run by 59 pcm (diffusion) and
  55 pcm (SN) at iteration 6. The converged ``keff`` is the same within what
  the tolerance of the flux solvers allows: once the group solves take no
  iteration, ``keff`` stays where the iteration stands (2D_MSFR eigenvalue
  stage: 0.6 pcm between the two versions after 2000 iterations).

* First iterations of SN in eigenvalue mode
  (:ref:`userguide_neutronics_subsolvers`). Earlier versions computed the
  precursors of the first step from the fluxes before the normalisation, so
  that the first iteration had the delayed source of the initial flux level
  (from the uniform flux 1 of the tutorials, :math:`10^{-16}` or less of its
  value at ``power``). :math:`k_\mathrm{eff}` of the first iterations now
  differs from that of earlier versions (``Godiva_SN``: +487 pcm at the first
  iteration, +56 pcm at the second); the converged :math:`k_\mathrm{eff}` does
  not.

* Time step after the first one (:ref:`userguide_neutronics_numerics`).
  Earlier versions applied the power criterion (``maxPowerVariation``) after
  the first time step of a run as well: SP3, SN, adjoint and point kinetics in
  every run, diffusion in runs that do not start at t = 0. In eigenvalue runs
  this could cut the time step after the first iteration by many orders of
  magnitude, so the same
  ``deltaT`` and ``endTime`` now give fewer iterations (stage steadyStateN of
  3D_KIWI-B-4E with the settings of those versions: 23 instead of 297). Check
  that :math:`k_\mathrm{eff}` has converged, or set ``adjustTimeStep false``.
  In transients the neutronics no longer limits the second time step, which
  can be 1.2 times the first whatever the power change in the first. A
  diffusion run from t = 0 whose first time step is the ``deltaT`` of
  *controlDict* behaves as before. With a shorter first time step (a smaller
  ``deltaT`` in ``0/uniform/time``) earlier versions skipped the criterion
  until the time passed that ``deltaT``, and with a first time step that
  OpenFOAM lengthens to reach a write time they applied it after that step;
  in both cases, from the second time step on, the power change over each
  time step now limits the next one.

* Transient started from an eigenvalue result
  (:ref:`userguide_neutronics_numerics`). Earlier versions multiplied the time
  derivatives by 0 in eigenvalue mode, which stored an old-time copy of every
  flux and precursor field (for ``Godiva_SN``, of its 736 angular fluxes)
  and, with ``backward``, gave the first step of such a transient the fluxes
  and precursors of the last but one eigenvalue iteration as second old-time
  level.

* SP3 transients (:ref:`userguide_neutronics_formulation`,
  :ref:`userguide_neutronics_limitations`). Earlier versions evaluated the
  fission source :math:`F` once per call of the solver in transient mode and
  kept it during the sweeps (the inner iterations), so that the computed power
  depended on the number of time steps and of coupling iterations: in the
  one-group reflected slab of the SP3 limitations, 1.014 instead of 2.010
  times the initial power after 10 steps of 1 ms.

* ``implicitPredictor`` with SP3 (:ref:`userguide_neutronics_limitations`).
  With the predictor, a critical slab (1 group, fixed-value ends, steps of
  1 ms) gave 1.73, 2.89, 3.85, -2.69 and -76.1 times the initial power in the
  first five steps in earlier versions; it now stays at its power. In a
  2D_MSFR transient with solid fuel, 10 steps of 1 ms in which every call
  stops at 50 iterations, earlier versions reached :math:`5.8 \times 10^9` W
  at the third step, then stopped; this version gives
  :math:`1.65 \times 10^8` W with the predictor and
  :math:`5.06 \times 10^7` W without.

* Liquid-fuel precursor equation of the spatial solvers
  (:ref:`userguide_neutronics_formulation`). Earlier versions solved the
  equation without the continuity correction, with :math:`D_C` instead of
  :math:`\alpha_f D_{C,f}` in the diffusion term (2.5 times larger in the
  2D_MSFR heat exchanger, :math:`\alpha = 0.4`) and with the interpolated flux
  also on identical meshes. Their convection term then contained
  :math:`\tilde{C}_k\,\nabla \cdot \varphi` of the interpolated flux, a source
  or sink of precursors: in the 2D_MSFR steady state (600 eigenvalue
  iterations) the precursors were negative in 73 to 1,657 of the 8,595 cells
  depending on the group, and the decays of a group were 0.11 (longest lived)
  to 2.9 times its production. With the present form no cell is negative,
  the decays equal the production within :math:`10^{-5}` in every group, and
  :math:`k_\mathrm{eff}` is 39.5 pcm higher.

* Precursor diffusion coefficient, liquid fuel
  (:ref:`userguide_neutronics_formulation`). Earlier versions added the field
  ``alphat`` [kg/(m s)] to :math:`\mu/\mathrm{Sc}` and divided the sum by
  :math:`\rho_\mathrm{cool}`; the liquid-fuel tutorials mapped into it the
  laminar thermal diffusivity ``thermo:alpha`` of the fluid. The coefficient
  now has the turbulent term :math:`\nu_t/\mathrm{Sc}_t` with the field
  ``nut``. In the 2D_MSFR steady state (600 eigenvalue iterations) the
  turbulent term (``nut`` 4e-5 to 5e-3 m\ :sup:`2`/s, against about 3e-6
  m\ :sup:`2`/s before) moves up to 0.6 % of the precursors of a group out of
  the core zone and lowers :math:`k_\mathrm{eff}` by 1.4 pcm. In
  ``1D_MSR_pointKinetics``
  (:doc:`tutorial page <../../tutorials/reactorCases/1D_MSR_pointKinetics>`)
  earlier versions used the laminar thermal diffusivity of the fluid in place
  of ``nut`` (a diffusion coefficient of about 2.7e-6 m\ :sup:`2`/s), which
  changed the result by less than 0.01 pcm: GeN-Foam then gave 111.05 and
  150.86 pcm for ``liquidFuelBeta`` at nominal and reduced flow (analytic
  values without diffusion 111.05 and 150.85 pcm; this version 111.26 and
  151.05 pcm).

* Feedback weights of point kinetics
  (:ref:`userguide_neutronics_pointKinetics`). The flux-squared weights of the
  feedback averages are computed at the first solve and kept. Earlier versions
  computed them again at every solve, so that the averages of unchanged
  fields varied in their last digits with the amplitude (relative differences
  of the order of :math:`10^{-14}`).

* Flow of the GEM term (:ref:`GEMFeedback <GEMFeedback>`). Earlier versions
  multiplied each face flux by the face area, so that the flow fraction also
  depended on how the flow was distributed over faces of different size. In
  the 2D_FFTF tutorial, whose zone faces differ in area by a factor 25, the
  flow fraction changes by at most 2.1e-4 between the two forms, the GEM
  reactivity by at most 0.085 pcm and the power by at most 0.016 %. The name
  of the reference flow in *reactorState* changed as well (``GEMReferenceFlow``
  in the first section).

* ``flux<g>``, ``oneGroupFlux`` and ``prec<k>`` written by point kinetics
  (:ref:`userguide_neutronics_pointKinetics`). Earlier versions multiplied
  them at every solve (the 24 group fluxes and ``oneGroupFlux`` of 2D_FFTF at
  each time step); the written values differ from those of earlier versions
  in the last digits.

* Point kinetics solved several times in a time step (``picardLoop``,
  ``picardLoopNoFluid``, FMU iterations;
  :ref:`userguide_neutronics_pointKinetics`). Earlier versions divided by the
  powers at the beginning of the step at every solve, so that the rescaling
  compounded over the solves of a step (the power density of the shortened
  2D_FFTF test was 0.51 % above the point-kinetics power after 2 s). Runs that
  solve point kinetics once per time step were not affected: a ``Level_0``
  coupling without loop, or a loop that converges at its first sweep, as in
  the full 2D_FFTF tutorial (one solve in each of its 15,646 transient time
  steps).

* Mesh deformation after a restart (:ref:`userguide_neutronics_coupling`).
  Earlier versions took the mesh read at the start of the run as the
  undeformed mesh, so a restarted run added the deformation of the restart
  time to the displacement (up to :math:`2.9 \times 10^{-3}` m in a
  3D_SmallESFR test) unless ``<restartTime>/<region>/polyMesh`` was deleted.

* SN with mesh deformation (:ref:`userguide_neutronics_coupling`). Earlier
  versions kept the face fluxes :math:`\boldsymbol{\Omega}_d \cdot
  \mathbf{S}_f` of the directions of the mesh read at the start of the run,
  so the streaming term used the face areas of that mesh with the cell
  volumes of the moved one (3D_SmallESFR with SN and a displacement of up to
  :math:`6.2 \times 10^{-3}` m: :math:`k_\mathrm{eff}` 11.6 pcm higher after
  10 eigenvalue iterations).

-------------------------------------------------------------------------------

Other changes
-------------

* Reactivity feedback of point kinetics
  (:ref:`userguide_neutronics_pointKinetics_flatKeywords`). The terms can be
  given in the block ``reactivityFeedback``; cases without the block keep
  working, with the terms built from the flat keywords of earlier versions.

* SN on 2-D and 1-D meshes (:ref:`userguide_neutronics_subsolvers`). Earlier
  versions solved the 8 octants on every mesh (twice the work in 2-D); this
  version solves 4 octants in 2-D and 2 in 1-D, with the same results at
  round-off once the iterations converge.

* Solid-fuel precursors in eigenvalue mode
  (:ref:`userguide_neutronics_formulation`). Earlier versions of diffusion and
  SP3 solved them again after the sweep, with the same :math:`F` and the same
  result; they are now solved once per step.

* ``diffCoeffName`` of ``albedoSP3``
  (:ref:`albedoSP3FvPatchField <albedoSP3FvPatchField>`). Earlier versions
  had the default ``diffCoeffName``, which names no field, and stopped with a
  lookup error when the keyword was missing. The default is now ``Dalbedo``.

