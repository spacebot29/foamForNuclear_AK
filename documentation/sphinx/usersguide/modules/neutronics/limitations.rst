.. _userguide_neutronics_limitations:

Limitations and known defects
=============================

The first section lists the limits of the models. The second lists defects of
the code of this version. The guide describes the code as it is, and the pages
that document an affected input carry a short note. Effects quoted with a
number were measured on tutorials or test cases; the others come from reading
the code.

-------------------------------------------------------------------------------

Model limits
------------

* One neutronics region per case: *reactorState* belongs to the case, and a
  second neutronics region stops with an error at start-up.
* Eigenvalue mode: :math:`k_\mathrm{eff}` is limited to [0.1, 5]; the number of
  time steps sets the number of power iterations, without a convergence
  check.
* SP3 requires a positive total cross-section in every cell (no void zones):
  a cell where it is 0 stops the run with an error naming the energy group and
  the cell zones. A negative value, from cross sections extrapolated outside
  the states of nuclearData (as in the stage steadyStateN of 3D_KIWI-B-4E,
  which maps neither ``TFuel`` nor ``rhoCool``), gives a negative
  second-moment diffusion coefficient and a warning, once per group and run.
* SN: no discontinuity factors, no reflective or albedo boundary condition
  (vacuum only), scattering up to Legendre order 7 (a higher
  ``legendreMoments`` stops the run); transients are not tested
  and not accelerated; :math:`8NG` fields to solve and to write.
* Adjoint diffusion: eigenvalue mode only (a transient run stops with an
  error at start-up); no tutorial.
* ``isLowMemory true`` (scattering fields not stored): SN only; diffusion,
  SP3 and adjoint stop with an error.
* External source: diffusion and point kinetics (solid and liquid fuel)
  only; SP3, SN and adjoint ignore it with a warning, and diffusion stops
  with an error in eigenvalue mode.
* Liquid fuel: the spatial solvers and point kinetics use different forms of
  the precursor transport equation. The spatial form has no continuity
  correction, interpolates the face flux from the mapped velocity, and its
  diffusion term has no fuel fraction on the faces (in the 2D_MSFR heat
  exchanger, :math:`\alpha = 0.4`, its diffusivity is 2.5 times that of the
  point-kinetics form). The effect on results has not been quantified.
* Point kinetics: the flux shape is fixed (amplitude only); the feedback
  averages use the flux squared instead of the product of flux and
  importance; the GEM level correlation is that of FFTF; one implicit Euler
  step per time step, so a super-prompt-critical step with
  :math:`(\rho - \zeta - \beta)\Delta t/\Lambda` above about 1 stops the
  run with an error instead of giving a negative power.
* Control rods move along ``axialOrientation`` (*neutronicsProperties*),
  entering from the side it points to, with the follower on the other side.
* ``adjustDiscFactors`` with moving control rods is not supported: the
  adjustment integrates each zone over its own cells, while the rod and
  follower cells beyond the tip take the factor of the other zone.
* Cross-section interpolation with several variables combines them in their
  own units, without normalisation.
* ``powerDensity`` is per unit fuel volume: the thermal-hydraulics and
  thermo-mechanics must use the same fuel fraction as *nuclearData*.

-------------------------------------------------------------------------------

Known defects of the present code
---------------------------------

**Iterations**

* Point kinetics with solid fuel (no iterations) reports a residual of 0 to
  the coupling loop.

**SP3**

* Transients: an inner iteration solves the zeroth and then the second
  moment of each group, and only the zeroth-moment equation holds the
  prompt fission of the group implicitly. A time step then needs more inner
  iterations the closer a reactivity step is to :math:`\beta`. In a
  one-group reflected slab, after a step of 0.5, 0.75, 0.9 and 0.97
  :math:`\beta` from a converged eigenvalue state, with time steps of 1 ms
  and exact linear solves, the residual of the first time step is
  multiplied by 0.915, 0.954, 0.980 and 0.99 at each inner iteration after
  its first iterations. To reach ``neutronIterationResidual``
  :math:`10^{-10}` a time step takes 144 inner iterations on average at
  0.5 :math:`\beta` (209 at the first; 32 with ``aitkenAcceleration``) and
  270 on average at 0.75 :math:`\beta`, where the first two time steps
  stopped at the limit of 300 (residuals :math:`7.2 \times 10^{-9}` and
  :math:`1.5 \times 10^{-10}`); at 0.9 :math:`\beta` every time step stopped
  at 300. Diffusion takes 2 to 3. At
  0.5 :math:`\beta` the power is that of diffusion within
  :math:`4 \times 10^{-5}` after the first time step and
  :math:`1.5 \times 10^{-7}` after 10 ms. With ``maxNeutronIterations`` 50
  and ``neutronIterationResidual`` :math:`10^{-6}`, the settings of the slab
  and 2D_MSFR tutorials (the default of ``maxNeutronIterations`` is 10), the
  power after the first time step is 0.57 %, 7.1 % and 33 % below that of
  diffusion at 0.5, 0.75 and 0.9 :math:`\beta`, and within 0.75 % of it
  after 10 ms. In the shortened 2D_MSFR transient with solid fuel of the
  regression tests, which starts from an unconverged eigenvalue state, 245
  of 383 calls stop at
  ``maxNeutronIterations`` (50) during the power excursion of the first
  0.55 s, with ``neutroResidual`` from :math:`4 \times 10^{-6}` to
  :math:`7 \times 10^{-4}` against :math:`10^{-6}` requested; diffusion
  from the same kind of start stops in 239 of 345 calls, and both make about
  13,300 inner iterations. The first call of a run that stops at
  ``maxNeutronIterations`` with the residual above
  ``neutronIterationResidual`` prints a warning; the later ones show it
  only in their ``neutroResidual`` lines. Earlier
  versions kept the fission source of the start of each call during the
  inner iterations, so that the power depended on the number of time steps
  and of coupling iterations (in the slab, 1.014 instead of 2.010 times the
  initial power after 10 steps of 1 ms).
* ``implicitPredictor`` gives SP3 transients a wrong starting flux. Where the
  inner iterations converge, the result does not depend on it: a critical
  slab (1 group, fixed-value ends, steps of 1 ms) stays at its power as
  without the predictor (earlier versions: 1.73, 2.89, 3.85, -2.69 and
  -76.1 times the initial power in the first five steps). Where they stop at
  ``maxNeutronIterations`` it does: in a 2D_MSFR transient with solid fuel,
  10 steps of 1 ms in which every call stops at 50 iterations, the power
  reaches :math:`1.65 \times 10^8` W with the predictor and
  :math:`5.06 \times 10^7` W without (earlier versions:
  :math:`5.8 \times 10^9` W at the third step, then a stop). Do not use it
  with SP3.

**Boundary condition albedoSP3**

* By default (``faceConsistent false``) the condition is imposed at the cell
  centre instead of the face (boundary current multiplied by about
  :math:`1 + \gamma d/D`; keff error first order in the size of the boundary
  cells). The face value, the cell value extrapolated with the same
  gradient, is negative where :math:`\gamma d/D > 1` (coarse boundary
  cells). ``faceConsistent true`` imposes it at the face (error second
  order; :ref:`boundary conditions <userguide_neutronics_initialAndBC>`).
* A run started from a written time does not use the written face values:
  the condition recomputes them when the fields are read, before the solver
  sets ``Dalbedo`` and ``fluxStarAlbedo`` (1 m and 0 at that point). With
  the condition on both SP3 moments, each of which takes the face value of
  the other, the first iteration then starts from other face values than the
  uninterrupted run. In a slab of 30 cells (:math:`\gamma` 0.5), a converged
  eigenvalue run restarted from its written time has :math:`k_\mathrm{eff}`
  -42.7, -11.1 and -1.9 pcm from the uninterrupted run at the first three
  iterations (-36.5 pcm at the first with ``faceConsistent true``), at most
  1.1 pcm from the fourth on and 0.003 pcm after 20. Diffusion, and SP3 with
  the condition on the zeroth moment only, restart without a difference. A
  transient started from a written time uses the recomputed face values in
  the integral predictor and the first inner iteration of its first time
  step.

**Adjoint**

* ``powerDensity`` is overwritten with values computed from the importance.
* The ``solvers`` patterns of the tutorials and of the Python API
  (``adjoint_flux.*``, ``adjoint_prec.*``) match no adjoint field.

**Point kinetics**

* Liquid fuel: with ``pseudoTimeStepsList``, groups with 0 steps are not
  initialised when another group has steps.

**Mesh and mapping**

* After a restart the weights of the mappings are computed on the mesh
  written at the restart time, which the mesh deformation has moved. Delete
  ``<restartTime>/<region>/polyMesh`` (and the same directory in each
  ``processor<N>``) before the restart to compute them on the undeformed mesh.
* ``radExp`` removes the axial component of ``disp`` in the cells and on its
  ``fixedValue`` and ``zeroGradient`` patches. A patch that computes its value
  at each evaluation from a prescribed value or gradient
  (``uniformFixedValue``, ``fixedGradient``, ``mixed``) keeps the axial
  component of that value or gradient, which enters ``radExp`` in the cells
  next to it: in a slab with cells of 0.01 m, the end cells get 1.0 with
  ``uniformFixedValue`` at an axial displacement of 0.02 m and 0.005 with
  ``fixedGradient`` at an axial gradient of 0.02, instead of 0.
* Liquid fuel, all solvers: where ``rhoCool`` is not mapped (default
  :math:`10^{-15}` kg/m\ :sup:`3`) the precursor diffusion coefficient is
  :math:`\rho/10^{-15}` times too large (:math:`4 \times 10^{18}` for a salt
  of 4100 kg/m\ :sup:`3`).
* A mapping whose target field does not exist is skipped without a message.
* A region without an entry in the ``removeBaffles`` dictionary of
  ``controlDict`` gets a baffle-free copy of its mesh, written at every write
  time and used by nothing (the mesh handler reads the missing entry as
  ``true``; the neutronics and the mapping read it as ``false``).

**Parallel runs**

* *reactorState* and the adjusted discontinuity factors are written to
  ``<time>/uniform`` of the case folder, which ``decomposePar`` puts into the
  processor folders only when it decomposes several regions in one call
  (``-allRegions``). After ``decomposePar -region <region>``, a parallel run
  from that time (for example a restart from a serial run) starts without
  them and without a message, so that the spatial solvers take
  :math:`k_\mathrm{eff}` = 1, ``power`` 1 W and the ``discFactor`` of
  *nuclearData*. Copy ``<time>/uniform`` into each ``processor<N>/<time>``
  (as ``Godiva_SN/Allrun_parallel`` does).

**Inputs that no code reads, without a message**

``integralPredictor``, ``implicitPredictor``, ``aitkenAcceleration`` for
SN. ``initialPowerDensity``
is read only by the fluid region (``phaseProperties``). The other keywords
that no code reads (``model``, ``isExternalSource``,
``externalSourceModulationNameFromFMU``, ``externalReactivityNameFromFMU``,
``ROMAcceleration true``) give a warning at start-up.
