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
* Control rods move along the global z axis, entering from above with the
  follower below.
* Cross-section interpolation with several variables combines them in their
  own units, without normalisation.
* ``powerDensity`` is per unit fuel volume: the thermal-hydraulics and
  thermo-mechanics must use the same fuel fraction as *nuclearData*.

-------------------------------------------------------------------------------

Known defects of the present code
---------------------------------

**Power density and eigenvalue**

* Eigenvalue mode: the ``power`` written to *reactorState* is computed before
  the last normalisation (relative difference from the target
  :math:`3.4 \times 10^{-4}` after 20 steps of 2D_MSFR). It is consistent
  with the written ``powerDensity``, so a point-kinetics transient started
  from that time should keep it; an eigenvalue run restarted from that time
  takes it as its target, so reset ``power`` to the target before such a
  restart.

**Iterations and time step**

* Diffusion, SP3 and adjoint solve each group equation twice per sweep. In
  ``2D_externalSourceDiffusion`` the second solves took 52,544 of the 104,464
  linear-solver iterations (50 %); in eigenvalue cases they mostly take 0
  iterations (0 to 3 % of the total).
* ``integralPredictor`` rescales with the flux integral of the previous time
  step, which is wrong from the second call of a time step (coupling loops);
  in SP3 it also uses the diffusion flux relation.
* The spatial solvers print no warning when ``maxNeutronIterations`` is
  reached; check the ``neutroResidual`` lines. Point kinetics with solid fuel
  (no iterations) reports a residual of 0 to the coupling loop.
* SP3, SN, adjoint and point kinetics apply the power criterion of the time
  step from the first step, and diffusion does so in runs that do not start
  at t = 0: eigenvalue runs with ``adjustTimeStep true`` can get time steps
  many orders of magnitude too small. In coupling loops the
  criterion sees only the last sweep.

**SP3**

* Transients: the fission source is evaluated once per call, so the power
  depends on the number of time steps (zero-dimensional test with
  :math:`\Delta t = 10^{-3}` s: 1.27 instead of 2.01 times the initial power
  at 0.1 s). Use diffusion for transients.
* ``aitkenAcceleration`` is ignored (warning at the first time step).

**SN**

* Eigenvalue mode: at the first time step of a run the precursors and the
  delayed source are computed from the flux before its normalisation to
  ``power`` (in Godiva_SN, which starts from a uniform flux, the delayed
  source of that step is about :math:`10^{-17}` of its consistent value). The
  later steps and the converged :math:`k_\mathrm{eff}` are not affected.
* The face fluxes of the directions are not updated after mesh deformation.

**Boundary condition albedoSP3**

* The face values that the condition computes and writes have the albedo
  correction with the wrong sign; for the zeroth moment they are
  :math:`\phi^*_P + (\gamma d/D)(\phi^*_P - c\,\Phi_{2,b})`, while the
  gradient coefficients used in the matrix imply
  :math:`\phi^*_P - (\gamma d/D)(\phi^*_P - c\,\Phi_{2,b})`. The boundary
  values written are wrong for every solver, diffusion included. In SP3 the
  face values of each moment enter the condition of the other moment, so the
  solution changes.
* The second-moment condition uses a diffusion coefficient 9/7 times too
  large.
* The condition is imposed at the cell centre instead of the face (boundary
  current multiplied by about :math:`1 + \gamma d/D`).
* The default of ``diffCoeffName`` names no field: always give ``Dalbedo``.

**Cross-sections**

* ``isReadXS true``: the fields read are overwritten by the reference values
  and not interpolated.
* ``useGivenDiscFactors`` has no effect; adjusted discontinuity factors are
  not written, so the flux jumps at a restart.
* A law in ``xsVariables`` other than ``lin``, ``log``, ``sqrt`` is not
  reported and the run fails at the first solve (code reading).
* A ``followerName`` of *CRmove* that is not a cellZone gives only a warning,
  then invalid memory access (code reading).
* Cells in no zone of *nuclearData* keep cross-sections of 1 in SI units,
  without a message.

**Adjoint**

* ``powerDensity`` is overwritten with values computed from the importance.
* The ``solvers`` patterns of the tutorials and of the Python API
  (``adjoint_flux.*``, ``adjoint_prec.*``) match no adjoint field.

**Point kinetics**

* ``coolantFeedbackZones`` is ignored: the code reads ``coolFeedbackZones``.
  In a shortened 2D_FFTF test the coolant-density reactivity at 2 s is
  0.165 pcm with the zones ignored and 0.351 pcm with them applied.
* Called more than once per time step (coupling loop, FMU loop), the solver
  rescales the fields again at each call, so the rescaling compounds
  (shortened 2D_FFTF test: +0.51 % in 2 s).
* Liquid fuel: with ``pseudoTimeStepsList``, groups with 0 steps are not
  initialised when another group has steps.
* The GEM flow is computed as the sum of face flux times face area, which has
  the unit of a flow times an area.

**Mesh and mapping**

* After a restart the mesh deformation is applied twice (up to
  :math:`1.5 \times 10^{-5}` m in a 3D_SmallESFR test). Delete
  ``<restartTime>/<region>/polyMesh`` (and the same directory in each
  ``processor<N>``) before the restart.
* Liquid fuel, all solvers: where ``rhoCool`` is not mapped (default
  :math:`10^{-15}` kg/m\ :sup:`3`) the precursor diffusion coefficient is
  :math:`\rho/10^{-15}` times too large (:math:`4 \times 10^{18}` for a salt
  of 4100 kg/m\ :sup:`3`).
* A mapping whose target field does not exist is skipped without a message.
* A region without an entry in the ``removeBaffles`` dictionary of
  ``controlDict`` gets a baffle-free copy of its mesh, written at every write
  time and used by nothing (the mesh handler reads the missing entry as
  ``true``; the neutronics and the mapping read it as ``false``).

**Inputs that no code reads**

``pTarget`` (*reactorState*; use ``power``), ``coolantFeedbackZones`` and
``externalReactivityNameFromFMU`` (*nuclearData*), ``isExternalSource`` and
``externalSourceModulationNameFromFMU`` (*externalSource*),
``ROMAcceleration`` (*fvSolution*), ``model`` (*neutronicsProperties*, only
with the ``-legacy`` option, which does not work), the ``liquidFuel`` entry of
``controlDict`` (the keyword is read from *neutronicsProperties*), and
``integralPredictor``, ``implicitPredictor``, ``aitkenAcceleration`` for SN.
``initialPowerDensity`` is read only by the fluid region
(``phaseProperties``).
