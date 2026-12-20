.. _userguide_thermalhydraulics_changes:

Changes from earlier versions
=============================

This page lists what changes for a case prepared for an earlier version of the
single-phase thermal-hydraulics (the solvers ``onePhase`` and ``rhoPimpleFoam``
and the porous-medium models they use): the inputs that now stop the run or are
read differently, with what to write instead, and the corrections that move
results, with their size where it was measured on a tutorial. The other pages
of this guide describe the code of this version only. Where a correction is not
used by any tutorial, its size is given for the example of its description. The
last section does the same for the two-phase solver ``twoPhase`` and its models.

-------------------------------------------------------------------------------

Inputs that stop the run or are read differently
------------------------------------------------

* ``pRefValue`` in ``PIMPLE`` of *fvSolution*, onePhase
  (:ref:`onePhase <onePhase>`). Earlier versions read it as an integer, so
  that a non-integral value such as ``1e5`` or ``101325.0`` stopped the run
  with a read error. It is now read as a scalar, and ``pRefCell`` as a label.

* A drag dictionary without ``type`` and without any of ``localX``,
  ``localY``, ``localZ`` in ``dragModels`` (:ref:`FSDragFactor
  <FSDragFactor>`), for instance with a misspelt ``localz``. Earlier versions
  built no model and gave zero drag in the zones of the dictionary without a
  message. It now stops the run with an error that names the dictionary. Give
  ``type``, or the directional dictionaries with their correct names.

* Overlapping regimes in a ``oneParameter`` regime map (:ref:`oneParameter
  <oneParameter>`): the upper bound of a regime above the lower bound of the
  next. Earlier versions accepted them and gave decreasing thresholds and
  negative weights. They now stop the run, and so does a cell whose parameter
  falls in no regime. Give bounds that do not overlap; a gap between two
  regimes is an interpolation interval.

* Pipe junctions (``discontinuousCyclicAMI``) whose faces do not match one
  to one, T-junction patches (``connectedPatches`` or
  ``correctFluxAndAreas``) and pump patches (``pumpCoeffs``) with more than
  one face, ``correctFluxAndAreas`` in the mode ``faceCentered``, the jump
  entries of ``pressureJumpAMI`` (``pumpCoeffs``, ``pSource``,
  ``sourceTable``, ``lossCoeff``, ``pumpVelocityTable``) on the neighbour
  patch of a junction, and, in parallel, a processor boundary at a cell next
  to a ``correctFluxAndAreas`` patch. Earlier versions stopped with a
  floating point exception on non-matching faces, used the flux of each face
  as the flow rate of a pump and of the branches of a T-junction, lost
  0.09 % of the flow at a T-junction in ``faceCentered``, ignored the jump
  entries of the neighbour patch, and did not run junctions in parallel.
  These cases now stop at start-up with a message. Give the jump entries on
  the owner patch; ``1D_pipingNetwork`` now gives its loss coefficient of
  0.9 to the outlet patches only, which are the owners (same results).

* No ``contactPartitionModel`` for either fluid-structure pair, twoPhase.
  Both pairs then took ``complementary``, each 1 minus the other, and the
  run ended with a segmentation fault at the first outer iteration. It now
  stops with a message asking for a ``contactPartitionModel`` for at least
  one of the pairs.

* Pipe junctions (``discontinuousCyclicAMI``) in twoPhase. Earlier versions
  ran them with a flux through the junction that differed between its two
  sides and without the flux factor of ``conditionalCyclicAMI``; no tutorial
  uses them. A twoPhase region with such patches now stops at start-up.

* ``NusseltWallAndHfromFMU`` without ``HNameFromFMU``
  (:ref:`NusseltWallAndHfromFMU <NusseltWallAndHfromFMUFSHeatTransferCoefficient>`).
  Earlier versions stopped at the first evaluation with a lookup error on the
  default name ``HCoupled``. The missing key is now reported as such at
  start-up. Write ``HNameFromFMU``.

* ``oscillationLimiterFraction`` in ``PIMPLE`` of *fvSolution*. The entry is
  read by twoPhase only; onePhase has never read it, although earlier versions
  of its descriptor and six input files of onePhase tutorials set it. It is removed from
  those tutorials. For the weight of the velocity reconstruction of onePhase,
  write ``porousInterfaceSharpness`` (modes ``cellCenteredFaceReconstruction``
  and ``faceCentered``).

* ``onePhaseLegacy`` in ``regionSolvers``. The guide and some descriptors
  listed this solver, which was not compiled; selecting it stopped the run
  with an unknown solver type. It is removed. Use ``onePhase``.

* Power given to the thermal-hydraulics: now a power per unit cell volume
  everywhere (:ref:`userguide_thermalhydraulics_initialAndBC`). Earlier
  inputs stop the run with a message that says what to change:

  * the fields ``powerDensityStructure`` and ``powerDensityLiquid`` in the
    start time (per unit volume of the structure or fuel, and of the fluid):
    give ``cellPowerDensityStructure`` and ``cellPowerDensityLiquid``, the old
    values times the volume fraction to which they referred;
  * a mapping of *regionsDict* to ``powerDensityStructure`` or
    ``powerDensityLiquid`` of a fluid region: map ``cellPowerDensity`` and
    ``secondaryCellPowerDensity`` of the neutronics to
    ``cellPowerDensityStructure`` and ``cellPowerDensityLiquid`` (the
    neutronics writes them; ``powerDensity`` and ``secondaryPowerDensity``,
    per unit volume of material, stay for the regions that resolve the fuel,
    such as the thermo-mechanics);
  * ``powerDensity`` in the dictionaries of ``nuclearFuelPin``,
    ``lumpedNuclearStructure`` and ``nuclearSteadyStatePebble``: give
    ``cellPowerDensity``, for the pin the old value times the structure
    fraction and :math:`(r_{fo}^2 - r_{fi}^2)/r_{co}^2`, for the lumped model
    times the structure fraction, for the pebble model the same value;
  * ``initialPowerDensity`` of the fluid: give ``initialCellPowerDensity``,
    the old values times the fluid fraction of each zone;
  * ``initPowerDensity`` of ``nuclearFuelFMU`` (:ref:`nuclearFuelFMU
    <nuclearFuelFMU>`, built with ``--fmi``), per unit volume of fuel: give
    ``cellPowerDensity``, the old value times ``fuelFraction``. The model
    heats the structure with the power per unit cell volume (times
    ``fractionOfPowerFromNeutronics``), as before with ``fuelFraction``
    times the old power density, and sends to the FMUs the power density of
    the pins per unit volume of fuel, that heat divided by ``fuelFraction``.

  With point kinetics, the per-cell fields must be in the start time (a
  transient that starts from the results of a spatial solver has them), and
  a field listed in ``updatePowerFields`` of *nuclearData* that is also a
  target of the mappings stops the run. The tutorials are converted so that
  their inputs give the same heat as before.

* ``heatedPin`` (:ref:`heatedPin <heatedPin>`): ``meshSize`` below 2, with
  which earlier versions divided by zero, and radial temperatures
  ``Trad.heatedPin`` read at a restart with another number of nodes than
  ``meshSize``, which earlier versions read past the end of the node list,
  now stop the run with a message. Give at least 2 nodes, and restart with
  the number of nodes of the run that wrote the field. The message without
  ``rhoCp``, ``rho`` and ``Cp`` now names these keys (it named
  ``fuelRhoCp``, ``fuelRho`` and ``fuelCp``, which the model does not read).

* The power model ``nuclearFuelPinTest``. It was a copy of
  ``nuclearFuelPin`` (:ref:`nuclearFuelPin <nuclearFuelPin>`), kept so that
  the tutorial ``3D_SmallESFR`` had two nuclear power models in one structure.
  It is removed, and selecting it stops the run with an unknown type. Use
  ``nuclearFuelPin``: in ``3D_SmallESFR`` the temperatures, fluxes and keff
  after 200 s agree with those of ``nuclearFuelPinTest`` to within 1e-6
  relative. The fields of the zone are then named ``*.nuclearFuelPin``
  instead of ``*.nuclearFuelPinTest``.

* ``moveMeshOuterCorrectors`` in ``PIMPLE``, rhoPimpleFoam
  (:ref:`rhoPimpleFoam <rhoPimpleFoam>`). Earlier versions read the key
  ``moveMeshOuterCorrectors_`` (with a trailing underscore) instead. The key of
  OpenFOAM's rhoPimpleFoam is now read.

* ``FSILoop`` with ``onePhase`` as the fluid solver. Earlier versions accepted
  it, but onePhase computes no stress tensor, so the solid received a zero
  traction. ``FSILoop`` now accepts only ``rhoPimpleFoam`` as the fluid solver.
  It also accepts the solid solver ``legacyThermoMechanics``, which it
  rejected because of a misspelt name.

* ``removeBaffles`` with rhoPimpleFoam. Earlier versions looked up the mesh
  without baffles as a dynamic mesh and stopped the run. It now works as in
  onePhase.

* ``solveEnergy false`` with rhoPimpleFoam. The energy equation was still
  solved in the tightly coupled correction of the multi-region loops; it now
  follows the switch.

-------------------------------------------------------------------------------

Corrections that move results
-----------------------------

* Pressure level of closed incompressible domains, onePhase
  (:ref:`onePhase <onePhase>`). ``p_rgh`` is fixed to ``pRefValue`` at
  ``pRefCell`` and ``p`` = ``p_rgh`` + :math:`\rho g h`. Earlier versions did
  not shift ``p`` afterwards, so ``p`` at the reference cell was ``pRefValue``
  + :math:`\rho\, g\, h(\mathrm{pRefCell})`, for instance 9.8 kPa above
  ``pRefValue`` for water 1 m from the ``hRef`` level. ``p`` now equals
  ``pRefValue`` at ``pRefCell``, as in buoyantPimpleFoam. In the closed loops
  ``2D_MSFR`` and ``2D_cavityBoussinesq`` ``p`` and ``p_rgh`` move to the
  ``pRefValue`` level (by 0.16 of the largest :math:`|p|` in ``2D_MSFR`` and
  0.45 % in ``2D_cavityBoussinesq``), and velocity and temperature change by
  at most :math:`5 \times 10^{-6}` (relative). Properties that depend on the
  pressure change with it. With the corrections of this section other than
  ddtCorr together (the comparison of the tutorial runs does not separate
  them), ``1D_MSR_pointKinetics`` changes by about :math:`10^{-5}` in
  temperature and pressure and :math:`5 \times 10^{-5}` in the precursors,
  and ``1D_thermalMSR_pointKinetics`` by at most :math:`10^{-5}`.

* Closed compressible domains, onePhase. The uniform pressure shift that keeps
  the fluid mass :math:`\int \alpha \rho \, dV` at its initial value divided
  the mass defect by :math:`\int \psi \, dV`, without the fluid fraction, so it
  was too small by the mean fluid fraction (0.4 in a pin bundle), and the
  density saw the shift only at the next update of the thermophysical model
  (never with ``solveEnergy false``). It now divides by
  :math:`\int \alpha \psi \, dV` and adds the shift to the density update. No
  tutorial has a closed compressible domain.

* Face flux in the modes ``cellCentered`` and ``cellCenteredFaceReconstruction``,
  onePhase. Earlier versions built the face flux without the
  time-step-consistent correction (ddtCorr) of OpenFOAM's pressure-based
  solvers, so transient results in clear fluid depended on the time step. The
  correction is now applied where the face fluid fraction is above 0.99 (clear
  fluid), on interior, processor and cyclic faces, and not with the
  ``steadyState`` ddt scheme. It changes the transient results of clear-fluid
  cases with the cell-centred modes. Among the tutorials compared at the last
  time written by their tests, ``2D_MSFR`` changes: the velocity by 0.4 % on
  average (at most 0.22 m/s, in 241 of its 8595 cells), the temperature by
  0.2 K on average (at most 5.3 K), and :math:`k_\mathrm{eff}` by +1.8 pcm.
  Transient cases also change during the transient: in ``1D_pipingNetwork``
  the velocity at :math:`t` = 0.1 s changed by up to 0.025 m/s
  (:math:`|\mathbf{U}|` 0.55 m/s) before the junctions were excluded.

* Pressure work with the internal energy ``e``, onePhase. Earlier versions
  subtracted :math:`\alpha\,\partial p/\partial t`, the pressure work of the
  enthalpy form, whatever the energy variable. With ``e`` the term is now
  :math:`\nabla \cdot (\alpha \phi p) + (\partial \alpha/\partial t -
  \dot{m}_\mathrm{err}/\rho)\, p`, as in OpenFOAM's AnisothermalPhaseModel,
  and needs the scheme ``div(alphaPhi,p)``. Cases with ``h`` are unchanged; no
  tutorial uses ``e`` in a fluid region.

* ``alphaRhoMagU`` (:math:`\alpha \rho |\mathbf{U}|`, a possible regime-map
  parameter), onePhase. Earlier versions updated it only in the modes
  ``cellCenteredFaceReconstruction`` and ``faceCentered``, and with the
  :math:`|\mathbf{U}|` of the previous corrector; in the default mode
  ``cellCentered`` it kept its initial value. It is now updated in every mode.
  Only cases with a regime map on ``alphaRhoMagU`` change; no tutorial has
  one.

* Pressure of rhoPimpleFoam (:ref:`rhoPimpleFoam <rhoPimpleFoam>`). Earlier
  versions solved a second pressure field, so that the field written as ``p``
  was that of the thermophysical model, never updated, and the density was
  computed from the initial pressure. The solved pressure is now that of the
  thermophysical model. In ``2D_HronTurekFSI3`` (incompressible) the written
  ``p`` at 0.2 s was uniform 0 and is now the solved field (-4286 to 6970 Pa);
  velocity and stress tensor are unchanged. Compressible fluids now get the
  density of the current pressure.

* Residual of rhoPimpleFoam reported to the multi-region loops. Earlier
  versions reported 0, so a ``picardLoop`` saw the fluid as converged. It is
  now the largest initial residual of the pressure and energy solves of the
  call.

* NoKazimi friction factor (:ref:`NoKazimi <NoKazimiFSDragCoefficient>`).
  The laminar constant took the wire lead in cm in a formula written for m,
  so the laminar friction factor was 10 times too low (:math:`f\,Re` 9.64
  instead of 96.4 for D 7.6 mm, wire 1.6 mm, H 0.2 m). The turbulent
  multiplier lacked the exponent 0.885 and used 6.9 for 6.94 and
  :math:`H/(D + D_w)` for :math:`H/D`: the turbulent friction factor was
  9.7 % too high at :math:`Re = 10^4` for that geometry (0.04016 instead of
  0.03661). The pitch is now read from ``pinPitch``. No tutorial uses this
  model.

* BaxiDalleDonne friction factor
  (:ref:`BaxiDalleDonne <BaxiDalleDonneFSDragCoefficient>`). The laminar
  constant 80 of the 2008 review of Bubelis and Schikorr is the Fanning value;
  their 2016 revision, now followed, uses 320. The laminar friction factor was
  4 times too low (:math:`f\,Re` 24.1 instead of 96.4 for the geometry above)
  and the turbulent friction factor 9.7 % too high at :math:`Re = 10^4`. The
  pitch is now read from ``pinPitch``. No tutorial uses this model.

* ``minKdFS`` (:ref:`FSPair <FSPair>`). Earlier versions set the yy and zz
  components of the drag tensor to the limited xx component, so any
  anisotropic drag became isotropic with the xx value in every cell when
  ``minKdFS`` was above 0. Each diagonal component is now limited by itself.
  No tutorial sets ``minKdFS``.

* Directional drag with flow in the negative direction of a local axis
  (:ref:`FSPair <FSPair>`). The directional Reynolds number was computed from
  the signed velocity component and limited to 10, so reverse flow used
  :math:`Re = 10`: with the Rehme correlation in the FFTF geometry and
  :math:`|Re_z|` = 1000, :math:`f` = 6.55 instead of 0.100. The magnitude of
  the component is now used.

* Directional drag in a rotated local frame (:ref:`FSPair <FSPair>`). The
  off-diagonal terms of the drag tensor were kept and rotated again at every
  call: with the local X axis at 30 degrees in the x-y plane and a local drag
  diag(1, 10, 1), :math:`K_{d,xx}` was 3.25, 6.63, 8.31 and 9.16 after calls
  1 to 4 instead of 3.25 at every call. The drag is now rotated back to the
  local frame and reduced to its diagonal before the models and the
  relaxation. Cases without a local frame, or with local axes along the
  global ones, are unchanged.

* ``byRegime`` inside ``localX``, ``localY`` or ``localZ``
  (:ref:`byRegimeModel <byRegimeModel>`). The regime models used the
  isotropic Reynolds number instead of the directional one. They now use the
  Reynolds number of their axis. The weights of the regimes still come from
  the parameter of the regime map (for instance the isotropic ``Re``).

* Edges of the gaps of a ``oneParameter`` regime map
  (:ref:`oneParameter <oneParameter>`). A parameter equal to the lower edge of
  a gap fell in no interval, and one equal to the upper edge got twice the
  value of the upper regime. With the bounds laminar (0 1000) and turbulent
  (2300 2301) of the tutorials, Re = 1000 and Re = 2300 were affected. Every
  value now falls in one interval :math:`[t_0, t_1)`.

* ``fieldValueThreshold`` power-off criterion
  (:ref:`fieldValueThreshold <powerOffCriterionFieldValue>`). Earlier versions
  counted the delay from the first time the criterion was met without
  resetting it, gave the power back as soon as the criterion was no longer met,
  and restarted the delay on a restart. The power now stays off once off, the
  delay counts the time the criterion has been met without interruption, and
  the state is written in *<time>/uniform/powerOffCriterion.<dictionary name>*
  and read back on a restart. No tutorial uses this criterion.

* ``pressureTank`` boundary condition (:ref:`pressureTank
  <pressureTankFvPatchScalarField>`). The patch value was
  :math:`p_0 + \bar\rho\,|\mathbf{g}|\,(L - \overline{gh_f})`, with terms of
  different units (m and m\ :sup:`2`/s\ :sup:`2`); it is now
  :math:`p_0 + \bar\rho\,(|\mathbf{g}|\,L - \overline{gh_f})`, the value of
  ``p_rgh`` below a free surface at the height ``level`` above the patch. The
  values agree only where ``ghf`` is zero on the patch. A restart now reads
  the tank mass back (``totalMass``); earlier versions restarted from a zero
  mass. No tutorial uses this condition.

* Power-off criteria with ``fixedPower`` (:ref:`fixedPower <fixedPower>`).
  When the criterion was met, the log printed "Power off" but the power
  stayed on: ``fixedPower`` heats with its own power density, and only the
  power density of the neutronics was set to zero. The power now goes off.
  The tutorial ``1D_boiling`` (``timeThreshold``) changes after the trip; in
  a regression case the maximum temperature 2 s after the trip is 706 K
  instead of 1057 K.

* Power-off criteria with ``heatedPin`` (:ref:`heatedPin <heatedPin>`). As
  with ``fixedPower`` above, the criterion set the power density of the
  neutronics to zero, while ``heatedPin`` heats with its own power density,
  so that the heaters stayed on. The power now goes off. The tutorial
  ``2D_KNS37-L22`` has a trip at 12.475 s (``timeThreshold``): its heaters now
  go off then, instead of staying on to the end time of 18 s. The boiling
  ends (mean vapour fraction below 0.002 from 15 s), the mean structure
  temperature falls from 830 K at 12.5 s to 676 K at 18 s, and the run
  reaches its end time; with the heaters on it stopped at 16.3 s.

* Heat from the power of the neutronics
  (:ref:`userguide_thermalhydraulics_formulation`). The neutronics gave its
  power per unit volume of fuel (divided by ``fuelFraction``), and each power
  model multiplied it back by a fraction of its own (``nuclearFuelPin`` the
  structure fraction times :math:`(r_{fo}^2 - r_{fi}^2)/r_{co}^2`,
  ``lumpedNuclearStructure`` the structure fraction, the fluid its volume
  fraction). Where the two fractions differed, the heat was not the power of
  the neutronics, and no message said so. With the power per unit cell
  volume, whose volume integral the mapping keeps, the heat is the power of
  the neutronics. In the tutorials the heat was 0.36 times the neutronic power
  in ``2D_onePhaseAndPointKineticsCoupling`` and in ``2D_fullCoupling`` (of
  the power in the half of its neutronics mesh that the fluid mesh covers),
  0.39 in ``2D_onePhaseAndSubcriticalPointKineticsCoupling``, 1.12 in
  ``3D_SmallESFR`` and in the ``3D_Small_PLOF`` cases of the ESFR workshop,
  and 1.04 in ``3D_NTPfuelAssembly`` and ``3D_KIWI-B-4E`` (from their
  inputs). Their temperatures, feedbacks and powers change accordingly. The
  pins now heat their fuel with the power per unit cell volume over their own
  fuel fraction, so that a pin geometry that does not hold the fuel volume of
  the neutronics changes the fuel power density, not the heat. In
  ``3D_NTPfuelAssembly`` the function object of the heat to the fluid also
  multiplied it by fuelFraction/volumeFraction, which hid the 3.7 % excess;
  the factor is removed. ``lumpedNuclearStructure`` now prints the power it
  gives (``Total power in lumpedNuclearStructure``), and the total printed by
  ``nuclearFuelPin`` includes ``fractionOfPowerFromNeutronics``.

* ``fractionOfPowerFromNeutronics`` in ``nuclearSteadyStatePebble``
  (:ref:`nuclearSteadyStatePebble <nuclearSteadyStatePebble>`). It was read
  and not used; it now multiplies the power, as in the other power models.
  No tutorial sets it.

* Heat capacity of the cladding in ``nuclearFuelPin``
  (:ref:`nuclearFuelPin <nuclearFuelPin>`). The areas of the cladding rings,
  which weight the heat capacity of the cladding nodes, were computed with
  the radii of the fuel nodes for the inner nodes and with half the fuel
  spacing for the first node. For the geometries of the tutorials the
  cladding had 46 to 71 % of its heat capacity and the pin 86 to 93 %. The
  rings now sum to the cross-sections of the fuel and of the cladding.
  Steady states do not change; transients do. In a regression case built on
  the driveline transient of ``2D_onePhaseAndPointKineticsCoupling``, the
  reactivity at 114.3 s goes from 12.76 to 12.72 pcm and the power changes by
  1.4e-4 of its value.

* ``mappedDarcyVelocity`` with ``isPorousRegion true``
  (:ref:`mappedDarcyVelocity <mappedDarcyVelocityFvPatchVectorField>`). The
  sampled velocity was divided by the porosity of the sampled side instead of
  the porosity of this side, so the Darcy flux was not kept across the
  interface (with porosities 1 and 0.5 it was halved). No tutorial uses this
  setting.

* ``pMin`` in ``PIMPLE``, onePhase. Where the pressure limit acted, the
  density was updated with the unlimited pressure change; it now follows the
  limited pressure. Cases where ``pMin`` does not act are unchanged.

* Pipe junctions (``discontinuousCyclicAMI`` patches), onePhase
  (:ref:`numerics <userguide_thermalhydraulics_discretizationSolution>`).
  Each side built the flux through the shared faces from its own cells, so
  that where the drag or the fluid fraction changes across a junction the
  flow leaving one pipe differed from the flow entering the next one. Between
  two pipes of hydraulic diameters 0.1 and 0.01 m and fluid fractions 0.8 and
  0.4, 10 % of the flow was lost at the junction (7.98 to 7.18 kg/s). The two
  sides now share one coefficient and one predicted flux, and the flow is
  kept across the junction. In the tutorial ``1D_pipingNetwork`` the outflow
  exceeded the inflow (783.8 kg/s) by 0.46 kg/s, and the outlet temperature
  changes from 309.1201 to 309.1189 K. The pressure matrix is now symmetric
  (the faces of the two patches match one to one), and the tutorial solves
  ``p_rgh`` with ``PCG``: with ``PBiCGStab`` the first pressure solve of the
  tutorial does not converge, before and after this change, and after it
  the run then stops with a floating point exception. At the duplicated
  faces of a T-junction the interpolation weights are now computed from the
  cell geometry corrected by ``correctFluxAndAreas`` (0.500 at the pipe8 to
  pipe10 junction); serial runs and restarts used the geometry before the
  correction (0.526), so that a parallel run changed after a restart. The
  outlet temperature of the tutorial goes from 309.1201 to 309.1189 K with
  both changes, the same in serial and on 2 processors.

* ``pressureJumpAMI`` and restarts
  (:ref:`pressureJumpAMI <pressureJumpAMIFvPatchScalarField>`). The entries
  ``pumpVelocityTable``, ``nominalVelocity``, ``sourceTable`` and
  ``underRelaxation`` were not written to the time folders, so that a
  restart ran the pump at its nominal speed, without the source table and
  without relaxation. They are now written. For a pump between two pipes
  running at half speed, the flow went back after a restart from 4.22 kg/s to
  the full-speed 8.88 kg/s.

* Pipe junctions in parallel. A case with ``discontinuousCyclicAMI``
  junctions stopped at its first time step on several processors
  ("Outstanding recv request(s)"); once past that, ``conditionalCyclicAMI``
  read the values of the other side of a junction on its own processor, and
  ``pressureJumpAMI`` the flux of a face that a processor may not hold. The
  junction conditions now take the values of the other side through the AMI
  interpolation. ``1D_pipingNetwork`` on 2 processors (scotch) and on 2 and
  4 processors with the two sides of every junction on different processors
  (manual decompositions) gives the flows of the serial run to 3e-6 and the
  outlet temperature to 1e-8. The
  utilities (``decomposePar``, ``reconstructPar``) need the libraries of the
  junction patches, ``libs (Patches FvPatchFields);`` in *controlDict*, as
  the tutorial now has; without them they read the junction patches as
  generic patches and stop for a missing ``value``.

* ``nuclearFuelFMU`` (:ref:`nuclearFuelFMU <nuclearFuelFMU>`, built with
  ``--fmi``). Corrections:

  * a single sampling line, or sampling lines with equal x or y positions,
    stopped the construction with a floating point exception (division by
    zero in the recommended epsilon of the Gaussian interpolation);
  * with ``rhoCpdTdtNameFromFMU`` and without ``heatFluxNameFromFMU`` the
    run went to an error branch chosen from the empty heat-flux list, whose
    message indexed the empty list of its names;
  * in parallel, the sampling points were looked up on every processor and
    the cell index -1 of the processors without the point was used, and the
    power totals and the correction factor were sums over each processor.
    The totals are now summed over the processors, and each sampling point
    is taken once, from a cell of the zone that holds it (on a face, an edge
    or a vertex between cells, the cell that holds the point moved by 1e-9
    of the size of the mesh towards +x, +y and +z), so that serial and
    parallel runs send the same values; a point in no cell of the zone stops
    the run (a point outside the zone sent 0 K and a zero heat-transfer
    coefficient). The cells are found once, and again when the mesh
    changes, instead of at every call; the kriging weights of the cells,
    computed once, are also computed again when the mesh changes; The average temperatures printed for a zone
    divided an integral over the whole mesh by the zone volume on one
    processor; they are now averages over the zone;
  * zones with different interpolation methods in one model read past the
    end of the parameter lists of the Gaussian and kriging interpolation,
    which held the zones of each method only; an unknown kriging ``type``
    now stops the run, and so does a Gaussian ``epsilon`` that is negative,
    that is 0 for z with more than one axial location, or that does not
    separate two sampling lines (singular matrices);
  * the polyharmonic spline with sampling points in one plane (a single pin,
    or pins on one line in x-y) solved a singular system without a message:
    in the test case, three pins in a row gave -51 kW from the heat flux
    for a zone of 150 kW. It now stops the run;
  * with the Gaussian and kriging interpolation and both inputs, the stored
    power was not interpolated (it was taken as zero);
  * the surface temperature was never limited to the range 0 to 10000 K
    (the test was always true);
  * at a restart, the temperature fields read from the start time were
    overwritten with ``initTstruct``, and the relaxation of the values sent
    started from ``initTstruct`` instead of the values in
    ``uniform/fmiState``;
  * the relaxation factors were applied at every outer iteration, so that
    with three outer iterations a factor of 0.5 moved the values sent 0.875
    of the way to the new ones at each exchange with the FMUs; they now act
    once per exchange;
  * the state of the exchanges (``uniform/fmiState``) was written under
    ``<time>/uniform``, which ``decomposePar -region`` does not carry, so that
    a restart on another number of processors started the relaxation and
    the values received again from their initial values, without a message.
    It is now written under ``<time>/fluidRegion/uniform``; the old location
    is read when the new one is absent, and a restart without either prints
    a warning;
  * a model with neither ``heatFluxNameFromFMU`` nor ``rhoCpdTdtNameFromFMU``
    ran with no heat to the fluid; a single axial location aborted at the
    end of the first time step with a message of the interpolation table;
    two sampling lines at one position gave a singular matrix with every
    method (with kriging the heat flux was then set to 0 by a limit on the
    interpolated values, with the polyharmonic spline the run stopped with
    a floating point exception). The three now stop the run at
    construction, and an interpolated value that is not finite or above
    1e20, which was set to 0, stops it;
  * the lists sent to the FMUs had 6 decimals in fixed notation, so that
    values below 1e-6 were sent as 0; they have 17 significant digits;
  * the ``powerOffCriterionModel`` of a zone was ignored; the power of the
    zone is now set to zero when it is met, and the profile sent is then
    uniform;
  * the power density sent to the FMUs did not include
    ``fractionOfPowerFromNeutronics``, which the heat of the model includes.

  The surface temperature limited to 10 or 10000 K is reported by one
  warning per zone instead of one per cell, and a missing ``fuelFraction``
  by a warning. The case ``fmuCases/nuclearFuelFMU`` checks all of these
  corrections except the limits of the surface temperature, the averages
  printed and, other than through the profiles sent, the 17 digits.

* ``nuclearFuelPin`` (:ref:`nuclearFuelPin <nuclearFuelPin>`).
  ``fuelMeshSize`` and ``cladMeshSize`` are numbers of radial nodes; below 2
  earlier versions divided by zero (1 node) or used wrong indices, and they
  now stop the run with a message, as do radial temperatures read at a
  restart with another number of nodes (which ran on uninitialized values or
  stopped with a floating-point exception). In the first time step of a
  fresh start the first cell of each processor was integrated twice: the
  old-time temperatures were created at the call for the first cell and
  stored again at the call for the second, after the first had been
  updated. With 6 outer iterations the first node of that cell was 0.12 %
  hotter than in the others (regression case
  ``thermalHydraulics/powerModelChecks``), and the result depended on the
  decomposition. The old-time temperatures are now created at the
  construction of the model. The same holds for ``heatedPin``
  (:ref:`heatedPin <heatedPin>`), 0.11 %. The dictionary entry ``Tcavav``
  set at construction started from 1e69 instead of 0. Without ``gapH`` and
  ``gapHPowerDensity`` the gap conductance was 0 without a message, so that
  the gap conducted no heat; the run now stops with a message.

* ``lumpedNuclearStructure`` (:ref:`lumpedNuclearStructure
  <lumpedNuclearStructure>`). The sizes of ``heatConductances`` (nodesNumber
  + 1 values), ``rhoCp``, ``volumeFractions`` and ``powerFractions``
  (nodesNumber values) and the node indices ``nodeFuel``, ``nodeClad`` and,
  when ``kappaMatrix`` is not 0, ``nodeMatrix`` (below nodesNumber) were not
  checked, so that a wrong input read past the end of the lists without a
  message; a structure volume fraction of 0 in a cell of the zone divided by
  zero; node temperatures read at a restart with another number of nodes
  ran on uninitialized values. All now stop the run with a message; lists
  with more values than needed, which earlier versions ignored, stop it
  too. ``3D_KIWI-B-4E`` and ``3D_NTPfuelAssembly`` gave
  ``nodeClad 1`` with one node, so that the cladding temperature given to the
  neutronics was read past the end of the list; they now give ``nodeClad 0``.
  In both the cladding temperature is not used (``3D_KIWI-B-4E``: its
  feedback coefficient is 0; ``3D_NTPfuelAssembly``: it is mapped but not
  used), so that their results do not depend on it. At a fresh start the surface temperature of the
  structure was 0 K for the first solve of the fluid; it is now the
  temperature of the last node, also when a value of 0 K or below is read
  at a restart (written by earlier versions in a stage without the energy
  equation, as the first stage of ``3D_KIWI-B-4E``: the wall temperature of
  the first fluid solve is taken from it). In the first time step of a fresh
  start the
  first cell of each processor was integrated twice, as in
  ``nuclearFuelPin`` (above): with 6 outer iterations its first node was
  1.8 K (0.27 %) hotter than in the other cells. In ``3D_gFHR``, whose stage
  ``steadyStateLPS`` starts from initial values, the first solve cooled the
  gas to 761 K, below the inlet temperature of 823 K, and now starts it at
  833 K; at 50 s, where that stage is not yet steady, the fluid temperature
  differs by 0.03 % on average and 0.2 % at the maximum. In
  ``3D_KIWI-B-4E``, whose first stage runs without the energy equation and
  wrote the surface temperature as 0 K for the second, the surface
  temperature at the start and the correction of the first time step move
  keff from 1.0963331 to 1.096333 and the outlet temperature from 1716.332
  to 1716.259 K.

* ``nuclearSteadyStatePebble`` (:ref:`nuclearSteadyStatePebble
  <nuclearSteadyStatePebble>`) at a restart. The constructor replaced the
  pebble surface temperature read from the start time with
  ``pebbleSurfaceTemperatureGuess``, so that the pebble temperatures given to
  the neutronics at the first time step after a restart were computed from
  the guess; the temperature read is now kept. The dictionary entries
  ``Tfmaxmax`` and ``Tfmaxmin`` held the extremes of the average fuel
  temperature instead of those of the maximum fuel temperature (the values
  printed in the log were right). ``nTRISO`` below 1, and a cell of the zone
  without heat transfer to the fluid, which divided by zero, now stop the run
  with a message. The model also copied 14 of its fields into its dictionary
  at every time step without using them; the copies are removed. The pebble
  stage of ``3D_gFHR`` gives the same fields as before. At a restart the
  other pebble temperatures, the effective conductivity, the densities and
  the heat flux read from the start time are kept as well; earlier versions
  recomputed them from ``pebbleSurfaceTemperatureGuess``, which with
  temperature-dependent conductivities moved the average fuel temperature
  of the first step after a restart (6 K with one outer iteration in
  ``thermalHydraulics/powerModelChecks``).

* ``fixedTemperature`` with ``temperatureTimeProfile`` (:ref:`fixedTemperature
  <fixedTemperature>`). The model scales the surface temperature at each
  time step by the ratio of the profile at t and t - dt; earlier versions
  applied this ratio once more at the construction of the model: to the
  temperature read at a restart (a restart at 5 s of a ramp from 600 to
  700 K in 10 s, with steps of 1 s, ended at 710.94 K instead of 700 K), and
  at a fresh start when the profile has a value before the start time (with
  500 K at -1 s, 732 K at 1 s instead of 610 K). A profile that reaches 0
  (or below) now stops the run with a message; the temperature would
  otherwise stay at 0 K. Checked by the verification case
  ``thermalHydraulics/fixedTemperatureRestart`` and, for the stop, by the
  regression case ``thermalHydraulics/negativeInputs``.

* First time step of ``fixedPower`` (:ref:`fixedPower <fixedPower>`). The
  old-time temperature was created at the first update of the model, in the
  first time step, and the ``correctBoundaryConditions`` of that update
  stored the updated temperature as the old one. With more than one outer
  iteration the later iterations of the step integrated from the updated
  temperature, so that the first time step, of a fresh start or after a
  restart, was applied twice. The old-time temperature is now created at
  the construction of the model. In the verification case
  ``thermalHydraulics/structureHeatUp`` (heat-up at 100 K/s without heat
  transfer, three outer iterations) the structure was 10 K too hot from the
  first step on. Results change in every case with ``fixedPower`` and
  ``nOuterCorrectors`` above 1. In the regression cases on ``1D_HX`` the
  maximum structure temperature at 1 s is 692.56 K instead of 692.78 K, and
  the power-off of ``hxPowerOffRestart`` comes one time step later
  (0.339 s instead of 0.329 s); in the PSBT cases the vapour fraction at
  0.6 s changes by up to :math:`5 \times 10^{-5}` relative. In
  ``1D_CHF/imposedPower`` the temperatures agree with those of earlier
  versions to the six printed digits up to 30 s, and the critical heat flux
  is then reached in the power step of :math:`2.0 \times 10^9`
  W/m\ :sup:`3` (31 to 40 s) instead of :math:`2.2 \times 10^9`
  W/m\ :sup:`3` (51 to 60 s): the onset of the critical heat flux in this
  case depends on differences below that precision. Its wall temperature
  at the top at 90 s is 1978.77 K instead of 2022.19 K, and 870.18 K
  instead of 867.79 K at 180 s. ``1D_PSBT_SC/PhaseII_Ex2_04_6770`` gives a
  vapour fraction of 0.309678 at the end of the channel again (0.309679
  with the interfacial-heat rule below alone). In the validation case
  ``PSBT_testSeries1`` the other runs change by less than
  :math:`2 \times 10^{-4}`, and run 1.2422 ends in another steady state: its
  outlet cell, the first to boil, keeps an evaporation rate of about
  4100 kg/(m\ :sup:`3` s), 36 times that of the cell upstream, with
  subcooled liquid (585.7 K against 611 K upstream), and its void fraction at
  1.4 m is 0.215 instead of 0.228. This is the onset of boiling in the first
  boiling cell listed in :ref:`userguide_thermalhydraulics_limitations`;
  the mean error of the series is -0.040 (standard deviation 0.060) instead
  of -0.039 (0.062).

-------------------------------------------------------------------------------

Other changes
-------------

* ``conditionalCyclicAMI`` boundary condition: its ``autoMap`` and ``rmap``
  called themselves, so any mapping of the patch field through them (mesh
  changes, ``mapFields``) recursed without end. They now map as
  ``discontinuousCyclicAMI`` and also map the per-face fields
  ``scalingFactors``, ``sigma`` and ``fluxCorrectionFactors``, which were
  copied unmapped.

* ``conditionalCyclicAMI``: its copy constructors did not copy
  ``correctFluxAndAreas``, so that copies of the patch field had an undefined
  value of it.

* ``NusseltThermalBaffle1D`` (:ref:`NusseltThermalBaffle1D
  <NusseltThermalBaffle1DFvPatchScalarField>`) is compiled, in the library
  ``libPorousMediaModels``. Earlier versions did not compile it, although an
  FMU tutorial selects it.

* The structure type ``byZone`` is removed; it was not compiled. A ``type``
  entry in ``structureProperties`` is not read.

* The power-off criteria report the power-off once in the log instead of at
  every call.

* Engel friction factor (:ref:`Engel <EngelFSDragCoefficient>`). The code is
  unchanged: its constants 99/Re and 0.48/Re\ :sup:`0.25` are the authors'
  corrected values (corrigenda of 1980 and 1982). The descriptor and the class
  header cited the uncorrected 110/Re and 0.55/Re\ :sup:`0.25` and are
  corrected.

-------------------------------------------------------------------------------

twoPhase and the two-phase models
---------------------------------

Changes for cases of the two-phase solver :ref:`twoPhase <twoPhase>` and of
the models of its *phaseProperties*. Each entry names the two-phase tutorials
that use the corrected code; the size of the change in them has not been
measured yet.

* Momentum transfer by phase change, twoPhase. Earlier versions left the
  momentum of the mass that changes phase with the fluid that loses it. With
  :math:`\dot{m} > 0` from fluid 1 to fluid 2 the momentum equations were
  :math:`\alpha_1 \rho_1\, D\mathbf{U}_1/Dt - \dot{m}\,\mathbf{U}_1 =
  \mathbf{F}_1` and :math:`\alpha_2 \rho_2\, D\mathbf{U}_2/Dt +
  \dot{m}\,\mathbf{U}_2 = \mathbf{F}_2`: the momentum of the mixture was
  conserved, but fluid 1 kept the momentum :math:`\dot{m}\,\mathbf{U}_1` that
  fluid 2 should receive. They are now :math:`\alpha_1 \rho_1\,
  D\mathbf{U}_1/Dt = \mathbf{F}_1` and :math:`\alpha_2 \rho_2\,
  D\mathbf{U}_2/Dt = \mathbf{F}_2 + \dot{m}\,(\mathbf{U}_1 - \mathbf{U}_2)`,
  and the symmetric form for :math:`\dot{m} < 0`, as in OpenFOAM's
  reactingTwoPhaseEulerFoam. The change grows with the slip between the
  fluids. Tutorials: all those with a phase-change model, that is every
  two-phase tutorial but ``2D_voidMotionNoPhaseChange``.

* Residual phase fraction in the modes ``cellCentered`` and
  ``cellCenteredFaceReconstruction``, twoPhase. The momentum diagonal of
  each fluid includes :math:`\max(\alpha_r - \alpha_k, 0)\,\rho_k/\Delta t`
  (:math:`\alpha_r` = ``residualAlpha``), but ``HbyA`` lacked the matching
  source with the old velocity, so that the velocity of a fluid with
  :math:`\alpha_k < \alpha_r` was pulled towards zero; with
  ``partialEliminationMode`` ``none`` or ``explicit`` its pressure-gradient
  coefficient was also :math:`\alpha_k/A_k`, which vanishes with the fluid.
  The source is now added in all three ``partialEliminationMode`` and, with
  ``none`` and ``explicit``, the coefficient is :math:`\max(\alpha_k,
  \alpha_r)/A_k`, as in OpenFOAM's reactingTwoPhaseEulerFoam. Only cells
  where a fluid is below ``residualAlpha`` change. No tutorial uses these
  modes.

* Relaxation of the momentum matrices, twoPhase. Earlier versions did not
  relax them, so that the equation relaxation factor of ``U.<fluid>`` had no
  effect. It is now applied when it is below 1. A factor of 1 leaves the
  matrices as before: OpenFOAM's matrix relaxation with factor 1 is not
  neutral (it makes the matrix diagonally dominant and moves boundary
  coefficients), and the two-phase tutorials, which set ``".*" 1``, did not
  converge with it together with the momentum transfer of phase change.

* Closed domains (no fixed-value boundary of ``p_rgh``), twoPhase. Earlier
  versions fixed ``p_rgh`` at ``pRefCell`` to ``pRefValue`` at every
  corrector and corrected nothing after the solution: with incompressible
  fluids ``p`` at the reference cell was ``pRefValue`` + :math:`\rho_m\, g\,
  h(\mathrm{pRefCell})`; with compressible fluids the reference acted as a
  mass source and the fluid mass was not kept. As in onePhase, ``p`` is now
  shifted to ``pRefValue`` at ``pRefCell`` for incompressible fluids; for
  compressible fluids the reference holds the current ``p_rgh``, so that it
  adds no mass, and no uniform mass correction is applied (in a closed
  column with an incompressible liquid and a perfect-gas vapour the fluid
  mass now falls by 1.3e-3 in 2 s, against 2.6e-3 before; see the
  limitations). The fluids count as compressible when
  :math:`\int (\alpha_1 \psi_1 + \alpha_2 \psi_2)\, dV / V` is at least
  10\ :sup:`-8` s\ :sup:`2`/m\ :sup:`2`. No tutorial has a closed domain.

* Pressure work with the internal energy ``e``, twoPhase. Earlier versions
  subtracted :math:`\alpha_k\,\partial p/\partial t`, the pressure work of
  the enthalpy form, whatever the energy variable. With ``e`` the term is now
  :math:`\nabla \cdot (\alpha_k \phi_k p) + (\partial \alpha_k/\partial t -
  \dot{m}_{\mathrm{err},k}/\rho_k)\, p`, as in onePhase and OpenFOAM's
  AnisothermalPhaseModel, and needs the scheme ``div(alphaPhi,p)``;
  ``maxDpdt`` limits only the enthalpy form. Cases with ``h`` are unchanged;
  no tutorial uses ``e``.

* ``partialEliminationMode implicitWithDmdt`` in ``PIMPLE``, twoPhase.
  Earlier versions accepted it, but its implementation was never finished:
  the momentum equations then had the implicit fluid-fluid drag of each
  fluid without the explicit term of the other, so that each fluid was
  dragged towards rest by :math:`K_d`. It now stops the run with an error
  that lists the valid modes. Use ``implicit``. No tutorial uses it.

* ``marginToPhaseChange`` in parallel runs, twoPhase. With ``maxCoTwoPhase``
  and only one fluid present, earlier versions made the temperature test of
  ``marginToPhaseChange`` on each processor, so that the processors could
  propose different time steps when the temperature was near the
  interfacial one on some of them only. The test is now made over the whole
  domain. Serial runs are unchanged; no two-phase tutorial runs in parallel.

* Courant number of the relative velocity, twoPhase. Earlier versions
  divided :math:`|\phi_1 - \phi_2|`, already a flux of the interstitial
  velocities, by the fluid fraction, so that in porous zones this Courant
  number was too large by the inverse of the fluid fraction (2 at a fluid
  fraction of 0.5). It is no longer divided, as in OpenFOAM's
  reactingTwoPhaseEulerFoam. Where it is the largest Courant number, the
  time step proposed with ``adjustTimeStep`` and the number of MULES
  sub-cycles with ``adjustSubCycles`` change in porous zones. Tutorials: all
  the two-phase tutorials adjust the time step and all but
  ``3D_heatedTubeCoupledWater`` (no structure) have porous zones.

* Interfacial heat transfer of fluid 2 (``heatTransferModels/"<pair>"``,
  :ref:`FFPair <FFPair>`). Earlier versions built the coefficient of fluid 2
  only when the sub-dictionary of fluid 1 existed: a fluid-2 entry alone was
  ignored, and a fluid-1 entry alone stopped the run looking for the
  fluid-2 entry. Each coefficient is now built from its own entry; a fluid
  without one has a zero coefficient. Every tutorial that gives the entries
  gives both, so that none changes.

* Relaxation of the fluid-fluid drag without a drag model
  (:ref:`FFPair <FFPair>`). The drag coefficient ``Kd.<fluid1>.<fluid2>`` is
  limited from below by ``minKdFF`` also without a drag model and is then
  relaxed, but earlier versions stored its previous iteration only with a
  drag model, so that a field relaxation factor for it without a drag model
  stopped the run. The previous iteration is now always stored. All the
  two-phase tutorials have a drag model, so that none changes.

* Nucleate boiling with the liquid hotter than the wall
  (:ref:`multiRegimeBoilingTRACECHF <multiRegimeBoilingTRACECHFFSHeatTransferCoefficient>`,
  :ref:`multiRegimeBoilingTRACE <multiRegimeBoilingTRACEFSHeatTransferCoefficient>`,
  :ref:`multiRegimeBoiling <multiRegimeBoilingFSHeatTransferCoefficient>`).
  Above the onset of boiling the nucleate-boiling flux superposes the
  forced-convection flux :math:`q_{FC}`, negative where the liquid is hotter
  than the wall, and the pool-boiling flux. Earlier versions took the cube
  root (``multiRegimeBoiling``: the power :math:`1/e`, and the power
  :math:`e` of each flux) with ``pow``, which gives NaN for a negative sum
  (and for a negative flux with a non-integer :math:`e`). The powers now
  keep the sign of their base, so that a negative :math:`q_{FC}` lowers the
  nucleate-boiling flux. Where the bases are not negative the values are
  unchanged to the last digit; the tutorials that use these models
  (``1D_CHF``, the four ``1D_PSBT_SC`` cases, ``3D_heatedTubeCoupledWater``)
  run to their end, so that they do not reach the NaN and do not change.

* Face fluxes in the modes ``cellCentered`` and
  ``cellCenteredFaceReconstruction``, twoPhase. Earlier versions built the
  flux of each fluid without the time-step-consistent correction (ddtCorr),
  so that transient results in clear fluid depended on the time step. As in
  onePhase and OpenFOAM's Euler multiphase solvers, the correction
  :math:`\alpha_k^o \rho_k^o (\phi_k^o - \mathbf{U}_k^o \cdot
  \mathbf{S}_f)/\Delta t`, divided by the momentum diagonal, is now added to
  the flux of each fluid where its face phase fraction is at least 0.99
  (clear fluid where that fluid is nearly alone), on interior, processor and
  cyclic faces, and not with the ``steadyState`` ddt scheme. With
  ``partialEliminationMode implicit`` it is divided through the inverse of
  the partial elimination, as the other terms of the flux. No tutorial uses
  these modes.

* Interfacial drag ``SchillerNaumann``. Earlier versions had no factor of the
  dispersed-phase fraction, so that the drag was larger than the usual form
  for dispersed spheres by the inverse of the normalised dispersed fraction
  (10 times at 10 % void). It is now
  :math:`\frac{3}{4} C_D \max(a_d, \alpha_r)\, \rho_c |\mathbf{U}_r|/d`
  times the fluid fraction, with :math:`a_d` the normalised dispersed
  fraction and :math:`\alpha_r` the larger ``residualAlpha`` of the two
  fluids. Tutorials: ``1D_boiling``, ``1D_HX/twoPhase``,
  ``2D_voidMotionNoPhaseChange``.

* ``enthalpyStabilizationMode cutoff``: the lower limit of the energy of
  both fluids, 100 J/kg in every cell, is now the entry ``enthalpyCutoff`` of
  ``PIMPLE`` (default 100 J/kg, so that results do not change), so that
  fluids colder than the reference temperature of a sensible energy can be
  computed.

* Inverted annular film boiling ``CachardLiquid`` and ``CachardVapour``: new
  required entry ``pinDiameter`` (rod bundle), or ``geometry tube``. Earlier versions computed the vapour-film thickness
  with the local pressure in Pa in place of the rod pitch, a rod diameter
  fixed at 0.01 m and the vapour diameter in place of the hydraulic
  diameter, so that the film was of the order of 10\ :sup:`5` m thick:
  after the critical heat flux the vapour coefficient was below
  10\ :sup:`-6` W/(m\ :sup:`2` K) and that of the liquid was the radiation
  term alone (69 W/(m\ :sup:`2` K) instead of several hundred at 7 MPa,
  void 0.3).
  The film thickness, the Nusselt factor (1.3 for rod bundles, 1 for tubes)
  and the hydraulic diameter of the structure now follow the TRACE theory
  manual (eq. 6-149, 6-155 to 6-157), with :math:`D_h/D_R` in place of the
  square-lattice term :math:`4/\pi\,(P/D_R)^2 - 1`. Tutorials: ``1D_CHF`` (both cases),
  ``1D_PSBT_SC/PhaseII_Ex2_04_6770`` and
  ``PhaseII_Ex3_11-0312_power_increase`` (PSBT bundle, rod diameter
  9.5 mm), ``3D_heatedTubeCoupledWater`` (tube).

* Two-phase friction multipliers (``twoPhaseDragMultiplierModel``): new entry
  ``dryoutModel`` (``vapourFloor``, default, or ``filmBreakdown``, as the
  TRACE theory manual, with ``criticalFilmThickness``, default 25 micron),
  which needs a drag model for the other fluid (``"vapour.structure"`` in
  ``dragModels``) in every cell: a case without it stops at start-up. Earlier versions let
  the wall friction of both fluids go to zero with the square of the liquid
  fraction, so that near dryout it was far below that of the vapour alone
  (1/170 of it at a quality of 0.9 in sodium near 1 bar with
  ``KottowskiSavatteri``) and zero where the liquid was absent. Tutorials:
  the water cases (``1D_CHF``, the four ``1D_PSBT_SC`` cases,
  ``3D_heatedTubeCoupledWater``) use ``filmBreakdown``; ``2D_KNS37-L22``,
  ``1D_boiling``, ``1D_HX/twoPhase`` and ``2D_voidMotionNoPhaseChange`` use
  ``vapourFloor``; each got a ``"vapour.structure"`` drag equal to that of
  the liquid.

* Interfacial drag ``Bestion``. Earlier versions limited the profile-slip
  factor from above, :math:`P_s \le 0.05`, so that the drag was at least 20
  times lower than that of ``BestionTRACE``; as in the TRACE theory manual
  (eq. 4-17) it is now limited from below, :math:`P_s \ge 0.05`, and from
  above by the new entry ``maxProfileSlip`` (default 20). On test series 1 of
  the PSBT benchmark the mean error of the void fraction at 1.4 m of the
  heated length, where it is measured, goes from -0.085 (sample standard
  deviation 0.067) to -0.031 (0.059), with the saturated-steam density and
  ``adjust false`` (see the entry on ``adjust`` below).
  Tutorials: ``1D_CHF`` (both cases), ``1D_PSBT_SC/Phase_Ex1_12223``,
  ``PhaseII_Ex2_04_6770``, ``PhaseII_Ex3_11-0312_power_increase``,
  ``3D_heatedTubeCoupledWater``.

* ``adjust`` of the latent-heat model (:ref:`latentHeatModel
  <latentHeatModel>`) is now ``true`` by default, for every fluid. With the
  earlier default ``false`` the phase change did not conserve the energy of
  the two fluids where the fluid that loses mass is not at saturation: the
  balance missed :math:`\dot{m}\,[h_d(p, T_i) - h_d]` per unit volume, which
  in subcooled boiling adds energy equal to the vapour generation times the
  subcooling enthalpy of the liquid. On test series 1 of the PSBT benchmark
  the void fraction at 1.4 m decreases by 0.009 on average (by 0.039 in the
  run with the largest change) and the mean error goes from -0.031 (sample
  standard deviation 0.059) to -0.039 (0.062). ``adjust false`` gives the
  earlier behaviour. Tutorials: the four ``1D_PSBT_SC`` cases, ``1D_CHF``
  (both cases), ``3D_heatedTubeCoupledWater`` and ``2D_KNS37-L22``
  (``1D_boiling`` and ``1D_HX/twoPhase`` already set ``adjust true``).

* Bundle factor of the critical heat flux table (:ref:`lookUpTableCHF
  <lookUpTableCHF>`). Earlier versions used :math:`K_2 = (2P/D - 1.5)
  \exp(-|x_e|^3/2)` with no upper limit; it is now :math:`\min(1, (2P/D -
  1.5) \exp(-\max(x_e, 0)^{1/3}/2))`, as in the TRACE theory manual (eq.
  6-110 and the text below it) and the 2006 look-up table. For
  :math:`P/D` = 1.3263 the critical heat flux is lower by 8 to 13 % for
  :math:`-0.5 \le x_e \le 0`, 21 % at :math:`x_e` = 0.1, 27 to 29 % at 0.3
  to 0.5 and 19 % at 0.8 (below :math:`x_e = -0.66` the earlier factor was
  below 1, so that there the critical heat flux is now higher). Tutorials: ``1D_PSBT_SC/PhaseII_Ex2_04_6770`` and
  ``PhaseII_Ex3_11-0312_power_increase``.

* Minimum film-boiling temperature ``GroeneveldStewart`` above 9 MPa.
  Earlier versions took the wall superheat at 9 MPa from the local
  saturation temperature; it is now :math:`T_{LF}(9\ \mathrm{MPa}) -
  T_\mathrm{sat}(9\ \mathrm{MPa})` = 76.9 K, as in the TRACE theory manual
  (eq. 6-131), so that :math:`T_{LF}` is about 20 K higher between 14.7 and
  16.6 MPa. It acts only after the critical heat flux. Tutorials:
  ``1D_CHF`` (both cases), ``1D_PSBT_SC/PhaseII_Ex2_04_6770``,
  ``PhaseII_Ex3_11-0312_power_increase``, ``3D_heatedTubeCoupledWater``.

* Interfacial drag ``NoKazimi``. Earlier versions multiplied by the density
  of the continuous fluid where the source has the vapour density, so that
  with the liquid continuous the drag was :math:`\rho_l/\rho_v` times too
  large. No tutorial uses it.

* Interfacial heat transfer ``NoKazimi``. Earlier versions used
  :math:`c_p` in place of the Prandtl number, the density of the fluid of
  its side (the liquid) in place of the vapour density in the kinetic
  limit, and divided by :math:`\tilde{\alpha}(1-\tilde{\alpha})` with no
  lower limit, so that the run stopped with a floating point exception in
  single-phase cells; :math:`\tilde{\alpha}(1-\tilde{\alpha})` is now
  limited to 10\ :sup:`-2`. The kinetic limit now has the coefficient of
  Hertz and Knudsen, :math:`\sqrt{R/(2 \pi M)}`; the form printed in the
  sources, :math:`\sqrt{M/(2 \pi R)}`, has the units of a mass flux and is
  :math:`R/M` times smaller (362 for sodium). No tutorial uses it.

* Interfacial heat where the phase change is blocked or limited
  (:ref:`phaseChangeModel <phaseChangeModel>`). In cells with
  :math:`|\dot{m}| \le 10^{-2}` kg/(m\ :sup:`3` s) earlier versions applied
  the interfacial heat flows :math:`a_i H_k (T_i - T_k)` in full whatever the
  mass transfer was. Where the fluid that would lose mass is absent the mass
  transfer is zero, so that, for instance, a subcooled liquid where there is
  no vapour to condense was heated by the interface and energy was created
  (34 % of the heater power in the verification case
  ``boilingChannelEnergyBalance`` with liquid alone at the inlet). Where the
  mass transfer is below :math:`(q_1 + q_2)/L` the coefficient of the larger
  heat flow is now reduced so that :math:`q_1 + q_2 = \dot{m} L`; an absent
  fluid keeps its coefficient. ``massTransferSafetyFactor`` now defaults to
  1 (no limit before), so that the mass transfer, and with it this heat, goes
  to zero continuously as a fluid vanishes; with the earlier rule changed
  alone, the onset of boiling in that case oscillated without end. With the
  ``heatDriven`` modes other than ``conductionLimited``, whose mass transfer
  does not follow the heat balance, the rule acts in every cell with
  :math:`|\dot{m}| \le 10^{-2}` kg/(m\ :sup:`3` s), so that their results
  change; no tutorial uses them. The tutorials give their stored values to
  the printed digits, but ``1D_PSBT_SC/PhaseII_Ex2_04_6770`` (void
  fraction 0.309679 instead of 0.309678); in ``2D_KNS37-L22`` the first
  inlet flow reversal stays within the spread of runs of the same code
  (9.35 to 9.39 s after the pump trip, measured 9.49 s).

* Two-phase friction multipliers (:ref:`twoPhaseDragMultiplierModel
  <twoPhaseDragMultiplierModel>`) with the multiplier fluid dispersed.
  Earlier versions took its single-phase friction from its drag model with
  the diameter of the fluid, that of the drops or bubbles, while the friction
  of the other fluid was rescaled to the hydraulic diameter of the structure.
  Both are now rescaled. Where the multiplier fluid is continuous the result
  is unchanged.
