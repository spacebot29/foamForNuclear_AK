.. _usersguide_MHD_multiRegion:

Coupling with solid walls
=========================

An explicit conducting wall is modelled by separate regions coupled to the
:ref:`onePhaseMHD <onePhaseMHD>` region through the shared interface. This is
the reference wall treatment (:ref:`usersguide_MHD_wallTreatments`). Two
set-ups are available:

* **Isothermal wall: two regions.** The fluid ``pbli`` and an electrical wall
  ``steelE``, solved by :ref:`electricalConduction <electricalConduction>`
  (charge conservation only, constant :math:`\sigma` or :math:`\sigma` at a
  uniform temperature).
* **Heated wall, or wall with mechanics: three regions.** The fluid ``pbli``,
  a thermal wall ``steelTM`` solved by ``extendedThermoMechanics`` (OFFBEAT:
  heat conduction, nuclear heating, thermal expansion and stresses; see
  :ref:`its use as an MHD wall <usersguide_thermoMechanics_mhdWall>`), and the
  electrical wall ``steelE`` on the same mesh. The temperature is mapped from
  ``steelTM`` to ``steelE`` only if :math:`\sigma` depends on it.

The recipe below sets up the three-region case; the two-region case omits
everything that concerns ``steelTM`` and the temperature. More walls are added
in the same way. Complete cases:

* ``tutorials/featureCases/2D_HuntFlowExplicitWalls``
  (:doc:`page <../../tutorials/featureCases/2D_HuntFlowExplicitWalls>`): two
  regions, the fluid ``fluidRegion`` and the electrical wall ``wallRegion``,
  with the coupling settings recommended in section 2;
* ``tutorials/featureCases/2D_HuntFlowHeatedWalls``
  (:doc:`page <../../tutorials/featureCases/2D_HuntFlowHeatedWalls>`): three
  regions, the fluid ``fluidRegion``, the thermal wall ``wallTM``
  (``extendedThermoMechanics``: heat source in one wall, ``polynomial``
  conductivity, ``writeFields (T)``) and the electrical wall ``wallE``, with
  :math:`\sigma_w(T)` from the temperature mapped with ``mapNearest``. The
  fluid patches are mapped to ``wallTM`` for the temperature, and the fluid
  potential samples ``wallE`` with its own sampling entries. Same coupling
  settings as the two-region tutorial.

-------------------------------------------------------------------------------

.. rubric:: 1. Mesh and mapped patches

The fluid and the wall must share a conformal interface, with a ``mappedWall``
patch on each side that samples the patch of the other region.
``splitMeshRegions -cellZones`` creates such patches from a single mesh.
Regions meshed separately (e.g. with ``blockMesh -region``) need the
``mappedWall`` patches in ``constant/<region>/polyMesh/boundary``. The wall
mesh is used by both wall regions: copy ``constant/steelTM/polyMesh`` to
``constant/steelE/polyMesh``. The wall patches of both regions sample the
fluid; the fluid patch samples the thermal wall:

.. code-block:: cpp

   // constant/steelTM/polyMesh/boundary (and the same in constant/steelE)
   steel_to_pbli
   {
       type            mappedWall;
       inGroups        2(wall mappedPatch);
       nFaces          80;
       startFace       158;
       sampleMode      nearestPatchFace;
       sampleRegion    pbli;
       samplePatch     pbli_to_steel;
   }

   // constant/pbli/polyMesh/boundary
   pbli_to_steel
   {
       type            mappedWall;
       ...
       sampleRegion    steelTM;        // steelE in the two-region case
       samplePatch     steel_to_pbli;
   }

The wall mesh may be coarser than the fluid mesh, but it must follow the
fluid refinement at the interface (thesis, p. 17). ``extendedThermoMechanics``
needs cell zones covering all cells of ``steelTM``, with a material for each
zone. ``constant/regionProperties`` lists the regions for the OpenFOAM
utilities (``decomposePar -allRegions``, ``foamToVTK -allRegions``):

.. code-block:: cpp

   regions
   (
       fluid       (pbli)
       solid       (steelTM steelE)
   );

-------------------------------------------------------------------------------

.. rubric:: 2. Coupling loop

The regions are solved in a loop of ``system/regionsDict``, in the order
fluid, thermal wall, electrical wall:

.. code-block:: cpp

   regionSolvers
   {
       Level_0
       {
           Level_1     picardLoopNoFluid;
       }
       Level_1
       {
           subSolvers
           {
               pbli        onePhaseMHD;
               steelTM     extendedThermoMechanics;
               steelE      electricalConduction;
           }
           // Slow settings: without tightPotentialCoupling the potentials
           // are exchanged once per time step (section 6). Recommended
           // settings: "Relaxation of the interface potential" below
           maxResidual     1e-05;
           maxIterations   3;
       }
   }

   mappings
   {
       pbli {}
       steelTM {}
       steelE
       {
           steelTM                         // only if sigma depends on T
           {
               sourceFields    (T);
               targetFields    (T);
               mapMethod       mapNearest;
           }
       }
   }

The mappings run at the start of every sweep, so ``steelE`` uses the
temperature that ``steelTM`` solved in the previous sweep (one sweep of lag,
which vanishes at steady state). ``mapMethod mapNearest`` is exact on the
identical meshes and cheap to set up; ``cellVolumeWeight`` (the default) is
exact too but costs about 40 s per 67 000 cells at start-up. Do not use
``direct``: it maps only the cells connected to its seed cell, and the run
stops if a wall made of disconnected parts (e.g. tubes and casing) leaves
cells unmapped. A constant :math:`\sigma` needs no mapping and no ``T`` in
``steelE``.

The two loop types treat the regions differently:

.. list-table::
   :widths: 20 40 40
   :header-rows: 1

   * - Loop
     - What is solved in each sweep
     - Residual checked
   * - ``picardLoop``
     - The full physics of every region: potential, flow and energy in
       ``onePhaseMHD``; temperature and mechanics in
       ``extendedThermoMechanics``; potential in ``electricalConduction``.
       The interface potential is exchanged at every sweep.
     - ``getResidual()``: largest initial residual of :math:`p_{rgh}` and
       energy (fluid), of ``T`` and the displacement (thermal wall, zero
       once OFFBEAT's own convergence check accepts them) and of ``Pot``
       (electrical wall). The fluid potential residual is included only
       with ``tightPotentialCoupling``.
   * - ``picardLoopNoFluid``
     - First sweep: full physics. Further sweeps: energy (fluid) and
       temperature (thermal wall, no mechanics); the potential of a region
       only with ``tightPotentialCoupling`` in that region. Without the
       option the potential is exchanged once per time step.
     - ``getThermalResidual()``: energy (fluid) and ``T`` (thermal wall,
       zero once OFFBEAT's convergence check accepts it); with
       ``tightPotentialCoupling``, also the potential residual of that
       region (the electrical wall reports zero otherwise).

Both loops stop when the largest residual is below ``maxResidual`` or after
``maxIterations`` sweeps, the first one included.
``picardLoopNoFluid`` is cheaper per time step and was used in the
verification cases. With either loop the electric coupling is explicit: each
region sees the potential of the other region from its last solution.

``tightPotentialCoupling`` (default ``false``) iterates the electric coupling
together with the thermal one. Set it in the ``fvSolution`` of the fluid and
of the electrical wall:

.. code-block:: cpp

   // system/pbli/fvSolution
   onePhaseMHD
   {
       tightPotentialCoupling  true;
   }

   // system/steelE/fvSolution
   electricalConduction
   {
       tightPotentialCoupling  true;
   }

With ``picardLoopNoFluid``, the further sweeps then solve the potential of
both regions: the fluid solves it with the ``PotFinal`` solver settings,
recomputes the face currents and ``Jc``, and solves the energy equation with
the Joule heating of these currents; the electrical wall solves its potential.
The momentum equation is not solved again: the Lorentz force, and the written
``lorentz``, come from the first sweep, while the written ``Pot``, ``Jc`` and
``divJ`` come from the last sweep. The potential residuals enter the loop
check, so the loop iterates until they are below ``maxResidual`` too, or until
``maxIterations`` sweeps. Without the option, the further sweeps update
:math:`\sigma(T)` after each energy solution but not the currents: the Joule
heating keeps the current density of the first sweep. With ``picardLoop``,
which solves the potential in every sweep, the option only adds the fluid
potential residual to the loop check.

**Relaxation of the interface potential.** The further sweeps form a
fixed-point iteration on the wall potential that the fluid receives. It
converges slowly when the wall conductance is small compared with the
fluid's: about 0.97 per sweep in a duct at Ha = 500 with :math:`c = 0.01`,
i.e. hundreds of sweeps per time step. The fluid side of the interface can
relax this potential with the interface quasi-Newton method IQN-ILS (see
:ref:`electricallyCoupledMixed <electricallyCoupledMixedFvPatchScalarField>`):

.. code-block:: cpp

   // 0/pbli/Pot, fluid side only
   pbli_to_steel
   {
       type            electricallyCoupledMixed;
       Potnbr          Pot;
       relaxation      IQN-ILS;
       sampleRegion    steelE;
       samplePatch     steel_to_pbli;
       value           uniform 0;
   }

   // system/regionsDict, Level_1: a fixed number of sweeps per time step,
   // as in the tutorial 2D_HuntFlowExplicitWalls ...
   maxResidual     0;
   maxIterations   6;

   // ... or a stop on the coupling residual, with the tolerances of the
   // potential solvers of both regions about 10 times lower (1e-11 or less)
   // maxResidual  1e-10;
   // maxIterations 30;

With the relaxation, the condition prints, at every sweep, the residual and
the change of the interface potential relative to its range, and, from the
fourth sweep of a time step on, the coupling residual (the larger of the
two). With
``tightPotentialCoupling``, the loop check uses it as well as the initial
residuals of the potential solves, so ``maxResidual`` stops the loop when the
coupling has converged (at least 4 sweeps per time step). The coupling
residual cannot fall below the tolerances of the potential solvers: keep
``maxResidual`` about 10 times above them. In single time steps of the duct
below, the error of the interface potential at the end of the step was at
most 0.8 times the coupling residual with ``IQN-ILS``, but up to 30
times without secant information (``maxColumns 0``, the fixed-point
iteration). A coupling error is amplified in the pressure drop: set
``maxResidual`` well below the accuracy wanted (in the duct below, a
coupling residual of :math:`10^{-8}` kept the flow rate within
:math:`2.3\cdot10^{-7}` of the converged coupling during the transient; on
the three-dimensional cell below, the error was 7 times the coupling
residual). The converged solution does not depend on the relaxation. In the
duct at Ha = 500 (100 time steps, tests of October 2026, two regions, the loop
stopping at a coupling residual of :math:`10^{-8}`):

.. list-table::
   :widths: 40 20 20 20
   :header-rows: 1

   * - Coupling, loop stops at a coupling residual of :math:`10^{-8}`
     - Sweeps per time step (median, max)
     - CPU time
     - Largest deviation of the flow rate from the converged coupling
   * - none (fixed-point iteration)
     - 153, 317
     - 143 s
     - :math:`2.6\cdot10^{-5}`
   * - ``IQN-ILS``
     - 17, 25
     - 36 s
     - :math:`2.3\cdot10^{-7}`

The tutorial ``2D_HuntFlowExplicitWalls`` (Ha = 1000, :math:`c = 10^{-3}`,
1 cell across the wall, 800 time steps from a cold start) makes 6 relaxed
sweeps per time step. Its pressure-drop coefficient at the end of the run is
within 0.1 % of the converged value, as with 20 unrelaxed sweeps, in 0.6 times
their CPU time; 8 or 10 relaxed sweeps give the same value, and 10 unrelaxed
sweeps leave it 0.14 % high (tables in the tutorial's README).

**One coupled patch per field.** The relaxation works per patch: each
relaxed patch keeps its own secant information, so several relaxed patches
in one field converge more slowly than one. In a reduced three-dimensional
duct with two floating walls, the first four time steps needed 200 (the
limit), 116, 75 and 62 sweeps to reach a coupling residual of
:math:`10^{-8}` with the walls on two patches, against 200, 63, 40 and 37
with both walls on one patch. Where the mesh allows it, couple a field
through one patch: one patch may hold several walls, as
``splitMeshRegions`` writes them.

**Three-dimensional cases.** On the WCLL breeding-blanket cell (three
regions, 4 MPI ranks, 23 784 interface faces) the relaxation alone did not
converge the coupling within 50 sweeps per time step (October 2026). There
are two causes. Current crosses the outlet, where the potential is
``zeroGradient``, so a part of the interface residual is the same in every
sweep and no iteration can remove it. And the explicit exchange contracts
each mode of the interface potential by about :math:`1/(1 + \sigma k/K)`
per sweep, with :math:`k` its wavenumber along the interface,
:math:`\sigma` the conductivity of the fluid and :math:`K`, about
:math:`10^9` S/m², the conductance per area of the two half cells next to
the face in series: a two-dimensional interface has many slow modes. Two
entries of the condition, on the fluid side, deal with them:

.. code-block:: cpp

   // 0/pbli/Pot
   pbli_to_steel
   {
       type            electricallyCoupledMixed;
       Potnbr          Pot;
       relaxation      IQN-ILS;
       freeLevel       true;     // no condition fixes the potential
       reuseSteps      8;        // keep the columns of 8 time steps
       maxColumns      200;
       sampleRegion    steelE;
       samplePatch     steel_to_pbli;
       value           uniform 0;
   }

``freeLevel`` leaves the part that no iteration removes out of the
relaxation and of the coupling residual, and keeps the potential level. It
applies when no condition fixes the potential, with one coupled patch in
each field, and with the fluid and the walls forming one connected
conductor. ``reuseSteps`` keeps the secant information of earlier time
steps, which stays valid while the conductivities and the mesh do not
change. With these entries every time step from the fifth reached a
coupling residual of :math:`10^{-6}`, in 25 to 45 sweeps (25 to 32 from the
11th step on), and the pressure drop stayed within :math:`1.6\cdot10^{-5}`
of the converged coupling in steps 5 to 13 (the steps of the reference run;
:math:`7\cdot10^{-5}` in steps 2 to 4). Without them, the interface
potential after 50 sweeps was about 0.8 % of its range from the converged
coupling with ``IQN-ILS``, and 3.4 % unrelaxed. The kept columns cost CPU
time: about a third more with 200 columns on 4 ranks. The
:ref:`class page <electricallyCoupledMixedFvPatchScalarField>` gives the
conditions of ``freeLevel``, the cases in which the removed part drifts a
little (:math:`\sigma(T)` updated between the two solves of a sweep,
non-matching faces), and the cost.

Use the relaxation with ``picardLoopNoFluid`` and ``tightPotentialCoupling``
in both regions, on the fluid side only (with both sides relaxed the
iteration did not converge in a test). Without ``tightPotentialCoupling``
in the fluid it has no effect, and without it in the wall the condition
sees no new wall solution; the solver warns in both cases. With
``picardLoop``, which solves the flow in every sweep, the relaxation starts
anew in every sweep and has no effect, and no warning says so. With
``relaxation none``, the default, the other relaxation entries
(``initialRelaxation``, ``maxColumns``, ``filterTolerance``, ``reuseSteps``
and ``freeLevel``) are not read, and the condition warns about those that
are present when the field is read.

Without relaxation, do not stop the loop on ``maxResidual``: the residuals of
the potential solves do not measure the coupling error. In
``2D_HuntFlowExplicitWalls`` (2 cells across the wall) without relaxation
and with ``maxResidual`` :math:`10^{-6}`, single-sweep time steps alternated
with full ones after about 700 steps, and the pressure-drop coefficient
oscillated by 0.6 %. Use ``maxResidual 0`` and a fixed number of sweeps
instead.

-------------------------------------------------------------------------------

.. rubric:: 3. Interface conditions

The fluid potential samples the electrical wall through the own sampling
entries of ``electricallyCoupledMixed``; the fluid temperature couples to the
thermal wall through the mapped patch:

.. code-block:: cpp

   // 0/pbli/Pot
   pbli_to_steel
   {
       type            electricallyCoupledMixed;
       Potnbr          Pot;
       sampleRegion    steelE;         // omit in the two-region case
       samplePatch     steel_to_pbli;
       value           uniform 0;
   }

   // 0/steelE/Pot
   steel_to_pbli
   {
       type            electricallyCoupledMixed;
       Potnbr          Pot;
       value           uniform 0;
   }

   // 0/pbli/T
   pbli_to_steel
   {
       type            compressible::turbulentTemperatureCoupledBaffleMixed;
       Tnbr            T;
       kappaMethod     fluidThermo;
       value           uniform 600;
   }

   // 0/steelTM/T
   steel_to_pbli
   {
       type            compressible::turbulentTemperatureCoupledBaffleMixed;
       Tnbr            T;
       kappaMethod     lookup;
       kappa           k;              // the conductivity field of OFFBEAT
       value           uniform 600;
   }

   // 0/pbli/U
   pbli_to_steel
   {
       type            noSlip;
   }

``electricallyCoupledMixed`` reads the field ``sigma`` of both regions. In
``steelE``, :math:`\sigma` on the interface follows the boundary values of
``T``: ``zeroGradient`` gives the wall-cell temperature; a ``mappedField``
condition sampling ``steelTM`` (``field T;``) gives the exact face
temperature. Do not copy ``0/steelTM/T`` to ``steelE``: its coupled
conditions look up ``k``, which ``steelE`` does not have. OFFBEAT evaluates
the boundary conductivity at the wall-cell temperature, :math:`k(T_{cell})`.

-------------------------------------------------------------------------------

.. rubric:: 4. Wall properties and sources

.. code-block:: cpp

   // constant/steelE/sigmaProperties
   sigmaCoeffs     (1.07e6);     // [S/m]

The thermal wall is configured as any ``extendedThermoMechanics`` region
(``constant/steelTM/thermoMechanicalProperties``, materials by cell zone);
:ref:`usersguide_thermoMechanics_mhdWall` lists what an MHD wall needs. The
volumetric heating is the field ``Q`` [W/m³] of ``heatSource constant``,
e.g. written with ``setExprFields -region steelTM`` from the expression of a
former ``exprField`` fvOption. The ``fvSolution`` of ``steelE`` needs solver
entries for ``Pot`` (the region has no PIMPLE loop, so the ``Final`` entries
are not used), and optionally the sub-dictionary ``electricalConduction``.
The wall potential has no reference cell: its level follows the fluid through
the interface.

-------------------------------------------------------------------------------

.. rubric:: 5. From a former solidConduction case

The former MHD solver ``solidConduction`` (temperature and potential in one
wall region) has been replaced; selecting it stops the run with the
conversion recipe below. To convert a case with a wall region ``steel``:

* **Isothermal wall:** rename the solver to ``electricalConduction`` in
  ``regionsDict``; remove ``0/steel/T``, ``constant/steel/solidProperties``
  and ``constant/steel/fvOptions``; rename the sub-dictionary
  ``solidConduction`` of ``system/steel/fvSolution`` to
  ``electricalConduction``. If :math:`\sigma` depends on :math:`T`, add
  ``uniformT`` to ``sigmaProperties``.
* **Heated wall:** create ``steelTM`` and ``steelE`` from ``steel`` (same
  mesh), point the fluid patch to ``steelTM``, add the own sampling entries to
  the fluid ``Pot`` condition, move ``T`` (with ``kappa k;``) and the heating
  (as ``Q``) to ``steelTM``, and ``Pot`` and ``sigmaProperties`` to
  ``steelE``. :math:`\kappa = \sum_i k_i T^i` and
  :math:`\rho c_p = \kappa/\alpha` of ``solidProperties`` become OFFBEAT
  material properties.

Converted this way, the verification cases gave the same results as with
``solidConduction`` (October 2026, same code base for both):

* Hunt flow with explicit Hartmann walls, two and three regions: identical
  flow rate and solver output at every one of 3000 time steps; also with
  ``tightPotentialCoupling``, on 2 MPI ranks, and across a binary restart;
* the same with :math:`\sigma(T)` (:math:`-30\,\%` over the wall): flow rate
  within :math:`1.5\cdot10^{-7}` after 1000 steps from a uniform start (the
  one-sweep lag of the mapped temperature during the thermal transient), and
  within :math:`2.2\cdot10^{-8}` over 300 steps from a converged temperature;
* heated slab against the analytic solution: peak wall temperature
  :math:`+1.34` mK (``solidConduction``: :math:`+1.38` mK; expected
  cell-centre offset 1.37 mK); the difference comes from the boundary
  conductivity :math:`k(T_{cell})` of OFFBEAT.

-------------------------------------------------------------------------------

.. rubric:: 6. Initial state and convergence

Without ``tightPotentialCoupling`` the potentials are exchanged once per time
step, and the coupled potential converges slowly. In 2-D duct tests at
Ha = 500, the coupled potential needed 130 to 1300 time steps per e-fold of
the error; thinner, more conducting walls and more cells across the wall were
slower. A cold start (``Pot`` = 0 in both regions) had not converged after
1000 steps, and in ``2D_HuntFlowExplicitWalls`` (with 2 cells across the
wall) one exchange per time step left the pressure-drop coefficient 19 % too
high after 800 steps. With ``tightPotentialCoupling`` and the relaxation of
section 2, the tutorial starts cold and its pressure-drop coefficient is
within 0.1 % of the converged value from step 763. Further:

* **Start from an approximate solution** for large cases. Run the fluid
  region alone first, with ``thinConductiveWall`` (``cwall``
  :math:`= \sigma_w t_w`) on the interface patches (with
  ``allowThinWallCorners true;`` where conducting walls meet at corners:
  the start needs no verified corners). Use its ``U``,
  ``p_rgh`` and ``Pot`` as initial fields of the coupled case, and set the
  wall potential from the potential of the adjacent fluid faces (it is nearly
  uniform across a thin wall), e.g. with a short script. The verification
  cases started from the analytical thin-wall solution.
* **Check the convergence of the coupling**, not only the residuals: probe
  ``Pot`` and ``U`` in the fluid and ``Pot`` in the wall at every step, and
  quote results only when their relative change over the last 10 % of the
  run is below about :math:`10^{-4}`, or when an exponential fit shows at
  least 5 e-folds. With ``tightPotentialCoupling`` the loop check includes
  the potential residuals of both regions. It shows how far each time step
  converged, not how far the run is from the steady state: keep the probe
  check.
* **One outer corrector per time step** with explicit walls: in
  ``2D_HuntFlowExplicitWalls`` (without relaxation) one outer corrector
  reached the steady state in fewer time steps than 4, at 2.6 times less
  cost per step. A fluid region alone converges much more slowly per step
  with one outer corrector (``2D_HuntFlow`` keeps 4).
* **The coupled solution converges per time step, not per unit of time**:
  in the tutorial, a 4 times larger time step gave the same pressure-drop
  coefficient after the same number of steps, with or without the
  relaxation. The limit was the under-relaxation of the flow (``U`` 0.7,
  :math:`p_{rgh}` 0.3).
* **One cell across a thin wall** is enough: with 2 cells, the coupling of
  the tutorial converged about twice as slowly.
* **Thermal coupling of a heated wall.** The relaxation acts on the
  electric coupling only. The thermal coupling of the fluid and a thin wall
  stays explicit and slow: in ``2D_HuntFlowHeatedWalls`` the temperature
  error fell by a factor e every 416 sweeps (69 time steps of 6 sweeps),
  about the ratio, 400, of the conductance of the wall's half cell,
  :math:`2k_w/t_w`, to that of the fluid, :math:`k_f/2a`; with 2 cells
  across the wall, twice as slowly. After 800 steps the temperatures were
  2.2·10⁻³ K from their steady values. Lower heat capacities (the tutorial
  divides them by 1000, which leaves the steady state unchanged) shorten
  the thermal transient, but not this coupling.
* **Relax the interface potential** (§2): with ``IQN-ILS`` the coupling
  converges within each time step, and the remaining approach to the steady
  state is that of the flow. In the duct at Ha = 500, the flow rate came
  within :math:`10^{-6}` of its steady value after 275 time steps (82 s CPU)
  with 10 relaxed sweeps per step (``maxResidual 0``), and after 281 steps
  (109 s) with the loop stopping at a coupling residual of
  :math:`10^{-10}` (``maxIterations 30``), against 951 steps (390 s) with
  10 unrelaxed sweeps and 5667 steps (1782 s) with one exchange per step.
  The steady values of these relaxed runs agreed with the unrelaxed one within
  :math:`10^{-8}`. With the loop stopping
  at :math:`10^{-8}` it took 1825 steps: near the steady state the change of
  the interface potential within a step approaches the noise of the linear
  solvers, the relaxation loses its information, and the loop stops after 4
  sweeps while a slowly decaying coupling error remains. For steady states,
  use a fixed number of relaxed sweeps, or a coupling tolerance about 10
  times above the tolerances of the potential solvers (the runs above
  stopped at :math:`10^{-10}`, with :math:`10^{-11}` in the fluid and
  :math:`10^{-13}` in the wall).

The interface was checked in these tests: the potentials on the two sides
agreed to :math:`10^{-9}` (relative), the normal currents to
:math:`5\cdot10^{-5}`, and runs on 2 MPI ranks matched the serial runs. The
explicit walls reproduced the thin-wall result to within :math:`O(t_w/L)`.
Corners between explicit walls and explicit side walls have not been
verified.

-------------------------------------------------------------------------------

.. rubric:: 7. Parallel runs

Decompose all regions with ``decomposePar -allRegions``. The interface may be
cut by the decomposition. Run GeN-Foam with ``-parallel`` as usual.
