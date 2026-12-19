.. _userguide_neutronics_verification:

Verification
============

This page lists the tests of the neutronics solvers that come with the code:
the verification cases, which compare the solvers with analytical solutions
and benchmarks, the negative tests of the inputs, the regression cases, which
compare with stored values, the ``Alltest`` scripts of the tutorials, the comparisons with measurements in the tutorial pages, and the
checks quoted in this guide. What has no test is listed at the end.

-------------------------------------------------------------------------------

Verification cases
------------------

The cases are in ``tutorials/verificationAndValidation/verification/neutronics``,
one folder per case under a folder per solver. Each case copies a tutorial,
changes it (mesh, cross sections, boundary conditions, solver), runs it on a
sequence of meshes or time steps, and compares the results with a reference
computed by its ``check.py`` from the inputs of the runs. The scripts use the
Python standard library only. Run them with

.. code-block:: bash

   cd tutorials/verificationAndValidation
   ./Allrun verification/neutronics          # every neutronics case
   ./Allrun verification/neutronics/SN       # the cases of one folder
   ./Allrun verification/neutronics/SN/soodSlab   # one case
   ./Allclean

Each case writes ``log.Allrun`` with its table of checks; ``summary.txt`` lists
the cases, and the exit status of ``Allrun`` is the number of failed cases.
``tutorials/Alltest`` does not run them. The 22 cases take about 6 minutes
on one core. ``./Allrun`` without argument also runs the validation cases,
which take hours.

The tolerances were set before the runs, from a model of the discrete
equations (the discrete eigenvalue of the finite-volume scheme, implicit Euler
on the point-kinetics equations, a replica of the SN sweep) where one exists;
the runs then reproduce that model to round-off, and the checks on the error
against the analytical solution test the observed order of convergence and the
value extrapolated with that order. The results below are those of the finest
mesh or time step.

.. list-table::
   :widths: 22 30 48
   :header-rows: 1

   * - Case
     - Reference
     - Result
   * - ``diffusion/bareSlab``, ``bareCylinder``, ``bareSphere``
     - one group, zero flux: :math:`k = \nu\Sigma_f/(\Sigma_r + D B^2)`,
       flux :math:`\sin`, :math:`J_0`, :math:`\sin(Br)/(Br)`
     - :math:`k_\mathrm{eff}` error :math:`+3.2 \times 10^{-6}`,
       :math:`-1.9 \times 10^{-7}`, :math:`-9.0 \times 10^{-7}` at 160 cells,
       order 2.00 for :math:`k_\mathrm{eff}` and flux; cylinder and sphere on
       sector meshes
   * - ``diffusion/albedoSlab``
     - one group, ``albedoSP3`` with :math:`\gamma` = 0.5:
       :math:`\tan(BL/2) = \gamma/(DB)`
     - error :math:`+1.6 \times 10^{-6}` at 160 cells, order 2.00
   * - ``diffusion/twoGroupInfiniteMedium``
     - two groups, up- and down-scattering: :math:`k_\infty` and flux ratio
     - equal to :math:`10^{-15}`
   * - ``diffusion/reflectedSlab``
     - one group, core and reflector: transcendental equation of the
       interface
     - linear interpolation of :math:`D`: error :math:`-5.6 \times 10^{-5}`,
       order 0.88; harmonic: :math:`+4.6 \times 10^{-6}`, order 2.00
       (:ref:`userguide_neutronics_numerics`)
   * - ``diffusion/manufacturedSource``
     - fixed-source mode, manufactured flux :math:`\sin \sin` on a square,
       orthogonal and non-orthogonal meshes (11.7 to 13.1 degrees)
     - RMS error :math:`3.2 \times 10^{-5}` and :math:`2.1 \times 10^{-5}`
       at 128 cells per side, order 2.00 and 1.99, one steady time step
   * - ``diffusion/slabTransient``
     - transient after a uniform :math:`\nu\Sigma_f` step: point kinetics of
       the discrete fundamental mode (inhour roots); also with
       ``aitkenAcceleration``
     - :math:`P(1\,\mathrm{s})/P_0` error :math:`+6.2 \times 10^{-7}`,
       period :math:`+1.4 \times 10^{-5}` at :math:`\Delta t` = 0.625 ms,
       order 1.00; Aitken equal to the plain run to :math:`10^{-11}`
   * - ``diffusion/liquidFuelLoop``
     - liquid fuel: one-dimensional loop with plug flow given as the field
       ``U`` of the neutronics region, flat flux in the core, one precursor
       group: :math:`k = k_\infty (1 - \beta (1 - f))`, :math:`f` the
       fraction of the precursors that decay in the core; forward against
       adjoint
     - error :math:`+4.3 \times 10^{-6}` at 160 core cells, order 1.00
       (upwind convection), equal to a Python solution of the same discrete
       equations to :math:`4 \times 10^{-11}`; adjoint :math:`k_\mathrm{eff}`
       equal to the forward one to :math:`4 \times 10^{-12}`
   * - ``diffusion/xsParametrization``
     - cross sections at two fuel temperatures, laws ``lin``, ``log``,
       ``sqrt``: interpolated cross sections and discrete eigenvalue
     - equal to :math:`8 \times 10^{-13}`
   * - ``SP3/bareSlab``
     - one group, zero flux on both moments: closed form of the SP3 modes
     - equal to the discrete eigenvalue to :math:`4 \times 10^{-12}`; order
       2.00 against the continuous value
   * - ``SP3/albedoSlab``
     - one group, ``albedoSP3`` on both moments (P3 Marshak vacuum
       condition): two spatial modes coupled by the boundary conditions
     - error :math:`+2.4 \times 10^{-6}` at 160 cells, order 2.00
   * - ``SN/infiniteMedium``
     - two groups with P1 and P2 scattering, five quadratures; one group
     - :math:`k_\infty` and flux ratio to :math:`6 \times 10^{-12}` with
       every quadrature
   * - ``SP3/bareSlabStep``
     - transient after a uniform :math:`\nu\Sigma_f` step (100 pcm): the two
       moments keep the shape of the discrete fundamental mode, and their
       amplitudes and the precursors solve three linear ODEs (implicit Euler
       and exact solution)
     - equal to implicit Euler on those equations to :math:`2 \times 10^{-9}`
       on every time step; order 1.03, extrapolated values within
       :math:`5 \times 10^{-8}` of the exact solution
   * - ``SN/infiniteMediumStep``
     - transient of an infinite medium after a uniform :math:`\nu\Sigma_f`
       step: point kinetics, inhour roots (slow neutrons, :math:`1/v` = 0.1
       s/m, so that the sweeps converge)
     - error :math:`-2.2 \times 10^{-6}` at :math:`\Delta t` = 1.25 ms, as
       implicit Euler predicts; order 1.00, extrapolated values within
       :math:`10^{-9}`
   * - ``SN/soodSlab``
     - one-group Pu-239 slabs of LA-13511 (Sood, Forster and Parsons, 1999):
       PUa-1-0-SL (isotropic) and PUa-1-2-SL (P1 and P2), transport
       :math:`k_\mathrm{eff}` = 1
     - equal to a Python solution of the same discrete equations to
       :math:`3 \times 10^{-14}`; order 1 (upwind streaming); continuous SN
       :math:`k_\mathrm{eff}` 0.9999986 and 0.9999859 with a half-range
       Gauss quadrature, 0.99177 with ``quadratureSet_S8`` (full range)
   * - ``adjoint/adjointDiffusion``
     - one-group slab (self-adjoint); two-group infinite medium; two-group
       reflected slab against the forward solution and against the forward
       solution of the transposed data
     - adjoint :math:`k_\mathrm{eff}` equal to the forward one to
       :math:`1.6 \times 10^{-12}`, adjoint fluxes to
       :math:`4.7 \times 10^{-13}`
   * - ``pointKinetics/stepReactivity``
     - 100 pcm step, one and six groups: inhour roots and residues
     - error :math:`-3.8 \times 10^{-6}` (six groups) at
       :math:`\Delta t` = 0.625 ms, order 1.00
   * - ``pointKinetics/nordheimFuchs``
     - prompt burst of an adiabatic solid with temperature feedback (coupled
       region ``extendedThermoMechanics``): Nordheim-Fuchs model
     - peak power :math:`+5.0 \times 10^{-3}`, temperature rise
       :math:`+2.6 \times 10^{-3}` at :math:`\Delta t = 5 \times 10^{-7}` s, order
       1.02; extrapolated values :math:`4 \times 10^{-5}` from the model
       (its delayed neutrons left out)
   * - ``pointKinetics/subcriticalSource``
     - subcritical system, source halved: Laplace transform
     - error :math:`+2.4 \times 10^{-6}`, order 1.00
   * - ``pointKinetics/liquidFuelDrift``
     - plug flow in a loop: reactivity lost by precursor drift
     - error :math:`-1.1 \times 10^{-3}` at 160 core cells, order 1.00
       (upwind), extrapolated value :math:`3.7 \times 10^{-6}` from the
       analytical one
   * - ``pointKinetics/gemFeedback``
     - GEM term on a flow transient of
       ``featureCases/2D_onePhaseAndPointKineticsCoupling``: correlation of
       the sodium level and reactivity map
     - equal at every time step to :math:`10^{-16}`

-------------------------------------------------------------------------------

Negative tests of the inputs
----------------------------

``tests/regression/neutronics/negativeInputs`` (run by ``tests/regression/Allrun``)
makes one wrong edit per entry to a base case (the slab tutorial, with
diffusion and with point kinetics) and checks that the run stops with the
expected message: wrong types and duplicated terms of ``reactivityFeedback``,
GEM maps not in descending levels, two active GEM terms, zero flux in every
cell, a ``zones`` dictionary outside the states, a first state not named
``reference``. The two bases must run. The regression cases below add 41
negative cases (control-rod inputs, inputs of earlier versions, inputs of the
cross sections, settings that point kinetics or SP3 cannot use).

-------------------------------------------------------------------------------

Regression cases
----------------

``tests/regression`` holds the cases that check that results do not change
unnoticed (the tutorials' ``Alltest`` still checks that the tutorials run):
138 cases of the neutronics module, each
a copy of a tutorial with edits (shorter runs, other solvers and options), whose
quantities (:math:`k_\mathrm{eff}`, power, inner iterations, point-kinetics
power and reactivity terms) are compared with stored values within
:math:`10^{-6}` (inner iterations within 10 %), and negative cases that must stop with a given message.

.. code-block:: bash

   cd tests/regression
   ./Allrun --list neutronics/quickCases   # 130 cases, about 25 min, before every merge
   ./Allrun --list neutronics/longCases    # 8 cases, about 40 min, before a release

The quick set includes cases run in serial and on 4 processors: the reflected
slab with a control rod, ``3D_SmallESFR`` in SP3 and SN, and the liquid-fuel
eigenvalue stage of ``2D_MSFR``. ``neutronics/parallelPairs`` compares their
stored values, which agree within :math:`3 \times 10^{-7}` (the coupled regions
keep the tolerances of the tutorial) and :math:`10^{-13}`; each of these cases
is compared with its stored values when it runs. ``tests/regression/README.md``
describes the cases and how to change the stored values.

-------------------------------------------------------------------------------

Tutorial tests
--------------

``tutorials/Alltest`` (:ref:`regression`) runs the ``Alltest`` script of each
tutorial below. The script runs the ``Allrun`` of the tutorial, checks that
every stage ends, and compares the quantities of the table with values written
in the script, within a relative tolerance set there. Values that the table
does not attribute to an analytical solution or to another run check that the
results do not change unnoticed; they are not independent references.

.. list-table::
   :widths: 30 24 26 20
   :header-rows: 1

   * - Tutorial
     - Solvers and mode
     - Quantities compared
     - Compared with
   * - ``guidedCases/1_reactorSlab_1D_1Gr_neutronicDiffusion``
     - diffusion, eigenvalue, one group, bare slab
     - :math:`k_\mathrm{eff}`
     - 1.0000040, the analytical value for the slab of 1.5 m (relative
       tolerance :math:`10^{-5}`)
   * - ``guidedCases/2_reactorSlabReflected_1D_1Gr_neutronicDiffusion``
     - diffusion, eigenvalue, one group, reflected slab
     - :math:`k_\mathrm{eff}`
     - 1.000272, the analytical value for this core and reflector
       (relative tolerance :math:`10^{-5}`)
   * - ``featureCases/2D_externalSourceDiffusion``
     - diffusion with external source, fixed-source iterations
     - total power, volume integrals of the group fluxes and sources;
       neutron balance of the infinite medium
     - values in the script (equal to the printed digits); the balance
       :math:`S/(1-k)` against :math:`S` plus the fission production,
       computed from the integrals (relative :math:`10^{-6}`)
   * - ``featureCases/2D_onePhaseAndPointKineticsCoupling``
     - diffusion steady state, then point-kinetics transients without and
       with driveline expansion and with boron
     - none: every stage must end
     - \-
   * - ``featureCases/2D_onePhaseAndSubcriticalPointKineticsCoupling``
     - point kinetics, subcritical, external source
     - total power at the end of a source ramp and of a reactivity ramp
     - values in the script
   * - ``reactorCases/1D_MSR_pointKinetics``,
       ``reactorCases/1D_thermalMSR_pointKinetics``
     - liquid-fuel point kinetics
     - total power at the end of the transient
     - values in the script
   * - ``reactorCases/2D_MSFR``
     - liquid-fuel diffusion, eigenvalue, then transient
     - :math:`k_\mathrm{eff}` and total power of the eigenvalue stage
     - values in the script
   * - ``reactorCases/3D_KIWI-B-4E``
     - SP3 eigenvalue coupled with the thermal-hydraulics, then point
       kinetics
     - :math:`k_\mathrm{eff}`, power of the neutronics and of the fluid,
       outlet temperature
     - values in the script
   * - ``reactorCases/3D_NTPfuelAssembly``
     - diffusion eigenvalue coupled with the thermal-hydraulics
     - :math:`k_\mathrm{eff}`, power of the neutronics and of the fluid, mass
       flow, outlet temperature
     - values in the script
   * - ``reactorCases/3D_SmallESFR``
     - diffusion eigenvalue coupled with thermal-hydraulics and
       thermo-mechanics, mesh deformation
     - :math:`k_\mathrm{eff}`
     - value in the script
   * - ``reactorCases/Godiva_SN``
     - SN eigenvalue, parallel
     - :math:`k_\mathrm{eff}` at time 20
     - value in the script
   * - ``fmuCases/2D_PKCoupleFMI/comparisonFMU``
     - point kinetics, external reactivity from an FMU
     - total power and reactivity at the end of the transient
     - the same transient with the reactivity given in *nuclearData*
       instead of the FMU
   * - ``fmuCases/2D_PKCoupleFMI/PIDcontrol``
     - point kinetics, reactivity from a PID controller in an FMU
     - total power and reactivity at the end of the transient
     - values in the script

The two FMU cases run only when GeN-Foam is built with FMU4FOAM and
``Alltest`` is called with its FMU option. ``3D_KIWI-B-4E``,
``3D_NTPfuelAssembly`` and ``Godiva_SN`` take several hours each and are left
out by ``Alltest --quick``.

-------------------------------------------------------------------------------

Comparisons with measurements
-----------------------------

* ``verificationAndValidation/validation/thermalHydraulics/2D_FFTF``: the
  LOFWOS-13 test of the FFTF with the gas expansion modules
  (:ref:`Radman et al., 2022 <RADMAN2022108891>`), a validation case run by
  ``./Alltest --release``: the total power, the net reactivity and the
  primary mass flow are compared with the measurements at eight times in
  the first 280 s of the test, with bands of 20 %, 0.25 $ and 15 % (see
  :ref:`userguide_thermalhydraulics_verification`). The point-kinetics
  transient of the case is also checked against stored values by the long
  regression cases ``fftfBlock``, ``fftfGEM`` and ``fftfGEMRestart``.
* ``reactorCases/3D_KIWI-B-4E``: axial distributions of temperature,
  velocity, pressure, power density and hydrogen density, and the fuel
  temperature field, compared in the tutorial page with the experimental
  values of the reference cited there.

These comparisons are plots of the tutorials; ``Alltest`` does not check
them.

-------------------------------------------------------------------------------

Checks quoted in this guide
---------------------------

* ``albedoSP3`` on a bare one-group slab: :math:`k_\mathrm{eff}` compared
  with the analytical value, +18 pcm (diffusion) and +26 pcm (SP3) with 15
  cells, decreasing as the square of the cell size
  (:ref:`userguide_neutronics_initialAndBC`).
* SP3 transients compared with diffusion on a one-group reflected slab after
  a reactivity step (:ref:`userguide_neutronics_limitations`).
* Liquid-fuel precursors in the 2D_MSFR steady state: decays equal to the
  production within :math:`10^{-5}` in every group, no negative cell
  (:ref:`userguide_neutronics_formulation`).
* SN on a 2-D mesh with four octants compared with the eight octants: the
  same results at round-off once the iterations converge
  (:ref:`userguide_neutronics_subsolvers`).

-------------------------------------------------------------------------------

Not covered by a test
---------------------

* Liquid fuel in the spatial solvers: one verification case with a
  prescribed plug flow and the tutorial ``2D_MSFR``; no case with precursor
  diffusion or with a flow computed by a fluid region, other than that
  tutorial.
* SN and SP3 transients: one verification case each (an infinite medium and
  a bare slab after a reactivity step), no tutorial.
* Control-rod motion (*CRmove*): only the exercise
  ``guidedCases/ESFRWorkshop/3D_Small_PLOF/transient`` moves a rod, and the
  workshop exercises have no ``Alltest``.
* The adjustment of discontinuity factors (``adjustDiscFactors true``): no
  tutorial.

See :ref:`userguide_neutronics_limitations`.
