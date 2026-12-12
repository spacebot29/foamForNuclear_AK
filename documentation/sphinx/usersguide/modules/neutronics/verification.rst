.. _userguide_neutronics_verification:

Verification
============

This page lists the tests of the neutronics solvers that come with the code:
the ``Alltest`` scripts of the tutorials, the comparisons with measurements in
the tutorial pages, and the checks quoted in this guide. What has no test is
listed at the end.

-------------------------------------------------------------------------------

Regression tests
----------------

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
     - 1, the analytical value for the critical length of the slab
       (relative tolerance :math:`10^{-5}`)
   * - ``guidedCases/2_reactorSlabReflected_1D_1Gr_neutronicDiffusion``
     - diffusion, eigenvalue, one group, reflected slab
     - :math:`k_\mathrm{eff}`
     - 1, the analytical value for the critical slab (relative tolerance
       :math:`5 \times 10^{-5}`)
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
   * - ``reactorCases/2D_FFTF``
     - point kinetics with feedback, driveline and GEM
     - reactivity of the Doppler, cladding, coolant density, structure,
       driveline and GEM terms, and total power, at the end of the transient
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
``Alltest`` is called with its FMU option. ``2D_FFTF``, ``3D_KIWI-B-4E``,
``3D_NTPfuelAssembly`` and ``Godiva_SN`` take several hours each and are left
out by ``Alltest --quick``.

-------------------------------------------------------------------------------

Comparisons with measurements
-----------------------------

* ``reactorCases/2D_FFTF``: the LOFWOS-13 test of the FFTF with the gas
  expansion modules; the evolution of power, mass flows, bulk temperatures
  and reactivity contributions, plotted in the tutorial page with the
  measured values where they exist
  (:ref:`Radman et al., 2022 <RADMAN2022108891>`).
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

* The adjoint solver: no tutorial, and with liquid fuel it does not
  converge.
* SN transients and SP3 transients: no tutorial.
* Control-rod motion (*CRmove*): only the exercise
  ``guidedCases/ESFRWorkshop/3D_Small_PLOF/transient`` moves a rod, and the
  workshop exercises have no ``Alltest``.
* The adjustment of discontinuity factors (``adjustDiscFactors true``): no
  tutorial.

See :ref:`userguide_neutronics_limitations`.
