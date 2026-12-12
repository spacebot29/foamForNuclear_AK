.. _usersguide_modules_neutronics:

Neutronics
==========

The neutronics module of foamForNuclear computes the neutron flux and the power
of a reactor, in eigenvalue (steady-state) or transient mode, on a mesh region
of its own. It provides the power density to the thermal-hydraulics and
thermo-mechanics regions and receives from them the temperatures and the
coolant density, which change the cross-sections (spatial solvers) or the
reactivity (point kinetics), and the displacement, which changes the
cross-sections and deforms the mesh of the spatial solvers.

The module provides five region solvers:

* ``diffusionNeutronics``: multigroup diffusion with discontinuity factors;
* ``SP3Neutronics``: simplified P3;
* ``SNNeutronics``: discrete ordinates;
* ``adjointDiffusionNeutronics``: adjoint multigroup diffusion (eigenvalue
  only);
* ``pointKinetics``: point kinetics with reactivity feedback (transient only).

The four spatial solvers interpolate few-group cross-sections between
reference and perturbed states as functions of the coupling fields; point
kinetics uses reactivity coefficients. All solvers support liquid fuel, with
precursors transported by the fuel velocity. The solvers run inside GeN-Foam
and are selected per region in ``system/regionsDict``, alone or in a coupling
loop with other regions (:ref:`Achieving coupled solutions <couplingGF>`).
The module is based on OpenFOAM®.

.. warning::

   This guide assumes that the user knows how to set up GeN-Foam
   multi-region cases. Several options have known defects in this version:
   read :ref:`userguide_neutronics_limitations` before relying on an option
   that no tutorial uses.

For a case prepared for an earlier version, read
:ref:`userguide_neutronics_changes`.

-------------------------------------------------------------------------------

.. rubric:: Capabilities of the solvers

.. list-table::
   :widths: 22 16 16 16 16 14
   :header-rows: 1

   * - Feature
     - diffusion
     - SP3
     - SN
     - adjoint
     - point kinetics
   * - Eigenvalue mode
     - yes
     - yes
     - yes
     - yes
     - no
   * - Transient mode
     - yes
     - yes
     - not tested
     - no
     - yes
   * - Liquid fuel
     - yes
     - yes
     - yes
     - diverges (b)
     - yes
   * - External source
     - yes
     - no
     - no
     - no
     - solid fuel
   * - Cross-section interpolation (*nuclearData* states)
     - yes
     - yes
     - yes
     - yes
     - no: reactivity coefficients
   * - Discontinuity factors
     - yes
     - yes
     - no
     - yes
     - \-
   * - Control-rod motion (*CRmove*)
     - yes
     - yes
     - yes
     - yes
     - no: driveline reactivity map
   * - Boundary condition ``albedoSP3``
     - yes
     - yes
     - no
     - yes
     - \-
   * - Anisotropic scattering
     - no
     - no
     - up to P7
     - no
     - \-
   * - Acceleration options
     - integral and implicit predictors, Aitken
     - integral and implicit predictors (a), Aitken
     - Aitken on :math:`k_\mathrm{eff}`
     - none
     - \-
   * - Mesh deformation
     - yes
     - yes
     - yes
     - yes
     - no
   * - Required fields
     - ``defaultFlux``
     - ``defaultFlux``, ``defaultFlux2``
     - ``defaultFlux``
     - ``adjointDefaultFlux``
     - none

Known defects behind the marks: (a) the implicit predictor gives SP3
transients a wrong starting flux; (b) the iterations of the adjoint diverge
with liquid fuel in the only case tested.

-------------------------------------------------------------------------------

.. rubric:: Input files

``<region>`` is the name of the neutronics region (``neutroRegion`` in the
tutorials).

.. list-table::
   :widths: 34 20 46
   :header-rows: 1

   * - File
     - Required
     - Content
   * - ``constant/<region>/neutronicsProperties``
     - yes
     - mode (eigenvalue, transient, liquid fuel, external source) and
       cross-section options (:ref:`page <userguide_neutronics_neutronicsProperties>`)
   * - ``constant/<region>/nuclearData``
     - yes
     - spatial solvers: cross-sections per zone and state
       (:ref:`page <userguide_neutronics_nuclearData>`); point kinetics:
       kinetic parameters and feedback coefficients
       (:ref:`page <userguide_neutronics_pointKinetics>`)
   * - ``<time>/uniform/reactorState``
     - point kinetics (``power``)
     - ``keff``, ``power`` and the point-kinetics state
       (:ref:`page <neutronics_the-reactorstate-dictionary>`)
   * - ``constant/<region>/externalSource``
     - no
     - parameters of the external source
       (:ref:`page <userguide_neutronics_externalSource>`)
   * - ``constant/<region>/quadratureSet``
     - SN
     - directions and weights (:ref:`page <userguide_neutronics_quadratureSet>`)
   * - ``constant/<region>/CRmove``
     - no
     - control-rod motion (:ref:`page <userguide_neutronics_crmove>`)
   * - ``0/<region>/defaultFlux`` and other fields
     - see the page
     - initial and boundary conditions
       (:ref:`page <userguide_neutronics_initialAndBC>`)
   * - ``system/<region>/fvSolution``
     - yes
     - linear solvers and sub-dictionary ``neutronTransport``
       (:ref:`page <userguide_neutronics_numerics>`)
   * - ``system/<region>/fvSchemes``
     - yes
     - discretisation schemes (:ref:`page <userguide_neutronics_numerics>`)
   * - ``system/regionsDict``
     - yes
     - solver selection, mappings, mesh deformation
       (:ref:`page <userguide_neutronics_coupling>`)
   * - ``system/controlDict``
     - yes
     - ``maxDeltaT``, ``maxPowerVariation``
       (:ref:`page <userguide_neutronics_numerics>`)

-------------------------------------------------------------------------------

.. rubric:: Tutorials

* ``guidedCases/1_reactorSlab_1D_1Gr_neutronicDiffusion`` and
  ``guidedCases/2_reactorSlabReflected_1D_1Gr_neutronicDiffusion``: one-group
  diffusion eigenvalue problems for a bare and a reflected slab.
* ``reactorCases/3D_SmallESFR``: diffusion, eigenvalue, coupled with
  thermal-hydraulics and thermo-mechanics; cross-sections interpolated in
  fuel and cladding temperature, coolant density, axial and radial expansion;
  mesh deformation.
* ``reactorCases/2D_MSFR``: liquid-fuel fast reactor, diffusion eigenvalue
  calculation and transient with precursor transport.
* ``reactorCases/3D_NTPfuelAssembly``: diffusion coupled with the
  thermal-hydraulics of a hydrogen-cooled fuel assembly.
* ``reactorCases/3D_KIWI-B-4E``: SP3 eigenvalue calculation of a full core
  with cross-sections from OpenMC, followed by a point-kinetics transient.
* ``reactorCases/Godiva_SN``: SN eigenvalue calculation of a bare metal
  sphere.
* ``featureCases/2D_externalSourceDiffusion``: diffusion with an external
  source (fixed-source iterations).
* ``featureCases/2D_onePhaseAndPointKineticsCoupling``: diffusion steady state
  followed by a point-kinetics transient with feedback and driveline
  expansion.
* ``featureCases/2D_onePhaseAndSubcriticalPointKineticsCoupling``:
  point kinetics of a subcritical system with external source.
* ``reactorCases/2D_FFTF``: point-kinetics transients of the FFTF with gas
  expansion modules, compared with measurements
  (:ref:`Radman et al., 2022 <RADMAN2022108891>`).
* ``reactorCases/1D_MSR_pointKinetics`` and
  ``reactorCases/1D_thermalMSR_pointKinetics``: liquid-fuel point kinetics in
  a fuel loop, fast and graphite-moderated.
* ``fmuCases/2D_PKCoupleFMI``: point kinetics with external reactivity from an
  FMU.

These tutorials are in the regression lists of ``tutorials/Alltest``. Their
pages are in :ref:`the tutorials section <tutorials_list>`.

-------------------------------------------------------------------------------

.. rubric:: References

The solvers are described in :ref:`Fiorina et al. (2015) <FIORINA201524>`
(GeN-Foam), :ref:`Fiorina et al. (2016) <FIORINA2016212>` (diffusion and
discontinuity factors), :ref:`Fiorina et al. (2017) <FIORINA2017419>` (SP3),
:ref:`Radman et al. (2022) <RADMAN2022108891>` (point kinetics),
:ref:`Mattioli et al. (2021) <MATTIOLI>` (point kinetics with liquid fuel) and
:ref:`Guilbaud et al. (2024) <GUILBAUD202310490>` (subcritical point
kinetics).

-------------------------------------------------------------------------------

.. rubric:: Trade marks

OPENFOAM® is a registered trade mark of OpenCFD Limited, producer and
distributor of the OpenFOAM software via www.openfoam.com. This offering is
not approved or endorsed by OpenCFD Limited, producer and distributor of the
OpenFOAM software via www.openfoam.com, and owner of the OPENFOAM® and
OpenCFD® trade marks.

-------------------------------------------------------------------------------

.. toctree::
   :numbered:
   :maxdepth: 1
   :caption: Contents

   formulation
   neutronicsSolvers
   neutronicsProperties
   nuclearData
   pointKinetics
   reactorState
   externalSource
   quadratureSet
   CRMove
   initialAndBC
   coupling
   discretizationSolution
   verification
   limitations
   changes
   tipsAndTricks
