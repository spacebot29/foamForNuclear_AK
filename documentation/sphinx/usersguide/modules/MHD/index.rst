.. _usersguide_MHD:

Magnetohydrodynamics (MHD)
==========================

The ``MHD`` module of foamForNuclear computes the flow and the heat transfer
of an electrically conducting liquid in an imposed magnetic field. It was
developed for the liquid-metal (PbLi) breeding blankets of fusion reactors,
where the magnetic field confines the plasma and the Lorentz force dominates
the flow of the liquid metal.

The module uses the *inductionless* approximation. The magnetic field is the
imposed field :math:`\mathbf{B}_0`; the field induced by the currents in the
liquid is neglected. The electric currents follow from Ohm's law and from an
equation for the electric potential. The Lorentz force and the Joule heating
then enter the momentum and energy equations of a buoyant, variable-density
PIMPLE solver.

The module provides:

* :ref:`onePhaseMHD <onePhaseMHD>`, a region solver for the liquid metal;
* :ref:`electricalConduction <electricalConduction>`, a region solver for
  charge conservation in solid walls; the heat conduction (and mechanics) of
  a heated wall is solved by ``extendedThermoMechanics`` in a second region
  on the same mesh;
* :ref:`sigmaModel <sigmaModel>`, the electrical conductivity as a polynomial
  of temperature, used by both solvers;
* three boundary conditions for the electric potential:
  :ref:`thinConductiveWall <thinConductiveWallFvPatchField>` (thin conducting
  wall), :ref:`integralHartmann <integralHartmannFvPatchField>` (thin wall
  plus unresolved Hartmann layer) and
  :ref:`electricallyCoupledMixed <electricallyCoupledMixedFvPatchScalarField>`
  (fluid-solid interface).

The solvers run inside GeN-Foam. They are selected per region in
``system/regionsDict``, alone or in a coupling loop with other regions (see
:ref:`Achieving coupled solutions <couplingGF>`). MHD cases can also be
written with the Python API (:ref:`its MHD page <pythonapi_mhd>`).

.. warning::

   This guide assumes that the user knows how to set up OpenFOAM and GeN-Foam
   multi-region cases. MHD cases at fusion-relevant Hartmann numbers are
   expensive and sensitive to the mesh and the time step: read
   :ref:`usersguide_MHD_numerics` and :ref:`usersguide_MHD_limitations`
   before setting up a new case.

-------------------------------------------------------------------------------

.. rubric:: Scope

* Liquid metal, single phase, at low magnetic Reynolds number
  (:math:`\mathrm{Rm} \ll 1`). The model is not valid for plasma transients.
* Imposed magnetic field, constant in time, uniform or varying in space.
* Laminar flow. No MHD turbulence model is implemented; the turbulence
  models of OpenFOAM can be selected but are not validated with a field.
* Buoyancy through a variable density :math:`\rho(p, T)`, Joule heating,
  temperature-dependent properties.
* Conducting walls: explicit solid regions, or thin-wall boundary conditions.
* Steady states are reached by time marching.

The verification covers fully developed duct flows up to Ha = 5000, a
three-dimensional duct flow out of a magnet at Ha = 2900 compared with
measurements (benchmark B2), and a conjugate heat-transfer test; the
thesis also reports a qualitative
comparison with a buoyant MHD experiment up to Ha = 2001. See
:ref:`usersguide_MHD_VnV`.

-------------------------------------------------------------------------------

.. rubric:: Files of an MHD fluid region

The files below are needed in addition to those of a standard GeN-Foam fluid
region. ``<region>`` is the region name.

.. list-table::
   :widths: 35 15 50
   :header-rows: 1

   * - File
     - Required
     - Content
   * - ``0/<region>/Pot``
     - yes
     - Electric potential [V], with the electrical wall conditions
   * - ``0/<region>/B0``
     - yes
     - Imposed magnetic field [T]
   * - ``0/<region>/U``, ``p_rgh``, ``p``, ``T``
     - yes
     - Velocity and thermodynamic state, as for a buoyant solver
   * - ``constant/<region>/sigmaProperties``
     - yes
     - ``sigmaCoeffs``: 1 to 8 coefficients of :math:`\sigma(T)` [S/m]
   * - ``constant/<region>/thermophysicalProperties``
     - yes
     - Any ``fluidThermo`` model, e.g. ``heRhoThermo`` with polynomial
       properties
   * - ``constant/<region>/g`` (and ``hRef``)
     - yes (no)
     - Gravity (reference height)
   * - ``system/<region>/fvSolution``
     - yes
     - Solvers for ``Pot`` and ``PotFinal``; ``PIMPLE/solveEnergy``
       (optional, default ``false``); the optional sub-dictionary
       ``onePhaseMHD`` (potential reference, when needed, and options)
   * - ``system/<region>/fvSchemes``
     - yes
     - Laplacian, gradient and interpolation schemes used by the potential

An explicit conducting wall is an electrical wall region solved by
``electricalConduction``. It needs ``0/<region>/Pot`` and
``constant/<region>/sigmaProperties``; if :math:`\sigma` depends on the
temperature, also ``0/<region>/T`` (mapped from a thermal region) or the
entry ``uniformT``. A heated wall adds a thermal wall region on the same mesh,
solved by ``extendedThermoMechanics``, with ``0/<region>/T``, the heat source
``Q`` and ``constant/<region>/thermoMechanicalProperties``
(:ref:`usersguide_thermoMechanics_mhdWall`). Details:
:ref:`usersguide_MHD_caseSetup` and :ref:`usersguide_MHD_multiRegion`.

-------------------------------------------------------------------------------

.. rubric:: Tutorials

* ``tutorials/featureCases/2D_HuntFlow``
  (:doc:`page <../../tutorials/featureCases/2D_HuntFlow>`): fully developed
  flow of PbLi in a square duct at Ha = 1000, with perfectly conducting
  Hartmann walls and insulating side walls (Hunt's flow). Periodic duct one
  cell long; the pressure-drop coefficient is within 1 % of the analytical
  value.
* ``tutorials/featureCases/2D_HuntFlowExplicitWalls``
  (:doc:`page <../../tutorials/featureCases/2D_HuntFlowExplicitWalls>`): the
  same duct with Hartmann walls of finite conductivity, modelled as an
  ``electricalConduction`` region coupled to the fluid
  (:math:`c = 10^{-3}`; two regions, ``picardLoopNoFluid``, relaxed
  interface potential).
* ``tutorials/featureCases/2D_HuntFlowHeatedWalls``
  (:doc:`page <../../tutorials/featureCases/2D_HuntFlowHeatedWalls>`): the
  same duct with one Hartmann wall heated and the other cooled; the walls
  are an ``extendedThermoMechanics`` region (temperature) and an
  ``electricalConduction`` region (potential, :math:`\sigma_w(T)`) on the
  same mesh (three regions).

All three are regression tests (``Alltest``, in the fast list of
``tutorials/Alltest``; :ref:`usersguide_MHD_VnV`). The Python API writes
the three cases (``pythonapi/tutorials/featureCases``;
:ref:`MHD page of the Python API <pythonapi_mhd>`).

-------------------------------------------------------------------------------

.. rubric:: Credits

The MHD module was developed by Igor Morozov (EPFL) in his MSc thesis at ETH
Zürich (:ref:`Morozov, 2026 <MOROZOV2026>`), with Giovanni Nervi (EPFL), who
integrated it into foamForNuclear. In 2026 Carlo Fiorina (Texas A&M
University) fixed it, prepared it for the merge into the ``develop``
branch, and wrote the wall solver ``electricalConduction``, the
relaxation of the wall coupling and the implicit thin-wall conditions,
whose formulation Giovanni Nervi proposed. See
:ref:`usersguide_MHD_references`.

-------------------------------------------------------------------------------

.. toctree::
   :numbered:
   :maxdepth: 1
   :caption: Contents

   formulation
   caseSetup
   wallTreatments
   multiRegion
   numerics
   verification
   limitations
   references
