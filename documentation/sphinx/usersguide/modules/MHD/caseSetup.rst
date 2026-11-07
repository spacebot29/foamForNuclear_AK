.. _usersguide_MHD_caseSetup:

Solvers and case set-up
=======================

This page describes the region solvers and the input of an MHD fluid region.
The electrical wall conditions are described in
:ref:`usersguide_MHD_wallTreatments`, and the coupling with solid wall
regions in :ref:`usersguide_MHD_multiRegion`.

-------------------------------------------------------------------------------

.. rubric:: Region solvers

The solvers are selected in ``system/regionsDict``, as any other region
solver of GeN-Foam (see :ref:`Achieving coupled solutions <couplingGF>`):

.. code-block:: cpp

   regionSolvers
   {
       Level_0
       {
           fluidRegion     onePhaseMHD;
       }
   }

   mappings
   {
       fluidRegion
       {
       }
   }

The classes of the module are documented on the following pages:

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../cppapi/generated/modules/MHD/onePhaseMHD/*
   ../../../cppapi/generated/modules/MHD/electricalConduction/*
   ../../../cppapi/generated/modules/MHD/include/**

-------------------------------------------------------------------------------

.. rubric:: Fields

Besides ``U``, ``p_rgh``, ``p`` and ``T``, an MHD fluid region needs two
fields in ``0/<region>/``:

* ``Pot``, the electric potential, with dimensions ``[1 2 -3 0 0 -1 0]``
  (V). Its wall conditions set the electrical behaviour of the walls.
* ``B0``, the imposed magnetic field, with dimensions ``[1 0 -2 0 0 -1 0]``
  (T). It is read once and not solved. Its boundary values are used on the
  boundary faces: give the physical field there (e.g. ``fixedValue`` with
  the internal value for a uniform field).

.. code-block:: cpp

   // 0/fluidRegion/Pot of 2D_HuntFlow (Hunt's flow: periodic duct, insulating
   // side walls, perfectly conducting Hartmann walls at zero potential)
   dimensions      [1 2 -3 0 0 -1 0];

   internalField   uniform 0;

   boundaryField
   {
       "(inlet|outlet)"
       {
           type            cyclic;
       }
       vertical_walls
       {
           type            zeroGradient;
       }
       horizontal_walls
       {
           type            fixedValue;
           value           uniform 0;
       }
   }

The solver writes ``Jc`` (cell-centre current density, A/m²), ``divJ``
(divergence of the face currents, A/m³) and ``lorentz`` (Lorentz force,
N/m³) in addition to the usual fields.

-------------------------------------------------------------------------------

.. rubric:: Material properties

The liquid metal is described by any ``fluidThermo`` model in
``constant/<region>/thermophysicalProperties``. Polynomial properties
(``icoPolynomial``, ``hPolynomial``, ``polynomial``) allow a
temperature-dependent density for buoyancy. The tutorial uses constant PbLi
properties:

.. code-block:: cpp

   thermoType
   {
       type            heRhoThermo;
       mixture         pureMixture;
       transport       polynomial;
       thermo          hPolynomial;
       equationOfState icoPolynomial;
       specie          specie;
       energy          sensibleEnthalpy;
   }

   mixture
   {
       specie
       {
           molWeight       207;
       }
       equationOfState
       {
           rhoCoeffs<8>    (9402 0 0 0 0 0 0 0);
       }
       thermodynamics
       {
           CpCoeffs<8>     (192.45 0 0 0 0 0 0 0);
           Hf              0;
           Sf              0;
       }
       transport
       {
           muCoeffs<8>     (0.0018 0 0 0 0 0 0 0);
           kappaCoeffs<8>  (14.5 0 0 0 0 0 0 0);
       }
   }

The electrical conductivity is given separately, in
``constant/<region>/sigmaProperties`` (:ref:`sigmaModel <sigmaModel>`):

.. code-block:: cpp

   sigmaCoeffs     (7.89e5);    // 1 to 8 coefficients a_0, a_1, ... [S/m]

``turbulenceProperties`` should select ``simulationType laminar``: the module
is verified for laminar flow only (:ref:`usersguide_MHD_limitations`).

-------------------------------------------------------------------------------

.. rubric:: Solution controls

``system/<region>/fvSolution`` needs:

* solver entries for ``Pot`` and ``PotFinal`` (``PotFinal`` is used in the
  last outer iteration, and in the further sweeps of a coupling loop with
  ``tightPotentialCoupling``), besides ``p_rgh``, ``p_rghFinal`` and
  ``"rho.*"``; ``U`` and ``UFinal`` if ``momentumPredictor`` is on, and ``h``
  (or ``e``) and the ``Final`` variant if ``solveEnergy`` is on;
* ``PotRefCell`` (or ``PotRefPoint``) and ``PotRefValue`` in the
  sub-dictionary ``onePhaseMHD``, when no potential patch fixes a value, e.g.
  when all walls are ``zeroGradient``, ``thinConductiveWall`` or
  ``integralHartmann``. The potential is then defined only up to a constant,
  and the solver stops with a message that says so if they are missing.

Everything else is optional:

* ``PIMPLE/solveEnergy``, default ``false``: without the key the energy
  equation is not solved, and the solver says so at start-up;
* the sub-dictionary ``onePhaseMHD`` itself. Besides the potential reference
  it holds the switches ``tightPotentialCoupling``
  (:ref:`usersguide_MHD_multiRegion`), ``allowThinWallCorners``
  (:ref:`usersguide_MHD_wallTreatments`) and ``nonOrthCurrentRelaxation``
  (:ref:`usersguide_MHD_numerics`), all with defaults.

The potential equation is not under-relaxed: entries of
``relaxationFactors/equations`` that match ``Pot`` or ``PotFinal`` are
ignored, with a warning at start-up (:ref:`usersguide_MHD_numerics`). The solver registers ``p_rgh`` and
``Pot`` as flux-required, so ``fvSchemes`` needs no ``fluxRequired`` entry
for them. The pressure reference (``pRefCell``, ``pRefValue`` in ``PIMPLE``)
follows the usual OpenFOAM rule. All keys are listed on the
:ref:`onePhaseMHD <onePhaseMHD>` page; recommended settings are given in
:ref:`usersguide_MHD_numerics`.

.. note::

   **Pressure level.** In fully developed duct flow :math:`p_{rgh}` is nearly
   uniform over the cross-section. At a level of :math:`10^5` Pa its
   normalised residual is then dominated by round-off, and ``GAMG`` stops at
   its iteration limit: in a periodic test of ``2D_HuntFlow``, all 544
   :math:`p_{rgh}` solves took 1000 iterations, against at most 52 with the
   level at 0. When the density does not depend on the pressure (e.g.
   ``icoPolynomial``), the level is arbitrary: use ``pRefValue 0``, as the
   tutorials do.

-------------------------------------------------------------------------------

.. rubric:: Driving the flow

Two set-ups are common for duct flows:

* **Periodic (fully developed flow).** The inlet and outlet are a ``cyclic``
  pair and the flow rate is imposed by the ``meanVelocityForce`` fvOption.
  The pressure gradient is printed in the log at every time step. This is the
  set-up of the verification cases and of the tutorials ``2D_HuntFlow``,
  ``2D_HuntFlowExplicitWalls`` and ``2D_HuntFlowHeatedWalls``.
* **Inlet and outlet**, e.g. ``flowRateInletVelocity`` at the inlet with
  ``fixedFluxPressure`` for :math:`p_{rgh}`, and a fixed pressure at the
  outlet. On a duct one cell long this biases the pressure drop computed
  from the inlet and outlet pressures. In the October 2026 tests, the flow
  rate at a given pressure drop was +1 % too high at :math:`c = 0.01` and
  +11 to +13 % at :math:`c = 0.1`; with perfectly conducting Hartmann walls
  (the mesh and settings of ``2D_HuntFlow``) the pressure-drop coefficient
  was 22 % too low. In a long domain the bias stays near the inlet: measure
  the pressure drop between interior planes.

.. code-block:: cpp

   // system/fluidRegion/fvOptions: mean velocity of 0.01 m/s along z
   momentumSource
   {
       type            meanVelocityForce;
       active          yes;
       meanVelocityForceCoeffs
       {
           selectionMode   all;
           fields          (U);
           Ubar            (0 0 0.01);
           relaxation      1.0;
       }
   }

.. note::

   In OpenFOAM v2606, ``meanVelocityForce`` writes its pressure gradient to
   ``<time>/<region>/uniform`` but reads it from ``<time>/uniform``
   (``meanVelocityForce.C``): the two are the same folder only for the
   default region (``region0``), so the option is affected in a named region
   of any solver. In GeN-Foam, where every region has its own folder, a
   restart therefore starts from a zero gradient (log: ``Initial pressure
   gradient = 0``).
   With ``relaxation 1``, as above, the first pressure correction restores
   it: ``2D_HuntFlow`` restarted from 10 s gave, at the end of each of the
   next 10 time steps, the same gradient as the uninterrupted run, to all
   printed digits. With a smaller relaxation, copy the file
   ``<time>/<region>/uniform/<name>Properties`` (``<name>`` is the name of
   the fvOption, ``momentumSource`` above) to ``<time>/uniform/`` before
   restarting: the solver then reads it (log: ``Reading pressure gradient
   from file``).

-------------------------------------------------------------------------------

.. rubric:: Monitoring

* The log prints ``Total current divergence error``, the sum over the cells
  of :math:`|\mathrm{divJ}|/\sigma` without volume weighting. It is dominated
  by small cells; normalise it (e.g. with the total current in a cross
  section) before quoting it. It measures only the residual of the potential
  solution, plus the reference-cell term
  (:ref:`usersguide_MHD_formulation`), and does not reveal inconsistent
  boundary conditions; the pressure drop or flow rate and the initial
  residual of ``Pot`` do.
* Check the initial residual of ``Pot`` and the change of the pressure
  gradient (periodic set-up) or of the pressure drop between interior planes
  over the last part of the run.
* ``Jc``, ``divJ`` and ``lorentz`` are written for post-processing.

-------------------------------------------------------------------------------

.. rubric:: Restart

``Pot``, ``U``, ``p_rgh`` and ``T`` restart as usual.
``thinConductiveWall``, ``integralHartmann`` and ``electricallyCoupledMixed``
write their state and read it back. The thin-wall conditions write their
wall-normal gradient (``refGradient``); it gives the boundary values of
``Pot`` until the first potential solution, whose matrix does not use it.
