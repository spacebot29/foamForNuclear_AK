.. _hydrogenTransport:

Hydrogen Transport
==================

Zircaloy cladding picks up part of the hydrogen released by waterside
corrosion. Inside the cladding the hydrogen is either dissolved in the metal
(``Css``, hydrogen in solid solution) or precipitated as zirconium hydrides
(``Cpp``); both are in wt.ppm and ``Ctot = Css + Cpp``. Dissolved hydrogen
diffuses, and it also moves toward colder regions (thermal diffusion, or Soret
effect, with heat of transport Q*). Where the dissolved hydrogen exceeds the
terminal solid solubility for precipitation (TSSp) hydrides form; where it falls
below the solubility for dissolution (TSSd) they dissolve. Hydrides make the
cladding brittle, and more so when they are oriented radially, which happens
when they precipitate under a tensile hoop stress.

OFFBEAT solves this with the ``HNGD`` solver (hydride nucleation, growth and
dissolution; Passelaigue et al., J. Nucl. Mater. 544 (2021) 152683). In each
time step it:

#. evaluates TSSd and TSSp in each cellZone with hydrogen;
#. solves the transport equation of ``Css`` (diffusion, thermal diffusion and,
   optionally, stress-driven diffusion) coupled with the rate of hydride
   nucleation, growth and dissolution, and updates ``Cpp``;
#. if selected, updates the radial fraction of the hydrides (reorientation).

-------------------------------------------------------------------------------

.. rubric:: Selection in ``solverDict``

.. code-block:: cpp

   elementTransport
   {
       type        byList;
       solvers     ( HNGD );

       HSolverOptions
       {
           // Heat of transport (J/mol). Default 25500.
           Q*      25500;

           // Default Bison
           diffusionCoefficient
           {
               type    Kammenzind;
           }

           // One entry per cellZone with hydrogen; TSSd and TSSp default Bison
           materials
           {
               cladding
               {
                   TSSd { type Kammenzind; }
                   TSSp { type Kammenzind; }

                   // Optional: initial total hydrogen (wt.ppm)
                   initialHydrogen  10;
               }
           }

           // Optional: hydrostatic-stress-driven diffusion (needs sigmaHyd)
           stressDrivenDiffusion   false;

           // Optional: radial hydride fraction (needs cylindricalStress on)
           hydrideReorientation
           {
               type    Desquines;
           }
       }
   }

The full list of options of each model is in its class reference page below.
The old keywords (``HDiffusionCoefficientModel <name>;``,
``hydrideReorientationModel <name>;``) are still accepted with a deprecation
warning.

-------------------------------------------------------------------------------

.. rubric:: Sub-models

* **Diffusion coefficient** (``diffusionCoefficient``): ``Bison``,
  ``Kammenzind``, ``Kearns``, ``Mallet`` or ``Generic`` (user Arrhenius law).
  ``effectiveDiffusionCoefficient true`` reduces it by the hydride volume
  fraction.
* **TSSd and TSSp** (per cellZone): ``Bison``, ``Kammenzind``, ``McMinn``,
  ``UneZr2``, ``UneZrLiner``, ``DXD4Liner`` and ``Generic`` for both;
  ``Merlino`` for TSSd, ``MerlinoExp`` and ``MerlinoValue`` for TSSp.
* **Hydride reorientation** (``hydrideReorientation``): ``Desquines``. The
  hydrides precipitated in a time step become radial in the fraction
  (σ\ :sub:`θθ` − σ\ :sub:`0`)/(σ\ :sub:`100` − σ\ :sub:`0`), clipped to
  [0, 1], with thresholds that depend on Ctot and on the temperature;
  dissolving hydrides keep the radial fraction. The hoop stress comes from the
  field ``sigmaCyl``, so ``cylindricalStress on;`` is needed in
  ``mechanicsSolver`` (cylinder axis along z through the origin). Outputs:
  ``radialHydrides`` (wt.ppm) and ``fracRHy`` (radial fraction). Without the
  ``hydrideReorientation`` entry no reorientation is computed.

-------------------------------------------------------------------------------

.. rubric:: Initial and boundary conditions

* Initial hydrogen: give ``initialHydrogen`` (wt.ppm) in the cellZone entries
  of ``materials``, or the fields ``0/Css`` and ``0/Cpp``, or only ``0/Ctot``.
  With ``initialHydrogen`` or ``0/Ctot`` the hydrogen is split at the first
  time step as ``Css = min(Ctot, TSSd)`` and ``Cpp = Ctot − Css``. The fields
  win: ``initialHydrogen`` is used only where the fields hold no hydrogen in
  that cellZone, so a restart keeps its fields. ``0/Css`` is still needed for
  the boundary conditions.
* Cells outside the cellZones of ``materials`` (e.g. the fuel) keep
  ``Css = Cpp = 0``, whatever the initial fields hold. A cellZone with hydrogen
  must not share faces with one without.
* ``Css`` boundaries: ``hydrogenIngress`` with an imposed ingress flux
  ``ingressRate`` (wt.ppm m/s; default ``uniform 0`` closes the boundary), or
  ``oxidePickupFraction`` on a corroding patch, where the ingress comes from the
  oxide growth rate and the pickup fraction (``pickupFraction``, default 0.15;
  needs the :ref:`corrosion model <usersguide_corrosion>`).
* ``Cpp`` and ``Ctot``: ``zeroGradient``.

-------------------------------------------------------------------------------

.. rubric:: Numerical settings

* ``fvSolution``: solver entries for ``Css`` and ``Cpp`` (e.g. ``PBiCGStab``
  for ``Css``, ``PCG`` for ``Cpp``); the Python API adds these two entries
  when ``HNGD`` is selected. In ``stressAnalysis``, ``Css`` and
  ``relCss`` set the convergence tolerances of the inner iterations (default
  1e-6) and ``nCorrectors`` (or ``nCorrectors { Css N; }``) their maximum
  number.
* ``controlDict``: ``maxConcentrationChange`` (wt.ppm) limits the time step
  through the largest change of ``Css`` or ``Cpp`` in a step.
* For a very large time step, a cell cannot dissolve more hydrides than it
  holds: where ``Cpp`` would become negative, all its hydrides dissolve in
  that step and the step is solved again (see the ``hydrideOvershoot``
  verification case).

-------------------------------------------------------------------------------

.. rubric:: Verification

The cases in ``tutorials/offbeat/Verification/hydrogenTransport`` cover
heating and cooling cycles, the Sawatzky thermal-gradient problem, the Lacroix
experiment, hydrogen ingress and pickup from corrosion, the dissolution limiter
and hydride reorientation; see :ref:`offbeat_verification`.

-------------------------------------------------------------------------------

Class Reference
---------------

**Hydrogen transport solvers**

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/*

**Boundary conditions for Css**

* :doc:`hydrogenIngress <../../../../../../cppapi/generated/offbeatLib/fvPatchFields/zeroCurrent/hydrogenIngressFvPatchScalarField>`
* :doc:`oxidePickupFraction <../../../../../../cppapi/generated/offbeatLib/fvPatchFields/zeroCurrent/oxidePickupFractionFvPatchScalarField>`

**Hydrogen diffusion coefficient models**

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/*

**TSSd models**

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/*

**TSSp models**

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/*

**Hydride reorientation models**

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/hydrideReorientationModel/*
