.. _hydrogenTransport:

Hydrogen Transport
==================

Hydrogen uptake and redistribution in Zircaloy cladding is a key degradation mechanism in
light-water reactor fuel rods. During irradiation, hydrogen from the coolant or from
waterside corrosion diffuses into the cladding and partitions between a dissolved phase
(H\ :sub:`ss` — solid solution) and a precipitated hydride phase (H\ :sub:`δ`). The balance
between these two phases is governed by the terminal solid solubility (TSS) for dissolution
(TSSd) and for precipitation (TSSp). Hydride precipitation embrittles the cladding and,
under mechanical loading, hydrides can reorient from the circumferential to the radial
direction, further reducing ductility.

OFFBEAT implements four hydrogen transport solvers of increasing complexity:

* ``HSolverEq`` — instantaneous local equilibrium; the total hydrogen is partitioned between
  dissolved and hydride phases using TSSd at each time step. No kinetics.
* ``HSolverOneTSS`` — same as ``HSolverEq`` but uses a single unified TSS curve for both
  precipitation and dissolution (no hysteresis).
* ``HSolver`` — adds a kinetic parameter to tune the rate of hydride formation and
  dissolution relative to the diffusion time scale.
* ``HNGD`` — Non-equilibrium Grain Boundary Diffusion model. Resolves grain-boundary kinetics
  for hydride nucleation and growth. Optionally includes stress-driven diffusion (chemical
  potential term proportional to the hydrostatic stress gradient).

All four solvers share a common base class (``hydrogenTransportSolver``) that handles:

* solving the diffusion equation for total hydrogen concentration :math:`C_{\text{tot}}`;
* reading the zone-level TSSd and TSSp sub-models from the ``materials`` sub-dict;
* instantiating the hydrogen diffusion coefficient model;
* computing the hydride volume fraction field and (optionally) hydride reorientation.

-------------------------------------------------------------------------------

Sub-model families
------------------

**Hydrogen diffusion coefficient** (``HDiffusionCoefficientModel``) provides :math:`D_H(T)`.
Selected via the ``HDiffusionCoefficientModel`` keyword in ``HSolverOptions`` (default:
``HDiffusionCoefficientBison``). Available implementations include Bison, Kammenzind, Kearns,
Mallet, and a generic user-defined Arrhenius model.

**TSSd models** (``TSSdModel``) provide the terminal solid solubility for dissolution.
Configured per zone inside the ``materials`` sub-dict of ``HSolverOptions``. Available
correlations: Bison, Kammenzind, McMinn, Generic (user-defined Arrhenius), and several
liner-specific variants.

**TSSp models** (``TSSpModel``) provide the terminal solid solubility for precipitation.
Same configuration pattern as TSSd. Used by ``HSolver`` and ``HSolverEq`` only (which
distinguish between precipitation and dissolution hysteresis); ``HSolverOneTSS`` uses TSSd
for both.

**Hydride reorientation** (``hydrideReorientationModel``) redistributes the hydride phase
from circumferential to radial orientation when the applied hoop stress exceeds a threshold.
Currently the Desquines correlation is implemented.

-------------------------------------------------------------------------------

Configuration
-------------

All hydrogen solvers share the same ``HSolverOptions`` dict:

.. code-block:: cpp

   elementTransport
   {
       type byList;
       solvers ( HSolver );
       HSolverOptions
       {
           // Heat of transport (J/mol). Default: 25500.
           Q*  25500;

           // Hydrogen diffusion coefficient model. Default: HDiffusionCoefficientBison.
           HDiffusionCoefficientModel  Kammenzind;

           // Zone-level TSSd and TSSp models (required for each active cellZone).
           materials
           {
               cladding
               {
                   TSSd { type Kammenzind; }
                   TSSp { type Kammenzind; }
               }
           }

           // HSolver-specific: kinetic parameter (0 = instantaneous equilibrium).
           kineticParameter  0;
       }
   }

For ``HNGD``, add the stress-driven diffusion options:

.. code-block:: cpp

   elementTransport
   {
       type byList;
       solvers ( HNGD );
       HSolverOptions
       {
           Q*  25500;
           HDiffusionCoefficientModel  Kammenzind;
           materials
           {
               cladding
               {
                   TSSd { type Kammenzind; }
               }
           }

           // HNGD-specific: activate stress-driven diffusion.
           stressDrivenDiffusion  true;
           V_H                    1.67e-6;  // partial molar volume (m³/mol)
       }
   }

``HSolverEq`` and ``HSolverOneTSS`` use the same ``HSolverOptions`` structure but do not
read ``kineticParameter`` or ``stressDrivenDiffusion``.

-------------------------------------------------------------------------------

Class Reference
---------------

**Hydrogen transport solvers**

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/*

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
