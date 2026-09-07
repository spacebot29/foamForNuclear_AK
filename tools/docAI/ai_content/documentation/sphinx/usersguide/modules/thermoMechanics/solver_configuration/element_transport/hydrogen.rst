.. _hydrogenTransport:

Hydrogen Transport
==================

Hydrogen uptake and redistribution in Zircaloy cladding are key degradation mechanisms in
light-water reactor fuel rods. During irradiation, hydrogen from the coolant or from
waterside corrosion diffuses into the cladding and partitions between a dissolved phase
(H\ :sub:`ss` — solid solution) and a precipitated hydride phase (H\ :sub:`δ`). The balance
between these phases is governed by the terminal solid solubility (TSS) for dissolution
(TSSd) and precipitation (TSSp). Hydride precipitation embrittles the cladding. Under
mechanical loading, hydrides can also reorient from the circumferential to the radial
direction, further reducing ductility.

OFFBEAT implements four hydrogen transport solvers of increasing complexity:

* ``HSolverEq`` — assumes instantaneous local equilibrium. At each time step, it partitions
  the total hydrogen between the dissolved and hydride phases using TSSd. It does not model
  kinetics.
* ``HSolverOneTSS`` — is equivalent to ``HSolverEq`` but uses a single unified TSS curve
  for both precipitation and dissolution, with no hysteresis.
* ``HSolver`` — adds a kinetic parameter that controls the rates of hydride formation and
  dissolution relative to the diffusion time scale.
* ``HNGD`` — is a non-equilibrium grain-boundary diffusion model that resolves grain-boundary
  kinetics for hydride nucleation and growth. It can optionally include stress-driven
  diffusion through a chemical-potential term proportional to the hydrostatic stress
  gradient.

All four solvers share a common base class (``hydrogenTransportSolver``), which handles:

* solving the diffusion equation for the total hydrogen concentration
  :math:`C_{\text{tot}}`;
* reading the zone-level TSSd and TSSp sub-models from the ``materials`` sub-dict;
* instantiating the hydrogen diffusion coefficient model; and
* computing the hydride volume-fraction field and, optionally, hydride reorientation.

-------------------------------------------------------------------------------

Sub-model families
------------------

**Hydrogen diffusion coefficient** (``HDiffusionCoefficientModel``) provides
:math:`D_H(T)`. It is selected using the ``HDiffusionCoefficientModel`` keyword in
``HSolverOptions`` (default: ``HDiffusionCoefficientBison``). Available implementations
include Bison, Kammenzind, Kearns, Mallet, and a generic user-defined Arrhenius model.

**TSSd models** (``TSSdModel``) provide the terminal solid solubility for dissolution.
They are configured for each zone inside the ``materials`` sub-dict of
``HSolverOptions``. Available correlations include Bison, Kammenzind, McMinn, Generic
(user-defined Arrhenius), and several liner-specific variants.

**TSSp models** (``TSSpModel``) provide the terminal solid solubility for precipitation.
They use the same configuration pattern as TSSd. ``HSolver`` and ``HSolverEq`` use TSSp
to distinguish between precipitation and dissolution hysteresis; ``HSolverOneTSS`` uses
TSSd for both processes.

**Hydride reorientation** (``hydrideReorientationModel``) redistributes the hydride phase
from the circumferential to the radial orientation when the applied hoop stress exceeds a
threshold. Currently, the Desquines correlation is implemented.

-------------------------------------------------------------------------------

Configuration
-------------

All hydrogen solvers share the same ``HSolverOptions`` dictionary:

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

``HSolverEq`` and ``HSolverOneTSS`` use the same ``HSolverOptions`` structure, but they do
not read ``kineticParameter`` or ``stressDrivenDiffusion``.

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