.. _fpDiffusion:

Fission Product Diffusion
=========================

The ``FpDiffusion`` solver models fission-product transport by diffusion. It solves a transient
diffusion equation for each configured fission-product species:

.. math::

   \frac{\partial C}{\partial t} - \nabla \cdot (D \nabla C) = S

Here, :math:`C` is the species concentration (mol/m³), :math:`D` is the effective diffusion
coefficient (m²/s), and :math:`S` is the source term (fission yield rate).

Both :math:`D` and :math:`S` are spatially heterogeneous. Each material zone in the fuel
particle or pin supplies its own model. This makes the solver directly applicable to
multi-layer geometries such as TRISO fuel particles, in which the kernel, buffer, PyC layers,
and SiC layer have fundamentally different diffusion properties.

-------------------------------------------------------------------------------

Sub-model families
------------------

**Diffusion coefficient models** (``diffCoefModel``) provide the effective diffusivity
:math:`D(T)` for each zone. The base class also exposes the ``failureTime`` and
``crackFpRelease`` options. These options override :math:`D` with a very large value once a
layer is considered to have failed.

Available models are listed in the class reference below.

**Fission yield models** (``fpYieldModel``) provide the source term :math:`S` for fissile
zones, typically only the fuel kernel. Three models are available:

* ``constant`` — fixed yield value.
* ``enrichmentDependent`` — selects between an LEU and HEU yield based on the local ²³⁵U
  enrichment fraction.
* ``burnupDependent`` — uses a power-law dependence on local burnup.

-------------------------------------------------------------------------------

Configuration
-------------

``FpDiffusion`` is enabled in ``constant/solverDict`` within ``elementTransport``:

.. code-block:: cpp

   elementTransport
   {
       type byList;
       solvers ( FpDiffusion );
       FpDiffusionOptions
       {
           fissionProducts ( Cs Ag Kr Sr );

           diffusion
           {
               Kernel      { type UO2Arrhenius; }
               Buffer      { type singleArrhenius; d1 1e-8; q1 0; }
               "IPyC|OPyC" { type PyCArrhenius; }
               SiC         { type SiCArrhenius; failureTime 1e9; }
           }

           yield
           {
               Kernel { type enrichmentDependent; yieldLEU 0.14; yieldHEU 0.16; }
           }
       }
   }

Zone names in ``diffusion`` and ``yield`` are matched against ``cellZone`` names. Regular
expression patterns (quoted with ``"..."``) are supported for zones that share a model.

-------------------------------------------------------------------------------

Class Reference
---------------

**FP diffusion solver**

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/fissionProductsDiffusionSolver

**Diffusion coefficient models**

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/*

**Fission yield models**

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/*