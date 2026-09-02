.. _fpDiffusion:

Fission Product Diffusion
=========================

The ``FpDiffusion`` solver models fission product (FP) transport by diffusion. A transient
diffusion equation is solved for each configured FP species:

.. math::

   \frac{\partial C}{\partial t} - \nabla \cdot (D \nabla C) = S

where :math:`C` is the species concentration (mol/m³), :math:`D` is the effective diffusion
coefficient (m²/s), and :math:`S` is the source term (fission yield rate).

Both :math:`D` and :math:`S` are spatially heterogeneous: each material zone of the fuel
particle or pin supplies its own model. This makes the solver directly applicable to
multi-layer geometries such as TRISO fuel particles, where the kernel, buffer, PyC layers,
and SiC layer have fundamentally different diffusion properties.

-------------------------------------------------------------------------------

Sub-model families
------------------

**Diffusion coefficient models** (``diffCoefModel``) provide the effective diffusivity
:math:`D(T)` for each zone. The base class also exposes ``failureTime`` and
``crackFpRelease`` options that override :math:`D` with a very large value once a layer is
considered failed.

Available models are listed in the class reference below.

**Fission yield models** (``fpYieldModel``) provide the source term :math:`S` for fissile
zones (typically only the fuel kernel). Three models are available:

* ``constant`` — fixed yield value.
* ``enrichmentDependent`` — selects between a LEU and HEU yield based on local ²³⁵U
  enrichment fraction.
* ``burnupDependent`` — power-law dependence on local burnup.

-------------------------------------------------------------------------------

Configuration
-------------

``FpDiffusion`` is enabled in ``constant/solverDict`` inside ``elementTransport``:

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
