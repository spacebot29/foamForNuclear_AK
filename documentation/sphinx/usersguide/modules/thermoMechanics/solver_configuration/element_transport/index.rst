.. _usersguide_element_transport:

Element Transport Solvers
=========================

OFFBEAT features transport solvers for the redistribution of chemical elements within the
fuel rod domain. When one or more of these solvers are active, the corresponding PDEs are
included in the OFFBEAT solution loop alongside the thermal and mechanical equations.

Element transport is activated via the ``elementTransport`` dict in ``constant/solverDict``.
The ``byList`` type selects individual solver modules to run simultaneously:

.. code-block:: cpp

   elementTransport
   {
       type byList;
       solvers ( FpDiffusion porosityTransport );

       FpDiffusionOptions { ... }
       porosityOptions    { ... }
   }

To disable all element transport physics, omit the dict or use the base type directly:

.. code-block:: cpp

   elementTransport
   {
       type elementTransport;
   }

-------------------------------------------------------------------------------

.. rubric:: Available solver families

The following pages describe the physics, configuration, and class reference for each
solver family:

.. toctree::
   :maxdepth: 1

   fp_diffusion
   porosity
   actinides
   hydrogen

-------------------------------------------------------------------------------

Class Reference — top-level
---------------------------

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/*
   ../../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/transportSolver
