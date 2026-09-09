Displacement Boundary Conditions
=================================

This section summarises the main displacement boundary conditions currently
available in OFFBEAT. Many other boundary conditions (including standard
``fixedValue`` and ``fixedGradient``) are available in OpenFOAM and are not
treated here. Refer to the OpenFOAM documentation for more information.

Fixed Displacement (Dirichlet) Boundary Conditions
----------------------------------------------------

These conditions impose a displacement value (or time series) on a patch.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/fixedDisplacement/*
   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/calculatedTotalField/*

Zero-Shear (Sliding Support) Boundary Conditions
--------------------------------------------------

These conditions constrain displacement along the normal direction while
allowing free sliding, or enforce unilateral contact.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/solidDirectionMixed/*
   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/fixedDisplacementZeroShear/*

Fixed Traction and Pressure Boundary Conditions
-------------------------------------------------

These conditions impose a traction vector and/or normal pressure on a patch,
with optional spring-dashpot stabilisation.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/tractionDisplacement/*

Contact Boundary Conditions
----------------------------

Penalty-based contact conditions for pairs of ``regionCoupledOFFBEAT`` patches.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/implicitContact/*

Coded Boundary Conditions
--------------------------

User-defined traction/gradient conditions compiled on-the-fly.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/codedFixedTraction/*
