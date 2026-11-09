Temperature Boundary Conditions
================================

This section lists the main thermal boundary conditions currently available in
OFFBEAT. Many other boundary conditions (including standard ``fixedValue`` and
``fixedGradient``) are available in OpenFOAM and are not treated here. Refer to
the OpenFOAM documentation for more information.

Fixed Temperature (Dirichlet) Boundary Conditions
--------------------------------------------------

The ``fixedTemperature`` base class is similar to OpenFOAM's ``fixedValue``.
Derived classes add time-dependent and spatially-varying profiles. With a
corrosion model, the imposed value is the outer oxide surface temperature: the
oxide thermal resistance enters through the ``resistiveLayer`` condition that
the corrosion model sets on ``k``.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/fixedTemperature/*

Fixed Heat Flux Boundary Conditions
-------------------------------------

Neumann (heat-flux) conditions for the temperature field.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/fixedHeatFlux/*

Convective Boundary Conditions
-------------------------------

Boundary conditions that simulate convective heat exchange between a solid wall
and a fluid.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/convectiveHTC/*

Coupled Temperature Boundary Conditions
-----------------------------------------

Conditions for heat exchange across the interface between two solid (or
solid–fluid) regions, primarily for fuel–cladding gap modelling.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/temperatureCoupled/*

Radiative-Convective Sink Boundary Conditions
----------------------------------------------

Combined radiative and convective heat sinks.

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/radiativeConvectiveSink/*

Resistive Layer Boundary Condition
------------------------------------

Correction for a thin surface resistive layer (oxide, crud).

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/resistiveLayer/*

Coolant Channel Boundary Conditions
-------------------------------------

Full 1-D coolant channel models coupling the solid wall to a flowing coolant.
The underlying enthalpy model and the available HTC correlations are described
in the model overview page below.

.. toctree::
   :maxdepth: 1

   coolant_channel_model

.. rubric:: BC Reference

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/coolantChannel/*

Other Temperature Boundary Conditions
---------------------------------------

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/gaussianLaser/*
   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/zeroCurrent/*
   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/extrapolatedFixedValue/*
   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/extAxialPatch/*
   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/multiRegion/*
   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/timeDependentAverageMapped/*
   ../../../../../../cppapi/generated/offbeatLib/fvPatchFields/regionCoupledFvPatchScalarField
