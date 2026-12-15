
===============
Document Title
===============   
(Level 1)

---------------
Chapter Title
---------------   
(Level 2)

Section Title
=============   
(Level 3)

Subsection
----------   
(Level 4)

Sub-subsection
~~~~~~~~~~~~~   
(Level 5)




Physical properties (the ``constant`` folders)
==============================================

All the data for the GeN-Foam simulations can be filled in the following input
files (dictionaries):

- ``constant/thermoMechanicalRegion/thermoMechanicalProperties``: thermo-mechanical properties of structures, subdivided according to the cellZones of the thermoMechanicalRegion mesh. One can find a detailed, commented example in the tutorial `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/thermoMechanicalRegion/thermoMechanicalProperties>`_.
- ``constant/fluidRegion/g``: gravitational acceleration.
- ``constant/fluidRegion/turbulenceProperties``: standard OpenFOAM® dictionary to define the turbulence model to be used. One can find a detailed, commented example in the tutorial `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/fluidRegion/turbulenceProperties>`_.
- ``constant/fluidRegion/thermophysicalProperties`` (for single-phase simulations): standard OpenFOAM dictionary to define the thermo-physical properties of the coolant. One can find a detailed, commented example in tutorial `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/fluidRegion/thermophysicalProperties>`_ (single phase)
- ``constant/fluidRegion/thermophysicalProperties.(name of fluid)`` (for two-phase simulations): standard OpenFOAM dictionaries to define the thermo-physical properties of various phases. The name of fluid is defined in *constant/fluidRegion/phaseProperties*. One can find a detailed, commented example in the tutorial `1D_boiling (liquid) <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/thermophysicalProperties.liquid>`_, `(vapour) <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/thermophysicalProperties.vapour>`_.
- ``constant/fluidRegion/phaseProperties``: a large dictionary that can be used to: determine whether the simulation is single-phase or two-phase; set various properties of the phases (besides the thermo-physical properties defined in *constant/fluidRegion/thermophysicalProperties*); set the properties of the sub-scale structures (fuel pins, heat exchangers, etc) in the porous zones, including the possibility to assign a *powerModel* for power production (e.g., nuclear fuel, or constant power) and the *passiveProperties* of another sub-structure that interacts thermally with the fluid (for instance the wrappers in sodium fast reactors). The name of the porous zones must coincide with that of the cellZones of the fluidRegion mesh. Anisotropic pressure drops can be set by using the keywords *transverseDragModel* (Blasius, GunterShaw, same) and *principalAxis*(localX, localY, localZ) in the sub-dictionary *dragModels.(nameOfPhase).structure.(nameOfCellZones)*. *principalAxis* sets the axis on which the nominal dragModel is used. *transverseDragModel* sets the model to be used in the two directions that are perpendicular to *principalAxis*. If *same* is chosen as *transverseDragModel*, the code will use the nominal model in all directions, but with the possibility of an anisotropic hydraulic diameter. The anisotropy of the hydraulic diameter can be set using the keyword *localDhAnisotropy* and assigned to it a vector of 3 scaling factors (one for each local direction). One can find detailed, commented examples in the tutorials `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/fluidRegion/phaseProperties>`_ (single phase) and `1D_boiling <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/phaseProperties>`_ (two phases).
- ``constant/neutroRegion/neutronicsProperties``: mode of the neutronics calculation (eigenvalue or transient, liquid fuel, external source) and options of the cross-section treatment. See :ref:`userguide_neutronics_neutronicsProperties`.
- ``<time>/uniform/reactorState``: ``keff``, the target power ``power`` of eigenvalue calculations and the state of point kinetics. See :ref:`neutronics_the-reactorstate-dictionary`.
- ``constant/neutroRegion/nuclearData``: cross-sections of the spatial neutronics solvers for a reference state and perturbed states, or the kinetic parameters and feedback coefficients of point kinetics. See :ref:`userguide_neutronics_nuclearData` and :ref:`userguide_neutronics_pointKinetics`.
- ``constant/neutroRegion/externalSource``: parameters of an external neutron source. See :ref:`userguide_neutronics_externalSource`.
- ``constant/neutroRegion/quadratureSet``: quadrature set of discrete-ordinates calculations. See :ref:`userguide_neutronics_quadratureSet`.
- ``constant/neutroRegion/CRmove``: control-rod motion in the spatial neutronics solvers. See :ref:`userguide_neutronics_crmove`.




Initial values and boundary conditions (the time folders)
=========================================================

As in all standard OpenFOAM solvers, initial values (IC) and boundary conditions
(BC) should be provided in the “0” folder, or in the time folder corresponding
to the *startTime* of the simulation, if different than 0.

Fields which need to be mapped across physics can be initialized by running
``GeN-Foam -initializeMappedFields``. This will construct the solvers and
mappings and map the fields across physics as specified in the
*regionsDict*, writes the mapped target fields into the start time and exits
without solving; run GeN-Foam again without the option to start the
simulation. This might be useful for restart simulations and for
point-kinetics simulations.


Discretization and solution (the ``system`` folders) 
====================================================

Details for discretization and solution of single-physics equations are handled
in a standard OpenFOAM way, i.e., through the *fvSolution* and *fvSchemes*
dictionaries in *system/regionName* (e.g *system/fluidRegion*). Coupling and
simulation details are determined through the *controlDict* in the *system*
folder. The *controlDict* is significantly extended compared to a standard
OpenFOAM controlDict in order to control what solvers are activated and flags
that affect the behavior of GeN-Foam as a whole.



.. rubric:: Trade marks

OPENFOAM® is a registered trade mark of OpenCFD Limited, producer and
distributor of the OpenFOAM software via www.openfoam.com. This offering is
not approved or endorsed by OpenCFD Limited, producer and distributor of the
OpenFOAM software via www.openfoam.com, and owner of the OPENFOAM® and
OpenCFD® trade marks.
