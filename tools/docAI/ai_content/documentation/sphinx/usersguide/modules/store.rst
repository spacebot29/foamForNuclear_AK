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

All data for GeN-Foam simulations can be specified in the following input
files (dictionaries):

- ``constant/thermoMechanicalRegion/thermoMechanicalProperties``: Thermo-mechanical properties of structures, subdivided according to the cellZones of the thermoMechanicalRegion mesh. A detailed, commented example can be found in the tutorial `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/thermoMechanicalRegion/thermoMechanicalProperties>`_.
- ``constant/fluidRegion/g``: Gravitational acceleration.
- ``constant/fluidRegion/turbulenceProperties``: Standard OpenFOAM dictionary used to define the turbulence model. A detailed, commented example can be found in the tutorial `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/fluidRegion/turbulenceProperties>`_.
- ``constant/fluidRegion/thermophysicalProperties`` (for single-phase simulations): Standard OpenFOAM dictionary used to define the thermo-physical properties of the coolant. A detailed, commented example can be found in the tutorial `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/fluidRegion/thermophysicalProperties>`_ (single phase).
- ``constant/fluidRegion/thermophysicalProperties.(name of fluid)`` (for two-phase simulations): Standard OpenFOAM dictionaries used to define the thermo-physical properties of the various phases. The fluid name is defined in *constant/fluidRegion/phaseProperties*. A detailed, commented example can be found in the tutorials `1D_boiling (liquid) <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/thermophysicalProperties.liquid>`_ and `(vapour) <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/thermophysicalProperties.vapour>`_.
- ``constant/fluidRegion/phaseProperties``: A large dictionary that can be used to:

  - determine whether the simulation is single-phase or two-phase;
  - set various phase properties, in addition to the thermo-physical properties defined in *constant/fluidRegion/thermophysicalProperties*;
  - define the properties of sub-scale structures, such as fuel pins and heat exchangers, in porous zones;
  - assign a *powerModel* for power production, such as nuclear fuel or constant power; and
  - define the *passiveProperties* of another sub-structure that interacts thermally with the fluid, such as the wrappers in sodium fast reactors.

  The names of the porous zones must coincide with the cellZones of the fluidRegion mesh.

  Anisotropic pressure drops can be set using the keywords *transverseDragModel* (Blasius, GunterShaw, or same) and *principalAxis* (localX, localY, or localZ) in the sub-dictionary *dragModels.(nameOfPhase).structure.(nameOfCellZones)*. *principalAxis* specifies the axis along which the nominal dragModel is used. *transverseDragModel* specifies the model used in the two directions perpendicular to *principalAxis*. If *same* is selected as *transverseDragModel*, the code uses the nominal model in all directions, while still allowing an anisotropic hydraulic diameter.

  The hydraulic-diameter anisotropy can be set using the keyword *localDhAnisotropy*, assigned to a vector of three scaling factors, one for each local direction. Detailed, commented examples can be found in the tutorials `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/fluidRegion/phaseProperties>`_ (single phase) and `1D_boiling <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/1D_boiling/constant/fluidRegion/phaseProperties>`_ (two phases).
- ``constant/neutroRegion/neutronicsProperties``: Dictionary used to specify whether the calculation is an eigenvalue calculation or a transient calculation. Detailed, commented examples can be found in most tutorials. For example, see `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/neutroRegion/neutronicsProperties>`_ (single phase).
- ``timeStep/uniform/reactorState``: Contains the target power (pTarget) for eigenvalue calculations, the keff obtained from the eigenvalue calculation, and the external reactivity (that is, the additional reactivity that can be applied, for example, to simulate a reactivity step).

  Note that keff has no effect on pointKinetics. You can find detailed, commented examples in most tutorials. In point kinetics, pTarget is the initial value used by the point-kinetics solver to plot results. However, the solver actually scales the *powerDensity* and *flux* fields provided by the user. The user is responsible for ensuring that pTarget is consistent with the *powerDensity* and *flux* fields.

  A commented reactorState file can be found in `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/neutroRegion/reactorState>`_ (single phase). Eigenvalue calculations update the keff value in this dictionary. In parallel calculations, the updated value can be found in *processor0/constant/neutroRegion/reactorState*.
- ``constant/neutroRegion/nuclearData``: Contains all basic nuclear properties for the reference and perturbed reactor states. This file also includes information about the perturbed and reference parameters. For example, perturbing the fuel temperature requires *TFuel* at the reference temperature and at any number of perturbed temperatures. GeN-Foam performs interpolation between the reference and perturbed reactor states. If no perturbed data are provided, the reference cross-sections are used.

  Nuclear data can be generated using any nuclear code. GeN-Foam also provides several tools in the *tools* folder that automatically convert Monte Carlo output files into the nuclear data files used by GeN-Foam (see *tools*).

  The entry *discFactor* is used only when discontinuity factors are required. The entry *integralFlux* is used only when the automatic adjustment of discontinuity factors is performed (see :ref:`FIORINA2016212 <FIORINA2016212>`). Nevertheless, both entries should always be present. For more information, see :ref:`nuclearData section <userguide_neutronics_nuclearData>`.

  Detailed, commented examples of nuclearData can be found in the tutorials `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/neutroRegion/nuclearData>`_ (for diffusion or SP3), `Godiva_SN <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/Godiva_SN/constant/neutroRegion/nuclearData>`_ (for discrete ordinates), and `2D_onePhaseAndPointKineticsCoupling <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases/2D_onePhaseAndPointKineticsCoupling/rootCase/constant/neutroRegion/nuclearData>`_ (for point kinetics). Examples of the *nuclearData...* files can be found in the tutorial `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/neutroRegion>`_.
- ``constant/neutroRegion/quadratureSet``: Contains the quadrature set for discrete-ordinates calculations (see :ref:`Quadrature set dictionary <userguide_neutronics_quadratureSet>` for more details). Examples of three different quadrature sets can be found in the tutorial `Godiva_SN <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/Godiva_SN/constant/neutroRegion/>`_.
- ``constant/neutroRegion/CRMove``: Contains input data for control-rod movement. Control rods can be moved from their initial position to a new position by specifying the initial and final insertion or extraction times and the insertion or extraction speed. A positive speed indicates insertion (see :ref:`Control rod movement <userguide_neutronics_crmove>` for more details). A commented example can be found in the tutorial `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/extendedThermoMechanics/constant/neutroRegion/CRmove>`_, although this option is not used in that tutorial.



Initial values and boundary conditions (the time folders)
=========================================================

As in all standard OpenFOAM solvers, initial values (ICs) and boundary
conditions (BCs) should be provided in the ``0`` folder. Alternatively, they
can be provided in the time folder corresponding to the *startTime* of the
simulation if it differs from 0.

Fields that need to be mapped between physics can be initialized by running
``GeN-Foam -initializeMappedFields``. This command constructs the solvers and
mappings, and maps the fields between physics as specified in the
*regionsDict*. This can be useful for restart simulations and point-kinetics
simulations.


Discretization and solution (the ``system`` folders) 
====================================================

The discretization and solution of single-physics equations are handled in the
standard OpenFOAM manner, through the *fvSolution* and *fvSchemes*
dictionaries in *system/regionName* (e.g. *system/fluidRegion*). Coupling and
simulation details are specified in *controlDict* in the *system* folder.
The *controlDict* is significantly extended compared with a standard OpenFOAM
controlDict. These extensions control which solvers are activated and configure
the behavior of GeN-Foam as a whole.