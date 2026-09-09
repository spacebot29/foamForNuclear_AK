.. _cppapi:

===============
C++ Source Code
===============

----------
Neutronics
----------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/modules/neutronics/SN/SNNeutronics
   generated/modules/neutronics/SP3/SP3Neutronics
   generated/modules/neutronics/adjointDiffusion/adjointDiffusionNeutronics
   generated/modules/neutronics/diffusion/diffusionNeutronics
   generated/modules/neutronics/neutronics
   generated/modules/neutronics/pointKinetics/pointKineticNeutronics

.. list-table::
    :widths: 50 50

    * - :doc:`generated/modules/neutronics/SN/SNNeutronics`
      - Subclass for SN neutronics (Discrete Ordinate)
    * - :doc:`generated/modules/neutronics/SP3/SP3Neutronics`
      - Subclass for SP3 neutronics
    * - :doc:`generated/modules/neutronics/adjointDiffusion/adjointDiffusionNeutronics`
      - The `adjointDiffusionNeutronics` class is a solver for the steady-state adjoint
    * - :doc:`generated/modules/neutronics/diffusion/diffusionNeutronics`
      - Subclass for diffusion neutronics
    * - :doc:`generated/modules/neutronics/neutronics`
      - Base class for neutronics models
    * - :doc:`generated/modules/neutronics/pointKinetics/pointKineticNeutronics`
      - Run-time selectable point-kinetic based neutronics solver ``RADMAN2022108891``


Cross-sections
--------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/crossSections/XS/XS/XS
   generated/crossSections/XS/nuclearDataOneEnergy/nuclearDataOneEnergy

.. list-table::
    :widths: 50 50

    * - :doc:`generated/crossSections/XS/XS/XS`
      - Main object for XS parametrization and other nuclear data
    * - :doc:`generated/crossSections/XS/nuclearDataOneEnergy/nuclearDataOneEnergy`
      - Object for a single nuclear quantity handling at a specific energy


Cross-sections
--------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/crossSections/XS/XS/XS
   generated/crossSections/XS/nuclearDataOneEnergy/nuclearDataOneEnergy

.. list-table::
    :widths: 50 50

    * - :doc:`generated/crossSections/XS/XS/XS`
      - Main object for XS parametrization and other nuclear data
    * - :doc:`generated/crossSections/XS/nuclearDataOneEnergy/nuclearDataOneEnergy`
      - Object for a single nuclear quantity handling at a specific energy


------------------
Thermal-hydraulics
------------------



1-phase Solvers
---------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/modules/thermalHydraulics/onePhase/onePhase
   generated/modules/thermalHydraulics/onePhaseLegacy/onePhaseLegacy
   generated/modules/thermalHydraulics/onePhaseRhoPimpleFoam/rhoPimpleFoam

.. list-table::
    :widths: 50 50

    * - :doc:`generated/modules/thermalHydraulics/onePhase/onePhase`
      - This class encapsulates a single fluid + 1 stationary structure (Eulerian solver)
    * - :doc:`generated/modules/thermalHydraulics/onePhaseLegacy/onePhaseLegacy`
      - This class is based on onePhase
    * - :doc:`generated/modules/thermalHydraulics/onePhaseRhoPimpleFoam/rhoPimpleFoam`
      - This class encapsulates a the OpenFOAM solver rhoPimpleFoam


2-phase Solvers
---------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/modules/thermalHydraulics/twoPhase/twoPhase

.. list-table::
    :widths: 50 50

    * - :doc:`generated/modules/thermalHydraulics/twoPhase/twoPhase`
      - This class encapsulates a two‑fluid + 1 stationary‑structure Eulerian solver


Fluid Thermophysical Properties
-------------------------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/thermophysicalProperties/H2/H2

.. list-table::
    :widths: 50 50

    * - :doc:`generated/thermophysicalProperties/H2/H2`
      - Hydrogen thermophysical properties


Phase Models
------------



Power Models
~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/phaseModels/structureModels/powerModels/fixedPower/fixedPower
   generated/porousMediaModels/phaseModels/structureModels/powerModels/fixedTemperature/fixedTemperature
   generated/porousMediaModels/phaseModels/structureModels/powerModels/fixedTemperatureFMU/fixedTemperatureFMU
   generated/porousMediaModels/phaseModels/structureModels/powerModels/heatedPin/heatedPin
   generated/porousMediaModels/phaseModels/structureModels/powerModels/interpolatedNuclearFuelPin/interpolatedNuclearFuelPin
   generated/porousMediaModels/phaseModels/structureModels/powerModels/lumpedNuclearStructure/lumpedNuclearStructure
   generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelFMU/latticeMap/latticeMap
   generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelFMU/listOperation/listConversion
   generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelFMU/nuclearFuelFMU
   generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelPin/nuclearFuelPin
   generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelPinTest/nuclearFuelPinTest
   generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearSteadyStatePebble/nuclearSteadyStatePebble
   generated/porousMediaModels/phaseModels/structureModels/powerModels/powerModel

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/fixedPower/fixedPower`
      - Describes a generic structure with a constant or time dependent internal
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/fixedTemperature/fixedTemperature`
      - Describes a structure with a constant surface temperature
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/fixedTemperatureFMU/fixedTemperatureFMU`
      - Describes a structure with a temperature taken from an FMU
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/heatedPin/heatedPin`
      - Model for representing a heated pin with constant material properties that
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/interpolatedNuclearFuelPin/interpolatedNuclearFuelPin`
      - Power model that interpolates heat flux and computes fuel-pin surface
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/lumpedNuclearStructure/lumpedNuclearStructure`
      - Model for representing a lumped-parameter structure characterized
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelFMU/latticeMap/latticeMap`
      - Base class for lattices
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelFMU/listOperation/listConversion`
      - Base file for list conversion
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelFMU/nuclearFuelFMU`
      - Model for representing a nuclear fuel from an external FMU
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelPin/nuclearFuelPin`
      - Model for representing a nuclear fuel pin with constant material
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearFuelPinTest/nuclearFuelPinTest`
      - Same as nuclearFuelPin
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/nuclearSteadyStatePebble/nuclearSteadyStatePebble`
      - Describes triso and pebble of a pebble-bed reactor
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerModels/powerModel`
      - Power models are used to simulate the behavior  of sub-scale structures that produce power


Heat Exchanger
~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/phaseModels/structureModels/heatExchanger/heatExchanger

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/heatExchanger/heatExchanger`
      - Heat-exchange model used to couple two distinct mesh regions (cellZones), representing


Pump
~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/phaseModels/structureModels/pump/pump

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/pump/pump`
      - Allows defining a momentum source, including options for a time


Power Off Criterion
~~~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/phaseModels/structureModels/powerOffCriterionModels/fieldValue/powerOffCriterionFieldValue
   generated/porousMediaModels/phaseModels/structureModels/powerOffCriterionModels/powerOffCriterionModel
   generated/porousMediaModels/phaseModels/structureModels/powerOffCriterionModels/timer/powerOffCriterionTimer

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerOffCriterionModels/fieldValue/powerOffCriterionFieldValue`
      - Turns power off if the field value maximum exceeds a provided value
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerOffCriterionModels/powerOffCriterionModel`
      - Used to turn off structure power sources  if a certain criterion is met
    * - :doc:`generated/porousMediaModels/phaseModels/structureModels/powerOffCriterionModels/timer/powerOffCriterionTimer`
      - Turns power off if the time exceeds a provided value


Physics Models
--------------



Drag Models
~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/Autruffe/AutruffeFFDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/Bestion/BestionFFDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/BestionTRACE/BestionTRACEFFDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/FFDragCoefficientModel
   generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/NoKazimi/NoKazimiFFDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/SchillerNaumann/SchillerNaumannFFDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/Wallis/WallisFFDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FFDragFactor
   generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/BaxiDalleDonne/BaxiDalleDonneFSDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/Churchill/ChurchillFSDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/Colebrook/ColebrookFSDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/Engel/EngelFSDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/FSDragCoefficientModel
   generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/NoKazimi/NoKazimiFSDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/Rehme/RehmeFSDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/ReynoldsPower/ReynoldsPowerFSDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/modifiedEngel/modifiedEngelFSDragCoefficient
   generated/porousMediaModels/physicsModels/dragModels/FSDragFactor
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragFactor
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/ChenKalish/ChenKalishTwoPhaseDragMultiplier
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/Kaiser74/Kaiser74TwoPhaseDragMultiplier
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/Kaiser88/Kaiser88TwoPhaseDragMultiplier
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/KottowskiSavatteri/KottowskiSavatteriTwoPhaseDragMultiplier
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/LockhartMartinelli/LockhartMartinelli
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/LottesFlinn/LottesFlinnTwoPhaseDragMultiplier
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/LottesFlinnNguyen/LottesFlinnNguyenTwoPhaseDragMultiplier
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/constant/constantTwoPhaseDragMultiplier
   generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/twoPhaseDragMultiplierModel

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/Autruffe/AutruffeFFDragCoefficient`
      - Autruffe correlation for the fluid–fluid friction factor, originally developed
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/Bestion/BestionFFDragCoefficient`
      - Bestion fluid–fluid drag coefficient model for liquid–gas systems
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/BestionTRACE/BestionTRACEFFDragCoefficient`
      - BestionTRACE fluid–fluid drag coefficient model (TRACE-style variant) for
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/FFDragCoefficientModel`
      - Class to manage the fluid-fluid (i
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/NoKazimi/NoKazimiFFDragCoefficient`
      - NoKazimi fluid–fluid drag coefficient model for liquid–gas systems
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/SchillerNaumann/SchillerNaumannFFDragCoefficient`
      - Schiller-Neumann model for interfacial friction
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/Wallis/WallisFFDragCoefficient`
      - Wallis correlation for interfacial liquid-vapour sodium friction
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FFDragFactor`
      - Base class to represent a FFDragFactor with basing name access
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/BaxiDalleDonne/BaxiDalleDonneFSDragCoefficient`
      - Baxi-Dalle Donne correlation for pressure drop
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/Churchill/ChurchillFSDragCoefficient`
      - Churcill correlation for pressure drop
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/Colebrook/ColebrookFSDragCoefficient`
      - Colebrook drag coefficient in the form :math:`f_d = ( A \log_{10}(Re) + B )^C`
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/Engel/EngelFSDragCoefficient`
      - Engel correlation for pressure drop
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/FSDragCoefficientModel`
      - Class to manage the fluid-structure (i
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/NoKazimi/NoKazimiFSDragCoefficient`
      - NoKazimi correlation for fluid-structure pressure drop
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/Rehme/RehmeFSDragCoefficient`
      - Rehme correlation for pressure drop
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/ReynoldsPower/ReynoldsPowerFSDragCoefficient`
      - Drag coefficient in the form :math:`f_d = A + B \times Re^C`
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/modifiedEngel/modifiedEngelFSDragCoefficient`
      - modifiedEngel correlation for pressure drop
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/FSDragFactor`
      - Base class to represent a FSDragFactor with basing name access
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragFactor`
      - Stefan Radman (stefan
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/ChenKalish/ChenKalishTwoPhaseDragMultiplier`
      - Model by Chen and Kalish for the multiplier, specifically for
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/Kaiser74/Kaiser74TwoPhaseDragMultiplier`
      - Model by Kaiser et al
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/Kaiser88/Kaiser88TwoPhaseDragMultiplier`
      - Model by Kaiser et al
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/KottowskiSavatteri/KottowskiSavatteriTwoPhaseDragMultiplier`
      - Model by Kottowski and Savatteri for the multiplier, specifically for
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/LockhartMartinelli/LockhartMartinelli`
      - Model by Lockhart-Martinelli for the multiplier
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/LottesFlinn/LottesFlinnTwoPhaseDragMultiplier`
      - Model in the spirit of Lottes-Flinn, i
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/LottesFlinnNguyen/LottesFlinnNguyenTwoPhaseDragMultiplier`
      - The LottesFlinnNguyen model is a correlation‑based two‑phase drag multiplier
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/constant/constantTwoPhaseDragMultiplier`
      - Returns a constant multiplier
    * - :doc:`generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/twoPhaseDragMultiplierModel`
      - Base class for two-phase drag multiplier correlations in channel/pipe flows


Heat transfer Models
~~~~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/heatTransferModels/FFHeatTransferCoefficientModels/FFHeatTransferCoefficientModel
   generated/porousMediaModels/physicsModels/heatTransferModels/FFHeatTransferCoefficientModels/NoKazimi/NoKazimiFFHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FFHeatTransferCoefficientModels/Nusselt/NusseltFFHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/FSHeatTransferCoefficientModel
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/Gorenflo/GorenfloFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/Nusselt/NusseltFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/NusseltAndWall/NusseltAndWallFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/NusseltWallAndHfromFMU/NusseltWallAndHfromFMUFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/Shah/ShahFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/multiRegimeBoiling/multiRegimeBoilingFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/multiRegimeBoilingTRACE/multiRegimeBoilingTRACEFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/multiRegimeBoilingTRACECHF/multiRegimeBoilingTRACECHFFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/multiRegimeBoilingVapourTRACE/multiRegimeBoilingVapourTRACEFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/LeidenFrostTemperatureModels/GroeneveldStewart/GroeneveldStewartTLF
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/LeidenFrostTemperatureModels/TLFModel
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/criticalHeatFluxModels/CHFModel
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/criticalHeatFluxModels/constantCHF/constantCHF
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/criticalHeatFluxModels/lookUpTableCHF/lookUpTableCHF
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/TONBModels/Basu/BasuTONB
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/TONBModels/TONBModel
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/flowEnhancementFactorModels/COBRA-TF/COBRA-TFFlowEnhancementFactor
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/flowEnhancementFactorModels/Chen/ChenFlowEnhancementFactor
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/flowEnhancementFactorModels/RezkallahSims/RezkallahSimsFlowEnhancementFactor
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/flowEnhancementFactorModels/flowEnhancementFactorModel
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/postCHFModels/CachardLiquid/CachardLiquidFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/postCHFModels/CachardVapour/CachardVapourFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/subCooledBoilingFractionModels/SahaZuber/SahaZuberSubCooledBoilingFraction
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/subCooledBoilingFractionModels/constant/constantSubCooledBoilingFraction
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/subCooledBoilingFractionModels/subCooledBoilingFractionModel
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/superpositionNucleateBoiling/superpositionNucleateBoilingFSHeatTransferCoefficient
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/suppressionFactorModels/COBRA-TF/COBRA-TFSuppressionFactor
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/suppressionFactorModels/Chen/ChenSuppressionFactor
   generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/suppressionFactorModels/suppressionFactorModel

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FFHeatTransferCoefficientModels/FFHeatTransferCoefficientModel`
      - Class to manage the fluid-fluid (i
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FFHeatTransferCoefficientModels/NoKazimi/NoKazimiFFHeatTransferCoefficient`
      - NoKazimi model for the liquid side of a liquid-vapour heat transfer
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FFHeatTransferCoefficientModels/Nusselt/NusseltFFHeatTransferCoefficient`
      - Heat transfer coefficient for forced convective flows computed from the
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/FSHeatTransferCoefficientModel`
      - Class to manage the fluid-structure (i
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/Gorenflo/GorenfloFSHeatTransferCoefficient`
      - Heat transfer coefficient for pool boiling scenarios calculated via the
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/Nusselt/NusseltFSHeatTransferCoefficient`
      - Heat transfer coefficient for forced convective flows that is computed from
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/NusseltAndWall/NusseltAndWallFSHeatTransferCoefficient`
      - Heat transfer coefficient for forced convective flows, computed starting
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/NusseltWallAndHfromFMU/NusseltWallAndHfromFMUFSHeatTransferCoefficient`
      - Heat transfer coefficient for forced convective flows, computed from the
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/Shah/ShahFSHeatTransferCoefficient`
      - Heat transfer coefficient for pool boiling scenarios calculated via the
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/multiRegimeBoiling/multiRegimeBoilingFSHeatTransferCoefficient`
      - Heat transfer coefficient that covers many regimes, from single phase
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/multiRegimeBoilingTRACE/multiRegimeBoilingTRACEFSHeatTransferCoefficient`
      - Heat transfer coefficient for that covers many regimes, from single phase
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/multiRegimeBoilingTRACECHF/multiRegimeBoilingTRACECHFFSHeatTransferCoefficient`
      - Heat transfer coefficient for that covers many regimes, from single phase
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/multiRegimeBoilingVapourTRACE/multiRegimeBoilingVapourTRACEFSHeatTransferCoefficient`
      - Heat transfer coefficient for the transition Boiling Regime and the
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/LeidenFrostTemperatureModels/GroeneveldStewart/GroeneveldStewartTLF`
      - Calculate the Leidenfrost Temperature at which the heat flux is minimal in the
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/LeidenFrostTemperatureModels/TLFModel`
      - Model for the prediction of the Leidenfrost temperature (i
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/criticalHeatFluxModels/CHFModel`
      - Model for the prediction of the critical heat flux
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/criticalHeatFluxModels/constantCHF/constantCHF`
      - Gives a constant Critical Heat Flux provided in Phase Properties
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/CHFModels/criticalHeatFluxModels/lookUpTableCHF/lookUpTableCHF`
      - Compute the Critical Heat Flux with a Look Up Table
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/TONBModels/Basu/BasuTONB`
      - Calculate the temperature of onset of nucleate boiling according to the
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/TONBModels/TONBModel`
      - Model for the prediction of the temperature of the onset of nucleate
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/flowEnhancementFactorModels/COBRA-TF/COBRA-TFFlowEnhancementFactor`
      - Stefan Radman (sradman@protonmail
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/flowEnhancementFactorModels/Chen/ChenFlowEnhancementFactor`
      - Stefan Radman (sradman@protonmail
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/flowEnhancementFactorModels/RezkallahSims/RezkallahSimsFlowEnhancementFactor`
      - Two-phase flow enhancement factor for the convective heat transfer
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/flowEnhancementFactorModels/flowEnhancementFactorModel`
      - Stefan Radman (sradman@protonmail
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/postCHFModels/CachardLiquid/CachardLiquidFSHeatTransferCoefficient`
      - Heat transfer coefficient for Inverted Annular Flow - for the liquid phase
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/postCHFModels/CachardVapour/CachardVapourFSHeatTransferCoefficient`
      - Heat transfer coefficient for Inverted Annular Flow - for the vapour phase
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/subCooledBoilingFractionModels/SahaZuber/SahaZuberSubCooledBoilingFraction`
      - Calculate the temperature of onset of nucleate boiling according to the
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/subCooledBoilingFractionModels/constant/constantSubCooledBoilingFraction`
      - Return constant subCooled boiling fraction
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/subCooledBoilingFractionModels/subCooledBoilingFractionModel`
      - Model for the prediction of the sub-cooled bulk liquid temperature at
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/superpositionNucleateBoiling/superpositionNucleateBoilingFSHeatTransferCoefficient`
      - Heat transfer coefficient for both single-phase convective scenarios that
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/suppressionFactorModels/COBRA-TF/COBRA-TFSuppressionFactor`
      - Stefan Radman (sradman@protonmail
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/suppressionFactorModels/Chen/ChenSuppressionFactor`
      - Stefan Radman (sradman@protonmail
    * - :doc:`generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/subModels/suppressionFactorModels/suppressionFactorModel`
      - Stefan Radman (sradman@protonmail


Regime Map Models
~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/regimeMapModels/oneParameter/oneParameter
   generated/porousMediaModels/physicsModels/regimeMapModels/regimeMapModel
   generated/porousMediaModels/physicsModels/regimeMapModels/twoParameters/twoParameters

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/regimeMapModels/oneParameter/oneParameter`
      - One-parameter regime map model
    * - :doc:`generated/porousMediaModels/physicsModels/regimeMapModels/regimeMapModel`
      - Run-time selectable class to handle flow regime map models
    * - :doc:`generated/porousMediaModels/physicsModels/regimeMapModels/twoParameters/twoParameters`
      - Regime map model depending on two parameters


Contact Partition Models
~~~~~~~~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/contactPartitionModels/complementary/complementaryContactPartition
   generated/porousMediaModels/physicsModels/contactPartitionModels/contactPartitionModel
   generated/porousMediaModels/physicsModels/contactPartitionModels/linear/linearContactPartition

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/contactPartitionModels/complementary/complementaryContactPartition`
      - Contact partition model that represents the *complement* of another
    * - :doc:`generated/porousMediaModels/physicsModels/contactPartitionModels/contactPartitionModel`
      - Class to handle fluid-structure interfacial contact contact fractions
    * - :doc:`generated/porousMediaModels/physicsModels/contactPartitionModels/linear/linearContactPartition`
      - Linear contact-partition model returning a precomputed normalized


Dispersion Models
~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/dispersionModels/constant/constantDispersion
   generated/porousMediaModels/physicsModels/dispersionModels/dispersionModel

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/dispersionModels/constant/constantDispersion`
      - Class implementing a constant dispersion model by delecting the dispersed phase
    * - :doc:`generated/porousMediaModels/physicsModels/dispersionModels/dispersionModel`
      - Base class for dispersion models defining which phase is dispersed and how


Fluid Diameter Models
~~~~~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/fluidDiameterModels/WallisFilm/WallisFilmFluidDiameter
   generated/porousMediaModels/physicsModels/fluidDiameterModels/fluidDiameterModel
   generated/porousMediaModels/physicsModels/fluidDiameterModels/isomolarBubble/isomolarBubbleFluidDiameter
   generated/porousMediaModels/physicsModels/fluidDiameterModels/isothermalBubble/isothermalBubbleFluidDiameter
   generated/porousMediaModels/physicsModels/fluidDiameterModels/pipeFilm/pipeFilmFluidDiameter

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/fluidDiameterModels/WallisFilm/WallisFilmFluidDiameter`
      - Correlation to be used in annular flow scenarios in which the phase of
    * - :doc:`generated/porousMediaModels/physicsModels/fluidDiameterModels/fluidDiameterModel`
      - Class to handle fluid diameter models
    * - :doc:`generated/porousMediaModels/physicsModels/fluidDiameterModels/isomolarBubble/isomolarBubbleFluidDiameter`
      - Implements an isomolar bubble diameter model
    * - :doc:`generated/porousMediaModels/physicsModels/fluidDiameterModels/isothermalBubble/isothermalBubbleFluidDiameter`
      - Implements an isothermal bubble diameter model
    * - :doc:`generated/porousMediaModels/physicsModels/fluidDiameterModels/pipeFilm/pipeFilmFluidDiameter`
      - Correlation to be used in annular flow scenarios in which the phase of


Interfacial Area Models
~~~~~~~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/interfacialAreaModels/NoKazimi/NoKazimiInterfacialArea
   generated/porousMediaModels/physicsModels/interfacialAreaModels/Schor/SchorInterfacialArea
   generated/porousMediaModels/physicsModels/interfacialAreaModels/annular/annularInterfacialArea
   generated/porousMediaModels/physicsModels/interfacialAreaModels/interfacialAreaModel
   generated/porousMediaModels/physicsModels/interfacialAreaModels/spherical/sphericalInterfacialArea

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/interfacialAreaModels/NoKazimi/NoKazimiInterfacialArea`
      - Stefan Radman (sradman@protonmail
    * - :doc:`generated/porousMediaModels/physicsModels/interfacialAreaModels/Schor/SchorInterfacialArea`
      - Stefan Radman (sradman@protonmail
    * - :doc:`generated/porousMediaModels/physicsModels/interfacialAreaModels/annular/annularInterfacialArea`
      - Interfacial area model that assumes that the dispersed phase flow is
    * - :doc:`generated/porousMediaModels/physicsModels/interfacialAreaModels/interfacialAreaModel`
      - Class to handle fluid-fluid interfacial area
    * - :doc:`generated/porousMediaModels/physicsModels/interfacialAreaModels/spherical/sphericalInterfacialArea`
      - Stefan Radman (sradman@protonmail


Phase Change Models
~~~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/phaseChangeModels/forcedConstant/forcedConstantPhaseChange
   generated/porousMediaModels/physicsModels/phaseChangeModels/heatDriven/heatDrivenPhaseChange
   generated/porousMediaModels/physicsModels/phaseChangeModels/phaseChangeModel

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/phaseChangeModels/forcedConstant/forcedConstantPhaseChange`
      - Phase change models that compute mass transfer based on interfacial
    * - :doc:`generated/porousMediaModels/physicsModels/phaseChangeModels/heatDriven/heatDrivenPhaseChange`
      - Phase change models that compute mass transfer based on interfacial
    * - :doc:`generated/porousMediaModels/physicsModels/phaseChangeModels/phaseChangeModel`
      -


Phase Pairs
~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/phasePairs/FFPair
   generated/porousMediaModels/physicsModels/phasePairs/FSPair

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/phasePairs/FFPair`
      - Class to handle dimensionless numbers that characterise the system, e
    * - :doc:`generated/porousMediaModels/physicsModels/phasePairs/FSPair`
      - Class to handle dimensionless numbers that characterise the system, e


Templated Models
~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/templatedModels/byRegime/byRegimeModel
   generated/porousMediaModels/physicsModels/templatedModels/byRegime/byRegimeModels
   generated/porousMediaModels/physicsModels/templatedModels/constant/constantModel
   generated/porousMediaModels/physicsModels/templatedModels/constant/constantModels

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/templatedModels/byRegime/byRegimeModel`
      - Stefan Radman (sradman@protonmail
    * - :doc:`generated/porousMediaModels/physicsModels/templatedModels/byRegime/byRegimeModels`
      - byRegimeModels model
    * - :doc:`generated/porousMediaModels/physicsModels/templatedModels/constant/constantModel`
      - Stefan Radman (sradman@protonmail
    * - :doc:`generated/porousMediaModels/physicsModels/templatedModels/constant/constantModels`
      - constantModels model


Turbulence Models
~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/turbulenceModels/LaheyKEpsilon/LaheyKEpsilon
   generated/porousMediaModels/physicsModels/turbulenceModels/mixtureKEpsilon/mixtureKEpsilon
   generated/porousMediaModels/physicsModels/turbulenceModels/multiphaseCompressibleTurbulenceModels
   generated/porousMediaModels/physicsModels/turbulenceModels/porousKEpsilon/porousKEpsilon
   generated/porousMediaModels/physicsModels/turbulenceModels/porousKEpsilon2PhaseCorrected/porousKEpsilon2PhaseCorrected

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/turbulenceModels/LaheyKEpsilon/LaheyKEpsilon`
      - Continuous-phase k-epsilon model including bubble-generated turbulence
    * - :doc:`generated/porousMediaModels/physicsModels/turbulenceModels/mixtureKEpsilon/mixtureKEpsilon`
      - Mixture k–ε turbulence model for two-phase gas–liquid systems
    * - :doc:`generated/porousMediaModels/physicsModels/turbulenceModels/multiphaseCompressibleTurbulenceModels`
      - multiphaseCompressibleTurbulenceModels model
    * - :doc:`generated/porousMediaModels/physicsModels/turbulenceModels/porousKEpsilon/porousKEpsilon`
      - Same as the standard OpenFOAM kEpsilon model in non-porous regions, while
    * - :doc:`generated/porousMediaModels/physicsModels/turbulenceModels/porousKEpsilon2PhaseCorrected/porousKEpsilon2PhaseCorrected`
      - Same as porousKEpsilon but turbulent intensity correlation in the form


Virtual Mass Models
~~~~~~~~~~~~~~~~~~~

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/porousMediaModels/physicsModels/virtualMassModels/virtualMass
   generated/porousMediaModels/physicsModels/virtualMassModels/virtualMassCoefficientModels/virtualMassCoefficientModel

.. list-table::
    :widths: 50 50

    * - :doc:`generated/porousMediaModels/physicsModels/virtualMassModels/virtualMass`
      - Class to handle virtual mass
    * - :doc:`generated/porousMediaModels/physicsModels/virtualMassModels/virtualMassCoefficientModels/virtualMassCoefficientModel`
      - Base class for virtual-mass coefficient models operating on an FFPair


-----------------------------------------
Structural mechanics and fuel performance
-----------------------------------------



Physics Sub-Solvers
-------------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefArrhenius
   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefDoubleArrhenius
   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefGraphite
   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefKernel
   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefModel
   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefPiecewiseArrhenius
   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefPyC
   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefSiC
   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefSingleArrhenius
   generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefUO2
   generated/offbeatLib/physicsSubSolvers/elementTransport/elementTransport
   generated/offbeatLib/physicsSubSolvers/elementTransport/elementTransportByList
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/actinideRedistribution/AmRedistributionSolver
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/actinideRedistribution/PuRedistributionSolver
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/fissionProductsDiffusionSolver
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldBurnupDependent
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldConstant
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldEnrichmentDependent
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldModel
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldUO2
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientBison
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientGeneric
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientKammenzind
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientKearns
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientMallet
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientModel
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HNGD
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HSolver
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HSolverEq
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HSolverOneTSS
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdBison
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdDXD4Liner
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdGeneric
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdKammenzind
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdMcMinn
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdMerlino
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdModel
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdUneZr2
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdUneZrLiner
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpBison
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpDXD4Liner
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpGeneric
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpKammenzind
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpMcMinn
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpMerlinoExp
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpMerlinoValue
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpModel
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpUneZr2
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpUneZrLiner
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/hydrideReorientationModel/hydrideReorientationDesquines
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/hydrideReorientationModel/hydrideReorientationModel
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityConstant
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityMOXClementFinnis
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityMOXLackey
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityMOXVaporPressure
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityModel
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityUO2Sens
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/porosityTransportDynMeshSolver
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/porosityTransportSolver
   generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/transportSolver
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/largeStrainTotLag
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/largeStrainUpdLag
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/mechanicsSubSolver
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/cellZoneMultiMaterialInterface
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/faceSetMultiMaterialInterface
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/multiMaterialInterface
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/topoSetSourceMultiMaterialInterface
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/uniform2DMultiMaterialInterface
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/uniformDirectionalMultiMaterialInterface
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/uniformMultiMaterialInterface
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/smallStrain
   generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/smallStrainIncUpdated
   generated/offbeatLib/physicsSubSolvers/neutronicsSubSolver/diffusionSolver
   generated/offbeatLib/physicsSubSolvers/neutronicsSubSolver/neutronicsSubSolver
   generated/offbeatLib/physicsSubSolvers/thermalSubSolver/readTemperature
   generated/offbeatLib/physicsSubSolvers/thermalSubSolver/solidConductionSolver
   generated/offbeatLib/physicsSubSolvers/thermalSubSolver/thermalSubSolver

.. list-table::
    :widths: 50 50

    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefArrhenius`
      - Two-term Arrhenius diffusion coefficient (legacy alias for
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefDoubleArrhenius`
      - Two-term Arrhenius diffusion coefficient:
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefGraphite`
      - Built-in Arrhenius diffusion coefficient for graphite (matrix/reflector
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefKernel`
      - Built-in diffusion coefficient for TRISO fuel kernel material, based on
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefModel`
      - Base class for fission product diffusion coefficient models
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefPiecewiseArrhenius`
      - Piecewise Arrhenius diffusion coefficient: uses the single-Arrhenius
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefPyC`
      - Built-in diffusion coefficient for the PyC (pyrocarbon) layer in TRISO fuel
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefSiC`
      - Built-in diffusion coefficient for the SiC layer in TRISO fuel particles
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefSingleArrhenius`
      - Single-term Arrhenius diffusion coefficient:
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/diffusionCoefficient/diffCoefUO2`
      - Built-in Arrhenius diffusion coefficient for UO₂ fuel, using the
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/elementTransport`
      - Base class for all element transport solvers
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/elementTransportByList`
      - Collects and executes a user-defined list of transport solvers
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/actinideRedistribution/AmRedistributionSolver`
      - Solver for americium (Am) redistribution in MOX fuel
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/actinideRedistribution/PuRedistributionSolver`
      - Solver for plutonium (Pu) redistribution in MOX fuel
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/fissionProductsDiffusionSolver`
      - Solver for fission product (FP) transport by diffusion
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldBurnupDependent`
      - Burnup-dependent fission product yield model
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldConstant`
      - Constant fission product yield model
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldEnrichmentDependent`
      - Enrichment-dependent fission product yield model
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldModel`
      - Base class for fission product (FP) yield models used by
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/fissionProductsDiffusion/yieldModels/fpYieldUO2`
      - UO₂ fission product yield model
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientBison`
      - BISON hydrogen diffusion coefficient correlation for Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientGeneric`
      - Generic Arrhenius hydrogen diffusion coefficient model:
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientKammenzind`
      - Kammenzind hydrogen diffusion coefficient correlation for Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientKearns`
      - Kearns (1972) hydrogen diffusion coefficient correlation for Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientMallet`
      - Mallet hydrogen diffusion coefficient correlation for Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HDiffusionCoefficientModel/HDiffusionCoefficientModel`
      - Base class for hydrogen diffusion coefficient models in Zircaloy cladding
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HNGD`
      - Hydrogen transport solver using the Non-equilibrium Grain Boundary
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HSolver`
      - Simplified hydrogen transport solver based on a local solid-solution /
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HSolverEq`
      - Equilibrium hydrogen transport solver
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/HSolverOneTSS`
      - Hydrogen transport solver with a single unified TSS (terminal solid
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdBison`
      - BISON TSSd correlation for hydrogen dissolution in Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdDXD4Liner`
      - DXD4 liner TSSd correlation for hydrogen dissolution
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdGeneric`
      - Generic Arrhenius TSSd model for hydrogen dissolution in Zircaloy:
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdKammenzind`
      - Kammenzind (1996) TSSd correlation for hydrogen dissolution in Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdMcMinn`
      - McMinn (2000) TSSd correlation for hydrogen dissolution in Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdMerlino`
      - Merlino TSSd correlation for hydrogen dissolution in Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdModel`
      - Base class for terminal solid solubility for dissolution (TSSd) models in
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdUneZr2`
      - UNE Zr-2 TSSd correlation for hydrogen dissolution in Zircaloy-2
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSdModel/TSSdUneZrLiner`
      - UNE Zr-liner TSSd correlation for hydrogen dissolution in Zircaloy liner
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpBison`
      - BISON TSSp correlation for hydrogen precipitation in Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpDXD4Liner`
      - DXD4 liner TSSp correlation for hydrogen precipitation
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpGeneric`
      - Generic Arrhenius TSSp model for hydrogen precipitation in Zircaloy:
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpKammenzind`
      - Kammenzind (1996) TSSp correlation for hydrogen precipitation in Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpMcMinn`
      - McMinn (2000) TSSp correlation for hydrogen precipitation in Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpMerlinoExp`
      - Merlino exponential TSSp correlation for hydrogen precipitation in
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpMerlinoValue`
      - Merlino value-form TSSp correlation for hydrogen precipitation in Zircaloy
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpModel`
      - Base class for terminal solid solubility for precipitation (TSSp) models in
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpUneZr2`
      - UNE Zr-2 TSSp correlation for hydrogen precipitation in Zircaloy-2
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/TSSpModel/TSSpUneZrLiner`
      - UNE Zr-liner TSSp correlation for hydrogen precipitation in Zircaloy liner
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/hydrideReorientationModel/hydrideReorientationDesquines`
      - Desquines hydride reorientation model for Zircaloy cladding
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/hydrogenTransport/hydrideReorientationModel/hydrideReorientationModel`
      - Base class for hydride reorientation models in Zircaloy cladding
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityConstant`
      - Constant pore migration velocity model
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityMOXClementFinnis`
      - MOX pore migration velocity model following the Clément-Finnis correlation
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityMOXLackey`
      - MOX pore migration velocity model following the Lackey correlation
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityMOXVaporPressure`
      - MOX pore migration velocity model based on vapor-pressure thermodynamics
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityModel`
      - Base class for pore migration velocity models used by
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/poreVelocityModel/poreVelocityUO2Sens`
      - UO₂ sensitivity pore migration velocity model
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/porosityTransportDynMeshSolver`
      - Dynamic-mesh variant of ``porosityTransportSolver``
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/porosityTransport/porosityTransportSolver`
      - Solver for porosity redistribution in MOX/UO₂ fuel under high-temperature
    * - :doc:`generated/offbeatLib/physicsSubSolvers/elementTransport/transportSolvers/transportSolver`
      - Base class for all species transport solvers in OFFBEAT
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/largeStrainTotLag`
      - Mechanics solver class that solves for total displacement `D` in a total
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/largeStrainUpdLag`
      - Mechanics solver class that solves for incremental displacement `DD` in an
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/mechanicsSubSolver`
      - Base mechanics solver class
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/cellZoneMultiMaterialInterface`
      - Multi-material correction class where two sets of weights can be used:
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/faceSetMultiMaterialInterface`
      - Multi-material correction class that uses a user-defined `faceSet`
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/multiMaterialInterface`
      - Base class for multi-material correction models
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/topoSetSourceMultiMaterialInterface`
      - Multi-material correction class where the interface faces are defined from a
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/uniform2DMultiMaterialInterface`
      - Multi-material correction class that applies a uniform multi-material correction
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/uniformDirectionalMultiMaterialInterface`
      - Multi-material correction class where the interfaces between materials are defined
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/uniformMultiMaterialInterface`
      - Multi-material correction class that applies a uniform multi-material correction
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/smallStrain`
      - Mechanics solver class that solves for total displacement `D` in a total
    * - :doc:`generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/smallStrainIncUpdated`
      - Mechanics solver class that solves for incremental displacement `DD` in
    * - :doc:`generated/offbeatLib/physicsSubSolvers/neutronicsSubSolver/diffusionSolver`
      - Neutronics solver class that obtains the neutron flux distribution from the
    * - :doc:`generated/offbeatLib/physicsSubSolvers/neutronicsSubSolver/neutronicsSubSolver`
      - Base neutronics solver class
    * - :doc:`generated/offbeatLib/physicsSubSolvers/thermalSubSolver/readTemperature`
      - Thermal solver class that reads the temperature `T`  field from the time-step
    * - :doc:`generated/offbeatLib/physicsSubSolvers/thermalSubSolver/solidConductionSolver`
      - Thermal solver class where the temperature distribution is obtained from
    * - :doc:`generated/offbeatLib/physicsSubSolvers/thermalSubSolver/thermalSubSolver`
      - Base thermal solver class


Heat Sources
------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/offbeatLib/heatSource/constantHeatSource
   generated/offbeatLib/heatSource/constantLhgr
   generated/offbeatLib/heatSource/heatSource
   generated/offbeatLib/heatSource/laserHeatSource
   generated/offbeatLib/heatSource/timeDependentLhgr
   generated/offbeatLib/heatSource/timeDependentVhgr

.. list-table::
    :widths: 50 50

    * - :doc:`generated/offbeatLib/heatSource/constantHeatSource`
      - Heat source model class that allows the user to set the volumetric heat source
    * - :doc:`generated/offbeatLib/heatSource/constantLhgr`
      - Heat source model class that allows for a constant average **linear heat
    * - :doc:`generated/offbeatLib/heatSource/heatSource`
      - Base heat source model class
    * - :doc:`generated/offbeatLib/heatSource/laserHeatSource`
      - Heat source model class used to simulate the heating due to energy
    * - :doc:`generated/offbeatLib/heatSource/timeDependentLhgr`
      - Heat source model class that, similarly to the `constantLhgr` heatSource class,
    * - :doc:`generated/offbeatLib/heatSource/timeDependentVhgr`
      - Heat source model class that allows the user to set an average **volumetric


Fast Flux
---------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/offbeatLib/fastFlux/constantFastFlux
   generated/offbeatLib/fastFlux/fastFlux
   generated/offbeatLib/fastFlux/timeDependentAxialProfile

.. list-table::
    :widths: 50 50

    * - :doc:`generated/offbeatLib/fastFlux/constantFastFlux`
      - Fast flux model that allows prescribing a fixed fast neutron flux
    * - :doc:`generated/offbeatLib/fastFlux/fastFlux`
      - Base fast flux model class
    * - :doc:`generated/offbeatLib/fastFlux/timeDependentAxialProfile`
      - Fast flux model that allows prescribing a **time-dependent rod-average


Materials
---------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/offbeatLib/materials/materialModel/Buffer
   generated/offbeatLib/materials/materialModel/HastelloyN
   generated/offbeatLib/materials/materialModel/Inconel600
   generated/offbeatLib/materials/materialModel/Molybdenum
   generated/offbeatLib/materials/materialModel/PyC
   generated/offbeatLib/materials/materialModel/SiC
   generated/offbeatLib/materials/materialModel/Steel1515Ti
   generated/offbeatLib/materials/materialModel/UO2
   generated/offbeatLib/materials/materialModel/UPuO2
   generated/offbeatLib/materials/materialModel/Zircaloy
   generated/offbeatLib/materials/materialModel/behavioralModels/densification/densificationEmpirical
   generated/offbeatLib/materials/materialModel/behavioralModels/densification/densificationEscore
   generated/offbeatLib/materials/materialModel/behavioralModels/densification/densificationFrapcon
   generated/offbeatLib/materials/materialModel/behavioralModels/densification/densificationModel
   generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/UO2meltingMatpro
   generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/UPuO2meltingMagni2020
   generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/ZircaloyOverstrainBison
   generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/ZircaloyOverstressBison
   generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/ZircaloyPlasticInstabilityBison
   generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/ZircaloyRIAJernkvistModified
   generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/Zircaloy_CSED_RIA_EPRI
   generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/combinedFailureCriteria
   generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/failureModel
   generated/offbeatLib/materials/materialModel/behavioralModels/phaseTransition/phaseTransitionModel
   generated/offbeatLib/materials/materialModel/behavioralModels/phaseTransition/phaseTransitionZircaloyDynamic
   generated/offbeatLib/materials/materialModel/behavioralModels/relocation/relocationEscore
   generated/offbeatLib/materials/materialModel/behavioralModels/relocation/relocationFrapcon
   generated/offbeatLib/materials/materialModel/behavioralModels/relocation/relocationModel
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/constantSwelling
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingCorrelationPyC
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingFBRMOX
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingFeCrAl
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingFrapcon
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingGrowthAIM11515Ti
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingGrowthBisonZircaloy
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingGrowthGeneralized1515Ti
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingGrowthMatproZircaloy
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingMatpro
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingModel
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingParfumeBuffer
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingParfumePyC
   generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingWrightShamHastelloyN
   generated/offbeatLib/materials/materialModel/constantMaterial
   generated/offbeatLib/materials/materialModel/damageModel/damageModel
   generated/offbeatLib/materials/materialModel/damageModel/isotropicCracking
   generated/offbeatLib/materials/materialModel/damageModel/mazarsDamageModel
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/PoissonRatioConstant
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/PoissonRatioMatproZircaloy
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/PoissonRatioModel
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/PoissonRatioTobbe1515Ti
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/constantPoissonRatioMolybdenum
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/constantPoissonRatioUO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/constantPoissonRatioUPuO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/constantPoissonRatioZircaloy
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusConstant
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusHofmanD9
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusMatproUO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusMatproUPuO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusMatproZircaloy
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusModel
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusMolybdenum
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusParfumeBuffer
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusParfumePyC
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusParfumeSiC
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusSckCenUPuO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusSneadSiC
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusTobbe1515Ti
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusWatrousHastelloyN
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityConstant
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityMatproUO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityModel
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityMolybdenum
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityNfirUO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityParfumeBuffer
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityParfumeSiC
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityRelapZircaloy
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivitySwindemanHastelloyN
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityTobbe1515Ti
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUO2IFA601
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2Brancheria
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2Kato
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2LanningBeyer
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2MagniMAMOX
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2Philipponneau
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/constantDensityMolybdenum
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/constantDensityUO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/constantDensityUPuO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/densityConstant
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/densityIaeaZircaloy
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/densityModel
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/densitySchumann1515Ti
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/constantEmissivityMolybdenum
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/constantEmissivityZircaloy
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/emissivityConstant
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/emissivityModel
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/emissivityRelapUO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityBanerjee1515Ti
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityConstant
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityFinkUPuO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityIaeaZircaloy
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityMatproUO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityMatproUPuO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityMatproZircaloy
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityModel
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityMolybdenum
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacitySneadSiC
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionConstant
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionGehr1515Ti
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionLemehovUPuO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMAMOX
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMartinUPuO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMatproUO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMatproUPuO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMatproZircaloy
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionModel
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMolybdenum
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionParfumeBuffer
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionParfumePyC
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionParfumeSiC
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionRelapUO2
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionSneadSiC
   generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionSwindemanHastelloyN

.. list-table::
    :widths: 50 50

    * - :doc:`generated/offbeatLib/materials/materialModel/Buffer`
      - The `Buffer` material model represents the porous buffer layer used in TRISO
    * - :doc:`generated/offbeatLib/materials/materialModel/HastelloyN`
      - The `HastelloyN` material model represents Hastelloy-N structural material
    * - :doc:`generated/offbeatLib/materials/materialModel/Inconel600`
      - The `Inconel600` material model provides temperature-dependent correlations
    * - :doc:`generated/offbeatLib/materials/materialModel/Molybdenum`
      - The `Molybdenum` material model represents molybdenum structural material
    * - :doc:`generated/offbeatLib/materials/materialModel/PyC`
      - The `PyC` material model represents pyrolytic carbon used in TRISO fuel
    * - :doc:`generated/offbeatLib/materials/materialModel/SiC`
      - The `SiC` material model represents silicon carbide structural material
    * - :doc:`generated/offbeatLib/materials/materialModel/Steel1515Ti`
      - The `Steel1515Ti` material model represents the austenitic Steel 15-15 Ti
    * - :doc:`generated/offbeatLib/materials/materialModel/UO2`
      - The `UO2` material model represents UO:math:`_2` nuclear fuel
    * - :doc:`generated/offbeatLib/materials/materialModel/UPuO2`
      - The `UPuO2` material model represents (U,Pu)O:math:`_2` (MOX-like) nuclear fuel
    * - :doc:`generated/offbeatLib/materials/materialModel/Zircaloy`
      - The `Zircaloy` material model represents Zircaloy cladding
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/densification/densificationEmpirical`
      - Empirical densification model
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/densification/densificationEscore`
      - Densification model derived from the ESCORE correlation for UO:math:`_2` fuel,
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/densification/densificationFrapcon`
      - Densification model derived from FRAPCON correlations for UO:math:`_2` fuel
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/densification/densificationModel`
      - Base class for densification models
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/UO2meltingMatpro`
      - Model to check failure of UO2 based on a limit melting temperature from
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/UPuO2meltingMagni2020`
      - Model to check failure of UPuO2 based on a limit melting temperature from
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/ZircaloyOverstrainBison`
      - Failure criterion based on an overstrain limit for Zircaloy cladding, inspired
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/ZircaloyOverstressBison`
      - Burst overstress criterion for Zircaloy-4 derived from Bison code
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/ZircaloyPlasticInstabilityBison`
      - Plastic instability failure criterion for Zircaloy cladding inspired by BISON
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/ZircaloyRIAJernkvistModified`
      - Modified Jernkvist failure criterion for Zircaloy cladding during RIA
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/Zircaloy_CSED_RIA_EPRI`
      - Clad failure criterion during the PCMI phase of a RIA transient based on the strain energy density (SED)
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/combinedFailureCriteria`
      - Criterion used to combine multiple failure criteria
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/failureModels/failureModel`
      - Mother class for materials failure criteria
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/phaseTransition/phaseTransitionModel`
      - Base class for phase transition models
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/phaseTransition/phaseTransitionZircaloyDynamic`
      - Dynamic beta-phase transition model for Zircaloy-based claddings, derived from
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/relocation/relocationEscore`
      - Fuel relocation model based on the ESCORE correlation, as documented in the
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/relocation/relocationFrapcon`
      - Fuel relocation model based on the FRAPCON formulation
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/relocation/relocationModel`
      - Base class for fuel relocation models
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/constantSwelling`
      - Class caculating the swelling with a provided constant swelling rate
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingCorrelationPyC`
      - Class handling irradiation-induced dimensional change eigenstrain phenomenon
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingFBRMOX`
      - Class modelling swelling strain for FBR MOX fuel from Dienst at al
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingFeCrAl`
      - Class handling swelling phenomenon for FeCrAl derived from Bison manual
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingFrapcon`
      - Class modelling swelling phenomenon derived from Frapcon
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingGrowthAIM11515Ti`
      - Class modelling the void swelling growth phenomenon for 15-15 Ti cladding
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingGrowthBisonZircaloy`
      - Class modelling the irradiation growth phenomenon derived from Moose documentation
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingGrowthGeneralized1515Ti`
      - Class modelling the void swelling growth phenomenon for 15-15 Ti cladding
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingGrowthMatproZircaloy`
      - Class modelling the irradiation growth phenomenon according to Matpro
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingMatpro`
      - Class modelling swelling phenomenon derived from Frapcon
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingModel`
      - Parent class for swelling model
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingParfumeBuffer`
      - Class handling irradiation-induced dimensional change phenomenon for Buffer
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingParfumePyC`
      - Class handling irradiation-induced dimensional change eigenstrain phenomenon
    * - :doc:`generated/offbeatLib/materials/materialModel/behavioralModels/swelling/swellingWrightShamHastelloyN`
      - Class modelling the void swelling phenomenon for HastelloyN cladding
    * - :doc:`generated/offbeatLib/materials/materialModel/constantMaterial`
      - The `constant` material model allows the user to prescribe constant
    * - :doc:`generated/offbeatLib/materials/materialModel/damageModel/damageModel`
      - Base class for damage models
    * - :doc:`generated/offbeatLib/materials/materialModel/damageModel/isotropicCracking`
      - Isotropic cracking damage model
    * - :doc:`generated/offbeatLib/materials/materialModel/damageModel/mazarsDamageModel`
      - Mazars scalar damage model
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/PoissonRatioConstant`
      - Model for constant Poisson Ratio
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/PoissonRatioMatproZircaloy`
      - Model for Zircaloy Poisson's Ratio from Matprov11
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/PoissonRatioModel`
      - Mother class for PoissonRatio models
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/PoissonRatioTobbe1515Ti`
      - Class modelling Poisson's ratio of 15-15 Ti cladding material based on Tobbe
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/constantPoissonRatioMolybdenum`
      - Class to set Mo Poisson's Ratio to a constant input value
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/constantPoissonRatioUO2`
      - Class to set UO2 Poisson's Ratio to a constant input value
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/constantPoissonRatioUPuO2`
      - Class modelling the constant Poisson's ratio of UPuO2 MOX fuel from
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/constantPoissonRatioZircaloy`
      - Class to set Zircaloy Poisson's Ratio to a constant input value
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusConstant`
      - Model for constant Young modulus
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusHofmanD9`
      - Class modelling the Young's modulus of D9 Steel cladding using the Hofman
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusMatproUO2`
      - Class modelling Young Modulus of UO2 fuel from Matprov11
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusMatproUPuO2`
      - Class modelling the Young's modulus of (U,Pu)O2 MOX fuel
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusMatproZircaloy`
      - Class modelling Young Modulus of Zircaloy from Matprov11
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusModel`
      - Mother class for YoungModulus models
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusMolybdenum`
      - Class modelling Young Modulus of Molybdenum from Bison manual
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusParfumeBuffer`
      - Class modelling Young Modulus of Bufffer from Parfume
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusParfumePyC`
      - Class modelling Young Modulus of PyC from Parfume
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusParfumeSiC`
      - Class modelling Young Modulus of SiC with the Interpolation from Parfume
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusSckCenUPuO2`
      - Correlation for Young's modulus of (U,Pu)O2 MOX fuel from SCK-CEN
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusSneadSiC`
      - Class modelling Young Modulus of SiC from Snead et al
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusTobbe1515Ti`
      - Class modelling the Young's modulus of 15-15 Ti using the Tobbe correlation
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/YoungModulusWatrousHastelloyN`
      - Class modelling Young Modulus of HN from work of Watrous
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityConstant`
      - The `constant` conductivity model assigns a constant thermal conductivity
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityMatproUO2`
      - The `UO2Matpro` conductivity model implements a UO:math:`_2` thermal conductivity
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityModel`
      - Mother class for conductivity models
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityMolybdenum`
      - The `Molybdenum` conductivity model provides a temperature-dependent thermal
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityNfirUO2`
      - The `UO2Nfir` conductivity model implements a UO:math:`_2` thermal conductivity
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityParfumeBuffer`
      - The `BufferParfume` conductivity model provides the thermal conductivity of
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityParfumeSiC`
      - The `SiCParfume` conductivity model provides a temperature-dependent thermal
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityRelapZircaloy`
      - The `ZircaloyRelap` conductivity model provides a temperature-dependent
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivitySwindemanHastelloyN`
      - Thermal conductivity correlation for Hastelloy-N derived from the work of
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityTobbe1515Ti`
      - Thermal conductivity correlation for 15-15Ti steel based on the formulation
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUO2IFA601`
      - Thermal conductivity model for UO₂ fuel based on the IFA-601 formulation
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2Brancheria`
      - Thermal conductivity correlation for MOX fuel (U-Pu-O₂) based on the
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2Kato`
      - Thermal conductivity correlation for MOX fuel (U-Pu-O₂) based on the
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2LanningBeyer`
      - Thermal conductivity correlation for MOX fuel (U-Pu-O₂) based on the
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2MagniMAMOX`
      - Thermal conductivity correlation for MA-bearing MOX fuel based on the
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/conductivity/conductivityUPuO2Philipponneau`
      - Thermal conductivity correlation for MOX fuel (U-Pu-O₂) based on the
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/constantDensityMolybdenum`
      - Class to set Molybdenum density to a constant input value
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/constantDensityUO2`
      - Class to set UO2 density to a constant input value
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/constantDensityUPuO2`
      - Class modelling the constant density of (U,Pu)O2 MOX fuel
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/densityConstant`
      - Model for constant density
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/densityIaeaZircaloy`
      - Class modelling Zircaloy density from Iaea
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/densityModel`
      - Mother class for density models
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/densitySchumann1515Ti`
      - Class modelling the density evolution of 15-15Ti cladding material through
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/constantEmissivityMolybdenum`
      - Class to set Molybdenum emissivity to a constant input value
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/constantEmissivityZircaloy`
      - Class to set Zircaloy emissivity to a constant input value
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/emissivityConstant`
      - Model for constant emissivity
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/emissivityModel`
      - Mother class for emissivity models
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/emissivityRelapUO2`
      - UO2 emissivity model derived from Relap
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityBanerjee1515Ti`
      - Correlation for 15-15 Ti heat capacity from Banerjee et al
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityConstant`
      - Model for constant heat capacity
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityFinkUPuO2`
      - Heat Capacity model for (U,Pu)O2 derived from Fink
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityIaeaZircaloy`
      - Correlation for Zircaloy heat capacity from Iaea
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityMatproUO2`
      - Heat Capacity model for UO2 derived from Matprov11
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityMatproUPuO2`
      - Heat Capacity model for (U,Pu)O2 derived from Matprov11
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityMatproZircaloy`
      - Correlation for Zircaloy heat capacity from Matpro
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityModel`
      - Mother class for heatCapacity models
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacityMolybdenum`
      - Heat capacity correlation model `Molybdenum`
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/heatCapacity/heatCapacitySneadSiC`
      - Correlation for SiC heat capacity from Snead et al
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionConstant`
      - Model for constant thermal expansion coefficient
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionGehr1515Ti`
      - Class modelling the thermal expansion of 15-15 Ti cladding through the
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionLemehovUPuO2`
      - Class modelling thermal expansion of (U,Pu)O2 MOX fuel from Lemehov(2020)
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMAMOX`
      - Class modelling  isotropic thermal expansion in MA-MOX fuel (for Pu = 0
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMartinUPuO2`
      - Class modelling thermal expansion of MOX fuel according to Martin
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMatproUO2`
      - Class modelling thermal expansion of UO2 fuel from Matprov11
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMatproUPuO2`
      - Class modelling thermal expansion of (U,Pu)O2 MOX fuel from Matprov11
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMatproZircaloy`
      - Class modelling thermal expansion of UO2 fuel from Matprov11
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionModel`
      - Mother class for thermalExpansion models
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionMolybdenum`
      - Class modelling thermal expansion of Molybdenum
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionParfumeBuffer`
      - Class modelling the thermal expansion of Buffer through the code Parfume
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionParfumePyC`
      - Class modelling the transversly isotropic thermal expansion of PyC through
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionParfumeSiC`
      - Class modelling the thermal expansion of SiC with a constant value 4
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionRelapUO2`
      - Class modelling thermal expansion of UO2 fuel derived from Relap
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionSneadSiC`
      - Class modelling the thermal expansion of SiC with a value from Snead
    * - :doc:`generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/thermalExpansion/thermalExpansionSwindemanHastelloyN`
      - Class modelling thermal expansion of H-N from Swinderman


Corrosion and Oxidation Models
------------------------------

.. toctree::
   :hidden:
   :maxdepth: 1


.. list-table::
    :widths: 50 50



Gap Gas Models
--------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/offbeatLib/gapGasModel/gapFrapcon
   generated/offbeatLib/gapGasModel/gapGasModel
   generated/offbeatLib/gapGasModel/gapGasTimeTabulated
   generated/offbeatLib/gapGasModel/gapTRISO

.. list-table::
    :widths: 50 50

    * - :doc:`generated/offbeatLib/gapGasModel/gapFrapcon`
      - Gap gas model that computes gap gas composition, pressure, temperature,
    * - :doc:`generated/offbeatLib/gapGasModel/gapGasModel`
      - Base gap gas model class
    * - :doc:`generated/offbeatLib/gapGasModel/gapGasTimeTabulated`
      - Gap gas model class that prescribes **time-dependent gap gas
    * - :doc:`generated/offbeatLib/gapGasModel/gapTRISO`
      - Gap gas model class that computes gas composition, volume, temperature, and


Time Handling
-------------

.. toctree::
   :hidden:
   :maxdepth: 1


.. list-table::
    :widths: 50 50



Global Options
--------------

.. toctree::
   :hidden:
   :maxdepth: 1


.. list-table::
    :widths: 50 50



----------------
Function Objects
----------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/functionObjects/TBulk/TBulk
   generated/functionObjects/fgr/fgr
   generated/functionObjects/fieldDiffExtents/fieldDiffExtents
   generated/functionObjects/massFlow/massFlow
   generated/functionObjects/patchScalarFieldValue/patchScalarFieldValue
   generated/functionObjects/pressureDrop/pressureDrop
   generated/functionObjects/rodPressure/rodPressure
   generated/functionObjects/stopIfMaxFieldDiff/stopIfMaxFieldDiff

.. list-table::
    :widths: 50 50

    * - :doc:`generated/functionObjects/TBulk/TBulk`
      - Calculates TBulk at a faceSet, faceZone or  patch
    * - :doc:`generated/functionObjects/fgr/fgr`
      - Prints the fgr% vs time
    * - :doc:`generated/functionObjects/fieldDiffExtents/fieldDiffExtents`
      - Calculates the spatial minimum and maximum extents of a difference between
    * - :doc:`generated/functionObjects/massFlow/massFlow`
      - Calculates the total mass flux in kg/s through a faceSet, faceZone or patch
    * - :doc:`generated/functionObjects/patchScalarFieldValue/patchScalarFieldValue`
      - Writes the values of a fvPatchScalarField
    * - :doc:`generated/functionObjects/pressureDrop/pressureDrop`
      - Calculates pressure drops between two patches of face sets
    * - :doc:`generated/functionObjects/rodPressure/rodPressure`
      - Prints the rod inner pressure vs time
    * - :doc:`generated/functionObjects/stopIfMaxFieldDiff/stopIfMaxFieldDiff`
      - Stops the simulation when max(field1-field2) > 0 and prints out the


-------------------
Boundary Conditions
-------------------



Neutronics
----------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/fvPatchFields/neutronics/albedoSP3/albedoSP3FvPatchField

.. list-table::
    :widths: 50 50

    * - :doc:`generated/fvPatchFields/neutronics/albedoSP3/albedoSP3FvPatchField`
      - Albedo boundary condition for SP3 or diffusion calculations


Thermal-hydraulics
------------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/fvPatchFields/thermalHydraulics/NusseltThermalBaffle1D/NusseltThermalBaffle1DFvPatchScalarField
   generated/fvPatchFields/thermalHydraulics/blackBodyRadiation/blackBodyRadiationFvPatchScalarField
   generated/fvPatchFields/thermalHydraulics/fixedMassFlowRate/fixedMassFlowRateFvPatchVectorField
   generated/fvPatchFields/thermalHydraulics/mappedDarcyVelocity/mappedDarcyVelocityFvPatchVectorField
   generated/fvPatchFields/thermalHydraulics/parabolicVelocityPatchField/parabolicVelocityFvPatchVectorField
   generated/fvPatchFields/thermalHydraulics/timeFieldTable/timeFieldTableFvPatchScalarField
   generated/fvPatchFields/thermalHydraulics/velocityRundown/velocityRundownFvPatchVectorField

.. list-table::
    :widths: 50 50

    * - :doc:`generated/fvPatchFields/thermalHydraulics/NusseltThermalBaffle1D/NusseltThermalBaffle1DFvPatchScalarField`
      - This BC models heat conduction through a thin 1-D baffle thermally coupling
    * - :doc:`generated/fvPatchFields/thermalHydraulics/blackBodyRadiation/blackBodyRadiationFvPatchScalarField`
      - This boundary condition provides a simplified black body radiation condition
    * - :doc:`generated/fvPatchFields/thermalHydraulics/fixedMassFlowRate/fixedMassFlowRateFvPatchVectorField`
      - Similar to OpenFOAM's flowRateInletVelocity, but renormalizes the
    * - :doc:`generated/fvPatchFields/thermalHydraulics/mappedDarcyVelocity/mappedDarcyVelocityFvPatchVectorField`
      - Boundary condition implementing a mapped velocity interface that preserves
    * - :doc:`generated/fvPatchFields/thermalHydraulics/parabolicVelocityPatchField/parabolicVelocityFvPatchVectorField`
      - Boundary condition prescribing a parabolic fixedValue velocity profile on
    * - :doc:`generated/fvPatchFields/thermalHydraulics/timeFieldTable/timeFieldTableFvPatchScalarField`
      - A time‑dependent fixedValue scalar patch field that interpolates between
    * - :doc:`generated/fvPatchFields/thermalHydraulics/velocityRundown/velocityRundownFvPatchVectorField`
      - Time-dependent velocity inlet boundary condition that scales an initial


Thermo-mechanics
----------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/fvPatchFields/thermoMechanics/tractionDisplacement/GFTractionDisplacementFvPatchVectorField
   generated/fvPatchFields/thermoMechanics/tractionDisplacement/gapContactFvPatchVectorField

.. list-table::
    :widths: 50 50

    * - :doc:`generated/fvPatchFields/thermoMechanics/tractionDisplacement/GFTractionDisplacementFvPatchVectorField`
      - Fixed traction boundary condition for the standard linear elastic, fixed
    * - :doc:`generated/fvPatchFields/thermoMechanics/tractionDisplacement/gapContactFvPatchVectorField`
      - Fixed traction boundary condition for the standard linear elastic, fixed


Thermo-mechanics
----------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/offbeatLib/fvPatchFields/tractionDisplacement/gapContactFvPatchVectorField
   generated/offbeatLib/fvPatchFields/calculatedTotalField/calculatedTotalDisplacementFvPatchVectorField
   generated/offbeatLib/fvPatchFields/codedFixedTraction/codedFixedGradientFvPatchField
   generated/offbeatLib/fvPatchFields/codedFixedTraction/codedTractionDisplacementFvPatchVectorField
   generated/offbeatLib/fvPatchFields/convectiveHTC/convectiveFromFluidFvPatchScalarField
   generated/offbeatLib/fvPatchFields/convectiveHTC/convectiveHTCFvPatchScalarField
   generated/offbeatLib/fvPatchFields/convectiveHTC/fmiAxialProfileHTCfvPatchScalarField
   generated/offbeatLib/fvPatchFields/convectiveHTC/timeDependentAxialProfileHTCfvPatchScalarField
   generated/offbeatLib/fvPatchFields/coolantChannel/NaCoolantChannelfvPatchScalarField
   generated/offbeatLib/fvPatchFields/coolantChannel/coolantChannelRIAfvPatchScalarField
   generated/offbeatLib/fvPatchFields/coolantChannel/coolantChannelfvPatchScalarField
   generated/offbeatLib/fvPatchFields/extAxialPatch/extAxialPatch
   generated/offbeatLib/fvPatchFields/extrapolatedFixedValue/extrapolatedFixedValueFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedDisplacement/fixedDisplacementFvPatchVectorField
   generated/offbeatLib/fvPatchFields/fixedDisplacementZeroShear/fixedDisplacementZeroShearFvPatchVectorField
   generated/offbeatLib/fvPatchFields/fixedDisplacementZeroShear/unilateralContactFvPatchVectorField
   generated/offbeatLib/fvPatchFields/fixedHeatFlux/axialProfileHeatFluxFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedHeatFlux/fixedHeatFluxFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedTemperature/axialProfileFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedTemperature/azimuthalProfileFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedTemperature/fixedTemperatureFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedTemperature/fmiAxialProfileFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedTemperature/timeDependentAxialAzimuthalProfileFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedTemperature/timeDependentAxialProfileFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedTemperature/timeDependentAzimuthalProfileFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedTemperature/timeDependentTemperatureFvPatchScalarField
   generated/offbeatLib/fvPatchFields/fixedTemperature/xzTemperatureProfileFvPatchScalarField
   generated/offbeatLib/fvPatchFields/gaussianLaser/gaussianLaserFvPatchScalarField
   generated/offbeatLib/fvPatchFields/implicitContact/implicitGapContactFvPatchVectorField
   generated/offbeatLib/fvPatchFields/multiRegion/regionCoupledTemperatureFvPatchScalarField
   generated/offbeatLib/fvPatchFields/radiativeConvectiveSink/radiativeConvectiveSinkFvPatchScalarField
   generated/offbeatLib/fvPatchFields/regionCoupledFvPatchScalarField
   generated/offbeatLib/fvPatchFields/resistiveLayer/resistiveLayerFvPatchScalarField
   generated/offbeatLib/fvPatchFields/solidDirectionMixed/solidDirectionMixedFvPatchVectorField
   generated/offbeatLib/fvPatchFields/temperatureCoupled/fuelRodGapFalconFvPatchScalarField
   generated/offbeatLib/fvPatchFields/temperatureCoupled/fuelRodGapFvPatchScalarField
   generated/offbeatLib/fvPatchFields/temperatureCoupled/resistiveGapFvPatchScalarField
   generated/offbeatLib/fvPatchFields/temperatureCoupled/temperatureCoupledFvPatchScalarField
   generated/offbeatLib/fvPatchFields/temperatureCoupled/trisoGapFvPatchScalarField
   generated/offbeatLib/fvPatchFields/timeDependentAverageMapped/timeDependentAverageMappedFvPatchFields
   generated/offbeatLib/fvPatchFields/tractionDisplacement/contactFvPatchVectorField
   generated/offbeatLib/fvPatchFields/tractionDisplacement/coolantPressureFvPatchVectorField
   generated/offbeatLib/fvPatchFields/tractionDisplacement/fixedPointLoadFvPatchVectorField
   generated/offbeatLib/fvPatchFields/tractionDisplacement/fixedTorqueFvPatchVectorField
   generated/offbeatLib/fvPatchFields/tractionDisplacement/gapPressureFvPatchVectorField
   generated/offbeatLib/fvPatchFields/tractionDisplacement/plenumSpringPressureFvPatchVectorField
   generated/offbeatLib/fvPatchFields/tractionDisplacement/topCladRingPressureFvPatchVectorField
   generated/offbeatLib/fvPatchFields/tractionDisplacement/tractionDisplacementFvPatchVectorField
   generated/offbeatLib/fvPatchFields/zeroCurrent/hydrogenTransportFvPatchScalarField
   generated/offbeatLib/fvPatchFields/zeroCurrent/oxidePickupFractionFvPatchScalarField
   generated/offbeatLib/fvPatchFields/zeroCurrent/porosityOutletFvPatchScalarField
   generated/offbeatLib/fvPatchFields/zeroCurrent/zeroCurrentActinidesRedistributionFvPatchScalarField

.. list-table::
    :widths: 50 50

    * - :doc:`generated/offbeatLib/fvPatchFields/tractionDisplacement/gapContactFvPatchVectorField`
      - Explicit penalty-based contact boundary condition for a pair of
    * - :doc:`generated/offbeatLib/fvPatchFields/calculatedTotalField/calculatedTotalDisplacementFvPatchVectorField`
      - Internal boundary condition used as the **default** patch type for the total
    * - :doc:`generated/offbeatLib/fvPatchFields/codedFixedTraction/codedFixedGradientFvPatchField`
      - Generic coded fixed-gradient boundary condition that constructs a new
    * - :doc:`generated/offbeatLib/fvPatchFields/codedFixedTraction/codedTractionDisplacementFvPatchVectorField`
      - User-defined traction boundary condition for the displacement field, derived
    * - :doc:`generated/offbeatLib/fvPatchFields/convectiveHTC/convectiveFromFluidFvPatchScalarField`
      - Mixed boundary condition for coupling a solid heat conduction region to an
    * - :doc:`generated/offbeatLib/fvPatchFields/convectiveHTC/convectiveHTCFvPatchScalarField`
      - Convective heat-sink boundary condition defined by a heat transfer coefficient
    * - :doc:`generated/offbeatLib/fvPatchFields/convectiveHTC/fmiAxialProfileHTCfvPatchScalarField`
      - Convective heat-sink boundary condition where both the axial locations and the
    * - :doc:`generated/offbeatLib/fvPatchFields/convectiveHTC/timeDependentAxialProfileHTCfvPatchScalarField`
      - Convective heat-sink boundary condition where both the sink temperature
    * - :doc:`generated/offbeatLib/fvPatchFields/coolantChannel/NaCoolantChannelfvPatchScalarField`
      - Coolant sub-channel boundary condition for sodium-cooled fuel rods
    * - :doc:`generated/offbeatLib/fvPatchFields/coolantChannel/coolantChannelRIAfvPatchScalarField`
      - Coolant channel BC for Reactivity Initiated Accident (RIA) transients
    * - :doc:`generated/offbeatLib/fvPatchFields/coolantChannel/coolantChannelfvPatchScalarField`
      - Full 1-D multi-phase coolant channel boundary condition
    * - :doc:`generated/offbeatLib/fvPatchFields/extAxialPatch/extAxialPatch`
      - FMI function object (implemented as a fvPatchField) that samples field
    * - :doc:`generated/offbeatLib/fvPatchFields/extrapolatedFixedValue/extrapolatedFixedValueFvPatchScalarField`
      - Extrapolates the internal field to the boundary and applies it as a fixed
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedDisplacement/fixedDisplacementFvPatchVectorField`
      - Fixes the displacement on a patch to a constant or time-dependent vector value
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedDisplacementZeroShear/fixedDisplacementZeroShearFvPatchVectorField`
      - Fixes the displacement component **normal** to the patch while leaving the
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedDisplacementZeroShear/unilateralContactFvPatchVectorField`
      - Enforces a unilateral (compression-only) contact constraint on a patch using
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedHeatFlux/axialProfileHeatFluxFvPatchScalarField`
      - Applies a time- and axially-dependent heat flux profile on a patch
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedHeatFlux/fixedHeatFluxFvPatchScalarField`
      - Applies a fixed heat flux (W/m²) to the patch as a Neumann (fixed-gradient)
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedTemperature/axialProfileFvPatchScalarField`
      - Imposes a time-independent axial temperature profile on a patch
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedTemperature/azimuthalProfileFvPatchScalarField`
      - Imposes a time-independent azimuthal temperature profile on a patch,
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedTemperature/fixedTemperatureFvPatchScalarField`
      - Fixes the temperature on a patch to a constant value
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedTemperature/fmiAxialProfileFvPatchScalarField`
      - Imposes a time- and axially-dependent temperature profile received from an
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedTemperature/timeDependentAxialAzimuthalProfileFvPatchScalarField`
      - Imposes a time-, axially-, and azimuthally-dependent temperature profile on
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedTemperature/timeDependentAxialProfileFvPatchScalarField`
      - Imposes a time- and axially-dependent temperature profile on a patch
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedTemperature/timeDependentAzimuthalProfileFvPatchScalarField`
      - Imposes a time- and azimuthally-dependent temperature profile on a patch,
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedTemperature/timeDependentTemperatureFvPatchScalarField`
      - Imposes a time-dependent uniform temperature on a patch, read from a
    * - :doc:`generated/offbeatLib/fvPatchFields/fixedTemperature/xzTemperatureProfileFvPatchScalarField`
      - Imposes a temperature profile on a patch that varies along the x- and
    * - :doc:`generated/offbeatLib/fvPatchFields/gaussianLaser/gaussianLaserFvPatchScalarField`
      - Prescribes a Gaussian laser intensity profile on a patch as a fixed heat flux
    * - :doc:`generated/offbeatLib/fvPatchFields/implicitContact/implicitGapContactFvPatchVectorField`
      - Implicit penalty-based contact boundary condition for a pair of
    * - :doc:`generated/offbeatLib/fvPatchFields/multiRegion/regionCoupledTemperatureFvPatchScalarField`
      - Mixed boundary condition for temperature coupling between two regions in a
    * - :doc:`generated/offbeatLib/fvPatchFields/radiativeConvectiveSink/radiativeConvectiveSinkFvPatchScalarField`
      - Heat-sink boundary condition combining convective and radiative heat transfer
    * - :doc:`generated/offbeatLib/fvPatchFields/regionCoupledFvPatchScalarField`
      - General region-coupled patch field for scalar quantities
    * - :doc:`generated/offbeatLib/fvPatchFields/resistiveLayer/resistiveLayerFvPatchScalarField`
      - Corrects the boundary temperature to account for the additional thermal
    * - :doc:`generated/offbeatLib/fvPatchFields/solidDirectionMixed/solidDirectionMixedFvPatchVectorField`
      - Internal base class extending OpenFOAM's ``directionMixedFvPatchVectorField``
    * - :doc:`generated/offbeatLib/fvPatchFields/temperatureCoupled/fuelRodGapFalconFvPatchScalarField`
      - Coupled temperature BC for a standard nuclear fuel-rod gap (pellet–cladding
    * - :doc:`generated/offbeatLib/fvPatchFields/temperatureCoupled/fuelRodGapFvPatchScalarField`
      - Coupled temperature BC for a standard nuclear fuel-rod gap (pellet–cladding
    * - :doc:`generated/offbeatLib/fvPatchFields/temperatureCoupled/resistiveGapFvPatchScalarField`
      - Coupled temperature BC with a **fixed** gap conductance
    * - :doc:`generated/offbeatLib/fvPatchFields/temperatureCoupled/temperatureCoupledFvPatchScalarField`
      - Coupled temperature boundary condition that enforces thermal continuity
    * - :doc:`generated/offbeatLib/fvPatchFields/temperatureCoupled/trisoGapFvPatchScalarField`
      - Coupled temperature BC for the spherical gap between TRISO particle layers
    * - :doc:`generated/offbeatLib/fvPatchFields/timeDependentAverageMapped/timeDependentAverageMappedFvPatchFields`
      - Time-dependent, area-averaged mapped boundary condition
    * - :doc:`generated/offbeatLib/fvPatchFields/tractionDisplacement/contactFvPatchVectorField`
      - Penalty-based contact boundary condition for a pair of
    * - :doc:`generated/offbeatLib/fvPatchFields/tractionDisplacement/coolantPressureFvPatchVectorField`
      - Applies coolant pressure as a displacement-field traction
    * - :doc:`generated/offbeatLib/fvPatchFields/tractionDisplacement/fixedPointLoadFvPatchVectorField`
      - Applies a concentrated point load by distributing the specified force over
    * - :doc:`generated/offbeatLib/fvPatchFields/tractionDisplacement/fixedTorqueFvPatchVectorField`
      - Applies a fixed torque (N·m) distributed uniformly over the boundary faces
    * - :doc:`generated/offbeatLib/fvPatchFields/tractionDisplacement/gapPressureFvPatchVectorField`
      - Applies the gap gas pressure (computed by the ``gapGas`` model) as a normal
    * - :doc:`generated/offbeatLib/fvPatchFields/tractionDisplacement/plenumSpringPressureFvPatchVectorField`
      - Models a plenum spring acting axially between the top of the fuel column and
    * - :doc:`generated/offbeatLib/fvPatchFields/tractionDisplacement/topCladRingPressureFvPatchVectorField`
      - Applies a pressure on an annular (ring) surface defined by inner and outer
    * - :doc:`generated/offbeatLib/fvPatchFields/tractionDisplacement/tractionDisplacementFvPatchVectorField`
      - Applies a fixed or time-dependent traction (force per unit area) and/or
    * - :doc:`generated/offbeatLib/fvPatchFields/zeroCurrent/hydrogenTransportFvPatchScalarField`
      - Zero-current boundary condition for the dissolved hydrogen concentration
    * - :doc:`generated/offbeatLib/fvPatchFields/zeroCurrent/oxidePickupFractionFvPatchScalarField`
      - Zero-current boundary condition for hydrogen transport, similar to
    * - :doc:`generated/offbeatLib/fvPatchFields/zeroCurrent/porosityOutletFvPatchScalarField`
      - Outlet boundary condition for porosity transport
    * - :doc:`generated/offbeatLib/fvPatchFields/zeroCurrent/zeroCurrentActinidesRedistributionFvPatchScalarField`
      - Zero-flux (zero-current) boundary condition for actinide redistribution


------------
Multi-region
------------



Loop Models
-----------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/multiRegion/loop/loopModels/CHTLoop/CHTLoop
   generated/multiRegion/loop/loopModels/FSILoop/FSILoop
   generated/multiRegion/loop/loopModels/picardLoop/picardLoop
   generated/multiRegion/loop/loopModels/picardLoopNoFluid/picardLoopNoFluid

.. list-table::
    :widths: 50 50

    * - :doc:`generated/multiRegion/loop/loopModels/CHTLoop/CHTLoop`
      - This class implements a loop for the conjugate heat transfer (CHT) problems
    * - :doc:`generated/multiRegion/loop/loopModels/FSILoop/FSILoop`
      - This class implements a dedicated Fluid–Structure Interaction (FSI) solver
    * - :doc:`generated/multiRegion/loop/loopModels/picardLoop/picardLoop`
      - This class creates a multiphysics tightly coupled loop, made of an arbitrary
    * - :doc:`generated/multiRegion/loop/loopModels/picardLoopNoFluid/picardLoopNoFluid`
      - Identical to the picardLoop, but it does not solve the fluid-mechancs equations at


Mesh Handler
------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/multiRegion/meshHandler/mergeOrSplitBaffles/mergeOrSplitBaffles
   generated/multiRegion/meshHandler/meshHandler
   generated/multiRegion/meshHandler/meshHandlerTemplates

.. list-table::
    :widths: 50 50

    * - :doc:`generated/multiRegion/meshHandler/mergeOrSplitBaffles/mergeOrSplitBaffles`
      - Detects boundary faces that share points (baffles)
    * - :doc:`generated/multiRegion/meshHandler/meshHandler`
      - Class to hold all the region meshes and perform the volumetric mappings
    * - :doc:`generated/multiRegion/meshHandler/meshHandlerTemplates`
      - meshHandlerTemplates model


Region Solvers
--------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/multiRegion/regionSolvers/regionSolvers

.. list-table::
    :widths: 50 50

    * - :doc:`generated/multiRegion/regionSolvers/regionSolvers`
      - Class to hold the lists of region meshes and solvers


Solver
------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/multiRegion/solver/solver

.. list-table::
    :widths: 50 50

    * - :doc:`generated/multiRegion/solver/solver`
      - Abstract base class for run-time selectable region solvers


-----
Utils
-----



Profiles
--------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/profiles/timeProfile/timeProfile

.. list-table::
    :widths: 50 50

    * - :doc:`generated/profiles/timeProfile/timeProfile`
      - Base class for time profile functions


Interpolation models
--------------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/interpolationModels/InterpolateTable/InterpolateTablesGF
   generated/interpolationModels/radialBasisFunctionInterpolation/radialBasisFunctionInterpolation

.. list-table::
    :widths: 50 50

    * - :doc:`generated/interpolationModels/InterpolateTable/InterpolateTablesGF`
      - InterpolateTablesGF model
    * - :doc:`generated/interpolationModels/radialBasisFunctionInterpolation/radialBasisFunctionInterpolation`
      - Base file for radial basis functions


Solution control
----------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/solutionControl/customPimpleControl/customPimpleControl

.. list-table::
    :widths: 50 50

    * - :doc:`generated/solutionControl/customPimpleControl/customPimpleControl`
      - Customised PIMPLE loop controller extending ``Foam::pimpleControl``


-----------------
C++ Documentation
-----------------

.. toctree::
    :hidden:
    :maxdepth: 1
    yaml_progress

:doc:`yaml_progress`


------------
Multi-region
------------



Loop Models
-----------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/multiRegion/loop/loopModels/CHTLoop/CHTLoop
   generated/multiRegion/loop/loopModels/FSILoop/FSILoop
   generated/multiRegion/loop/loopModels/picardLoop/picardLoop
   generated/multiRegion/loop/loopModels/picardLoopNoFluid/picardLoopNoFluid

.. list-table::
    :widths: 50 50

    * - :doc:`generated/multiRegion/loop/loopModels/CHTLoop/CHTLoop`
      - This class implements a loop for the conjugate heat transfer (CHT) problems
    * - :doc:`generated/multiRegion/loop/loopModels/FSILoop/FSILoop`
      - This class implements a dedicated Fluid–Structure Interaction (FSI) solver
    * - :doc:`generated/multiRegion/loop/loopModels/picardLoop/picardLoop`
      - This class creates a multiphysics tightly coupled loop, made of an arbitrary
    * - :doc:`generated/multiRegion/loop/loopModels/picardLoopNoFluid/picardLoopNoFluid`
      - Identical to the picardLoop, but it does not solve the fluid-mechancs equations at


Mesh Handler
------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/multiRegion/meshHandler/mergeOrSplitBaffles/mergeOrSplitBaffles
   generated/multiRegion/meshHandler/meshHandler
   generated/multiRegion/meshHandler/meshHandlerTemplates

.. list-table::
    :widths: 50 50

    * - :doc:`generated/multiRegion/meshHandler/mergeOrSplitBaffles/mergeOrSplitBaffles`
      - Detects boundary faces that share points (baffles)
    * - :doc:`generated/multiRegion/meshHandler/meshHandler`
      - Class to hold all the region meshes and perform the volumetric mappings
    * - :doc:`generated/multiRegion/meshHandler/meshHandlerTemplates`
      - meshHandlerTemplates model


Region Solvers
--------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/multiRegion/regionSolvers/regionSolvers

.. list-table::
    :widths: 50 50

    * - :doc:`generated/multiRegion/regionSolvers/regionSolvers`
      - Class to hold the lists of region meshes and solvers


Solver
------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/multiRegion/solver/solver

.. list-table::
    :widths: 50 50

    * - :doc:`generated/multiRegion/solver/solver`
      - Abstract base class for run-time selectable region solvers


-----
Utils
-----



Profiles
--------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/profiles/timeProfile/timeProfile

.. list-table::
    :widths: 50 50

    * - :doc:`generated/profiles/timeProfile/timeProfile`
      - Base class for time profile functions


Interpolation models
--------------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/interpolationModels/InterpolateTable/InterpolateTablesGF
   generated/interpolationModels/radialBasisFunctionInterpolation/radialBasisFunctionInterpolation

.. list-table::
    :widths: 50 50

    * - :doc:`generated/interpolationModels/InterpolateTable/InterpolateTablesGF`
      - InterpolateTablesGF model
    * - :doc:`generated/interpolationModels/radialBasisFunctionInterpolation/radialBasisFunctionInterpolation`
      - Base file for radial basis functions


Solution control
----------------

.. toctree::
   :hidden:
   :maxdepth: 1

   generated/solutionControl/customPimpleControl/customPimpleControl

.. list-table::
    :widths: 50 50

    * - :doc:`generated/solutionControl/customPimpleControl/customPimpleControl`
      - Customised PIMPLE loop controller extending ``Foam::pimpleControl``


-----------------
C++ Documentation
-----------------

.. toctree::
    :hidden:
    :maxdepth: 1
    yaml_progress

:doc:`yaml_progress`
