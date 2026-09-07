.. _modules_thermalHydraulics_porousMedium_physicsModelsTwoPhase:

The *physicsModels* sub-dictionary for two-phase flows
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The *physicsModels* sub-dictionary is used in two-phase simulations to define models that describe the interactions between fluid1 and the structure, fluid2 and the structure, and fluid1 and fluid2. Several types of models can be defined:

- Fluid–structure and fluid–fluid drag models via the ``dragModels`` sub-dictionary;
- Fluid–structure and fluid–fluid heat-transfer models via the ``heatTransferModels`` sub-dictionary;
- Two-phase drag multiplier models via the ``twoPhaseDragMultiplierModel`` sub-dictionary;
- Virtual mass coefficient models via the ``virtualMassCoefficientModel`` sub-dictionary;
- Pair geometry models via the ``pairGeometryModels`` sub-dictionary, which includes:
   - Dispersion models for fluid–fluid pairs via the ``dispersionModel`` sub-dictionary;
   - Interfacial area density models for fluid–fluid pairs via the ``interfacialAreaDensityModel`` sub-dictionary;
   - Contact partition models for fluid–structure pairs via the ``contactPartitionModel`` sub-dictionary;
- Phase-change models via the ``phaseChangeModel`` sub-dictionary, which includes:
   - Latent heat models for fluid–fluid pairs via the ``latentHeatModel`` sub-dictionary;
   - Saturation models for fluid–structure pairs via the ``saturationModel`` sub-dictionary.


Available runtime-selectable models include:

.. toctree::
   :maxdepth: 1

   Fluid-structure drag models <../../../../../cppapi/generated/porousMediaModels/physicsModels/dragModels/FSDragCoefficientModels/FSDragCoefficientModel>
   Fluid-fluid drag models <../../../../../cppapi/generated/porousMediaModels/physicsModels/dragModels/FFDragCoefficientModels/FFDragCoefficientModel>
   Fluid-structure heat transfer models <../../../../../cppapi/generated/porousMediaModels/physicsModels/heatTransferModels/FSHeatTransferCoefficientModels/FSHeatTransferCoefficientModel>
   Fluid-fluid heat transfer models <../../../../../cppapi/generated/porousMediaModels/physicsModels/heatTransferModels/FFHeatTransferCoefficientModels/FFHeatTransferCoefficientModel>
   Two-phase drag multiplier models <../../../../../cppapi/generated/porousMediaModels/physicsModels/dragModels/twoPhaseDragMultiplierModels/twoPhaseDragMultiplierModel>
   Virtual mass coefficient models <../../../../../cppapi/generated/porousMediaModels/physicsModels/virtualMassModels/virtualMassCoefficientModels/virtualMassCoefficientModel>
   Dispersion models <../../../../../cppapi/generated/porousMediaModels/physicsModels/dispersionModels/dispersionModel>
   Interfacial area density models <../../../../../cppapi/generated/porousMediaModels/physicsModels/interfacialAreaModels/interfacialAreaModel>
   Contact partition models <../../../../../cppapi/generated/porousMediaModels/physicsModels/contactPartitionModels/contactPartitionModel>
   Phase change models <../../../../../cppapi/generated/porousMediaModels/physicsModels/phaseChangeModels/phaseChangeModel>
   Latent heat models <../../../../../cppapi/generated/porousMediaModels/physicsModels/latentHeatModels/latentHeatModel>
   Saturation models <../../../../../cppapi/generated/porousMediaModels/physicsModels/saturationModels/saturationModel>

.. raw:: html

   <div style="margin-top: 1.5em;"></div>


Each of these sub-dictionaries consists of a series of additional sub-dictionaries. Their properties are applied to the cell zones whose names are used as keys in the sub-dictionary. Three options exist:

- Use ``constant`` as the type and provide a constant value using the ``value`` keyword.
- Use a single available model as the type.
- Use ``byRegime`` as the type, and then select one of the available models for each regime. This option requires a :ref:`regime map <modules_thermalHydraulics_porousMedium_regimeMapModels>` to be defined.



An example dictionary is shown below.

.. code :: cpp

   physicsModels
   {
      dragModels
      {
         "liquid.vapour"
         {
               type    SchillerNaumann;
         }

         "liquid.structure"
         {
               "low:mid:top"
               {
                  type    ReynoldsPower;
                  coeff   2; // coeff A in A*Re^b
                  exp     -0.125; // coeff b in A*Re^b
               }
         }
      }

      twoPhaseDragMultiplierModel
      {
         type                Kaiser88;
         multiplierFluid     liquid;
      }

      heatTransferModels
      {
         "liquid.vapour"
         {
               "liquid"
               {
                  type    NusseltReynoldsPrandtlPower;
                  const   10;
                  coeff   0;
                  expRe   0;
                  expPr   0;
               }
               "vapour"
               {
                  type    NusseltReynoldsPrandtlPower;
                  const   10;
                  coeff   0;
                  expRe   0;
                  expPr   0;
               }
         }

         "liquid.structure"
         {
               "mid"
               {
                  type                superpositionNucleateBoiling;
                  forcedConvection
                  {
                     type            NusseltReynoldsPrandtlPower;
                     const           7.48467;
                     coeff           0.02994;
                     expRe           0.77;
                     expPr           0.77;
                  }
                  poolBoiling
                  {
                     type                    Shah;
                     useExplicitHeatFlux     false;
                  }
                  flowEnhancementFactor
                  {
                     type            COBRA-TF;
                  }
                  suppressionFactor
                  {
                     type            COBRA-TF;
                  }
               }
         }
      }

      virtualMassCoefficientModel
      {
         type    constant;
         value   0.1;
      }

      pairGeometryModels
      {
         "liquid.vapour"
         {
               dispersionModel
               {
                  type        byRegime;
                  regimeMap   "slugMist";
                  "slug"
                  {
                     type            constant;
                     dispersedPhase  "vapour";
                  }
                  "mist"
                  {
                     type            constant;
                     dispersedPhase  "liquid";
                  }
               }

               interfacialAreaDensityModel
               {
                  type        spherical;
               }
         }

         "liquid.structure"
         {
               contactPartitionModel
               {
                  type        byRegime;
                  regimeMap   "slugMist";
                  "slug"
                  {
                     type        constant;
                     value       1.0;
                  }
                  "mist"
                  {
                     type        constant;
                     value       0.1;
                  }
               }
         }
      }

      phaseChangeModel
      {
         type                heatDriven;
         mode                conductionLimited;
         correctLatentHeat   false;

         latentHeatModel
         {
               type        FinkLeibowitz;
               adjust      true;
         }

         saturationModel
         {
               type        BrowningPotter;
         }
      }
   }



.. note::

    Anisotropic pressure drops can be set using three different correlations for the three local axes (see :ref:`the physicsModels sub-dictionary <modules_thermalHydraulics_porousMedium_physicsModels>`). In addition, an anisotropic hydraulic diameter can be used (see :ref:`the structureProperties sub-dictionary <modules_thermalHydraulics_porousMedium_structureProperties>`). The anisotropy of the hydraulic diameter can be set using the keyword *localDhAnisotropy*, which is assigned a vector of three scaling factors, one for each local direction.