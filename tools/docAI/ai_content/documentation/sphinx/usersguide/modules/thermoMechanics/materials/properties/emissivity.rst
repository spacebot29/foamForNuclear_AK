Emissivity
==========

Emissivity describes the ability of a material surface to emit thermal
radiation. It is used by radiative heat-transfer models in OFFBEAT and
by the thermo-mechanics module used in multiphysics GeN-Foam
simulations.

The emissivity model is defined within the material subdictionary in
the ``materials`` section of ``solverDict``.

The model is selected using the ``type`` keyword within the
``emissivity`` property subdictionary.

.. code-block:: cpp

   materials
   {
       fuel
       {
           type UO2;

           emissivity
           {
               type UO2Relap;
           }
       }
   }

Depending on the selected model, emissivity may be treated as a
constant or calculated using empirical correlations based on
temperature and material type.

-------------------------------------------------------------------------------

.. rubric:: Constant property shortcut

For materials with constant properties, emissivity may be specified
directly without defining a property subdictionary.

.. code-block:: cpp

   materials
   {
       cladding
       {
           type constant;

           emissivity emissivity [0 0 0 0 0 0 0] 0.8;
       }
   }

In this case, emissivity is treated as constant, and no additional
model needs to be selected.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following emissivity
models:

.. toctree::
   :maxdepth: 1
   :caption: Emissivity models
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/emissivity/*