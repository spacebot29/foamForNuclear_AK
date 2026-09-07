Density
=======

Density is the mass per unit volume of a material. It is a
fundamental thermomechanical property used in OFFBEAT and in the
thermomechanics module of multiphysics GeN-Foam simulations.

The density model is defined in the material subdictionary within the
``materials`` section of ``solverDict``.

The model is selected with the ``type`` keyword in the ``density``
property subdictionary.

.. code-block:: cpp

   materials
   {
       fuel
       {
           type UO2;

           density
           {
               type UO2Constant;
           }
       }
   }

Depending on the selected model, the density may be treated as constant
or computed using empirical correlations.

-------------------------------------------------------------------------------

.. rubric:: Constant property shortcut

For materials with constant properties, the density can be specified
directly without defining a property subdictionary.

.. code-block:: cpp

   materials
   {
       cladding
       {
           type constant;

           rho rho [1 -3 0 0 0 0 0] 6500;
       }
   }

In this case, the density is treated as constant, and no additional
model needs to be selected.

-------------------------------------------------------------------------------

The thermomechanics module currently provides the following density
models:

.. toctree::
   :maxdepth: 1
   :caption: Density models
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/density/*