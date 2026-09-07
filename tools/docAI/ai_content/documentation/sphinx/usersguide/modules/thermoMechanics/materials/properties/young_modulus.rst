Young's modulus
===============

Young's modulus defines the elastic stiffness of a material. It is a key
mechanical property used by the mechanical solver in OFFBEAT and by the
thermo-mechanics module in multi-physics GeN-Foam simulations.

The Young's modulus model is defined within the material subdictionary in the
``materials`` section of ``solverDict``.

The model is selected using the ``type`` keyword in the ``YoungModulus``
property subdictionary.

.. code-block:: cpp

   materials
   {
       fuel
       {
           type UO2;

           YoungModulus
           {
               type UO2Matpro;
           }
       }
   }

The selected model provides the temperature-dependent elastic modulus used by
the mechanical solver.

-------------------------------------------------------------------------------

.. rubric:: Constant-property shortcut

For materials with constant properties, the Young's modulus may be specified
directly without defining a property subdictionary.

.. code-block:: cpp

   materials
   {
       cladding
       {
           type constant;

           E [1 -1 -2 0 0 0 0] 1.0e11;
       }
   }

In this case, the Young's modulus is treated as constant, and no additional
model needs to be selected.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following Young's modulus
models:

.. toctree::
   :maxdepth: 1
   :caption: Young modulus models
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/YoungModulus/*