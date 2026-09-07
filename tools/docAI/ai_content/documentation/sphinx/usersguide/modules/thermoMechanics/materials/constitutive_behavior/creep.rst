Creep models
============

Creep models provide the creep strain rate, or an equivalent creep
contribution, for constitutive laws that account for time-dependent
inelastic deformation.

Creep is the gradual accumulation of deformation under sustained
stress. It is typically driven by temperature and irradiation. In
nuclear fuel and structural materials, creep can significantly affect
long-term deformation and stress redistribution.

In OFFBEAT and in the thermo-mechanics module used in multiphysics
GeN-Foam simulations, creep models are defined within the constitutive
law configuration in the ``materials`` section of ``solverDict``.

The model is selected using the ``type`` keyword in the ``creep``
subdictionary of the selected constitutive law.

.. code-block:: cpp

   materials
   {
       cladding
       {
           type Zircaloy;

           rheology
           {
               type misesPlasticCreep;

               creep
               {
                   type ZircaloyLimback;
               }
           }
       }
   }

Depending on the constitutive law, the creep strain rate may depend on
temperature, stress, irradiation conditions, or other material state
variables.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following creep
models:

.. toctree::
   :maxdepth: 1
   :caption: Creep models
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/rheology/constitutiveLaws/creepModels/*