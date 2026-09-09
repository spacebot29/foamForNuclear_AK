Yield stress models
===================

Yield stress models provide the yield strength used by plasticity-based
constitutive laws.

Depending on the selected model, the yield stress may depend on temperature,
irradiation, accumulated plastic strain, strain rate, or other state variables.

In OFFBEAT and in the thermo-mechanics module used in multiphysics GeN-Foam
simulations, yield stress models are defined in the constitutive-law
configuration within the ``materials`` section of ``solverDict``.

The model is selected with the ``type`` keyword in the ``yieldStress``
sub-dictionary of the chosen constitutive law.

.. code-block:: cpp

   materials
   {
       cladding
       {
           type Zircaloy;

           constitutiveLaw
           {
               type misesPlasticity;

               yieldStress
               {
                   type Fraptran;
               }
           }
       }
   }

The selected model directly affects the onset of plastic deformation in the
material.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following yield stress
models:

.. toctree::
   :maxdepth: 1
   :caption: Yield stress models
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/rheology/constitutiveLaws/yieldStressModels/*