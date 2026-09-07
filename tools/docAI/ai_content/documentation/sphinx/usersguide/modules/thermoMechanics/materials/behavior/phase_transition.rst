Phase transition
================

Phase transition models describe changes in the material phase caused by
temperature changes or transient operating conditions.

These models are typically used for materials that may undergo structural
transformations during operation. For example, zirconium alloys may
experience phase changes at high temperatures, which can affect their
material properties and mechanical response.

In OFFBEAT and in the thermo-mechanics module used in multiphysics
GeN-Foam simulations, phase transition models are defined within the
material subdictionary of the ``materials`` section in ``solverDict``.

The model is selected using the ``type`` keyword in the
``phaseTransition`` subdictionary.

.. code-block:: cpp

   materials
   {
       cladding
       {
           type Zircaloy;

           phaseTransition
           {
               type ZircaloyDynamic;
           }
       }
   }

Depending on the selected model, the material phase state may affect the
evaluation of other material properties and its mechanical behavior.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following phase
transition models:

.. toctree::
   :maxdepth: 1
   :caption: Phase transition models
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/materials/materialModel/behavioralModels/phaseTransition/*