Densification
=============

Densification models describe the reduction in material volume caused by
pore closure, which typically occurs during the early stages of irradiation.

This phenomenon is particularly relevant to oxide fuels. As irradiation
progresses, the as-fabricated porosity decreases, reducing the fuel volume
and contributing to the overall strain.

In OFFBEAT and in the thermomechanics module used in multiphysics
GeN-Foam simulations, densification models are defined within the material
subdictionary of the ``materials`` section in ``solverDict``.

The model is selected using the ``type`` keyword in the
``densification`` subdictionary.

.. code-block:: cpp

   materials
   {
       fuel
       {
           type UO2;

           densification
           {
               type UO2Frapcon;
           }
       }
   }

The resulting densification strain contributes to the overall strain state
of the material.

-------------------------------------------------------------------------------

The thermomechanics module currently provides the following densification
models:

.. toctree::
   :maxdepth: 1
   :caption: Densification models
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/materials/materialModel/behavioralModels/densification/*