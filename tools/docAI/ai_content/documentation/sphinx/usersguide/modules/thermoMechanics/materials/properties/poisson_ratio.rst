Poisson's ratio
================

Poisson's ratio is the ratio of transverse strain to axial strain under
uniaxial loading. It is a basic elastic material property used by
OFFBEAT and by the thermo-mechanics module in multiphysics GeN-Foam
simulations.

The Poisson's ratio model is defined inside the material subdictionary
of the ``materials`` section in ``solverDict``.

The model is selected using the ``type`` keyword inside the
``PoissonRatio`` property subdictionary.

.. code-block:: cpp

   materials
   {
       fuel
       {
           type UO2;

           PoissonRatio
           {
               type UO2Constant;
           }
       }
   }

Depending on the selected model, Poisson's ratio may be treated as a
constant or defined through empirical correlations.

-------------------------------------------------------------------------------

.. rubric:: Constant property shortcut

For materials with constant properties, Poisson's ratio may be
specified directly without defining a property subdictionary.

.. code-block:: cpp

   materials
   {
       cladding
       {
           type constant;

           nu nu [0 0 0 0 0 0 0] 0.3;
       }
   }

In this case, Poisson's ratio is treated as a constant, and no
additional model needs to be selected.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following Poisson's
ratio models:

.. toctree::
   :maxdepth: 1
   :caption: Poisson ratio models
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/materials/materialModel/thermoMechanicalPropertiesModels/PoissonRatio/*