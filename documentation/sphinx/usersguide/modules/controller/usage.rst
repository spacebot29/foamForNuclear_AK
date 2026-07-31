.. _userguide_controller_usage:


Usage
-----

Control blocks can be chained and used to monitor or control different component
of the simulated model. All logic blocks ae placed in the
**constant/<controllerRegionName>/controllerProperties** file within the
``logicBlocks`` dictionary.

.. code :: cpp

    logicBlocks
    {
        logicBlock1
        {
            type    ...;
            ...
        }
        <logicBlockName2>
        {
            type    ...;
            ...
        }
        ...
    }


Each logic block is defined with a ``type`` that can be found in the
:ref:`logic block <userguide_controller_logicblocks>` page or using the "banana"
method.

A control unit is usual provided with inputs from a
different region. These inputs are usually of the form of cellZones overlapping
with another region. These cellZones acts as detectors and they can be of any
size and any shape. For example, it is possible to declare multiple small cells
scattered across a core to act as neutron detectors or thermocouple, or to
create a single large cell over the whole core to average some quantities of
interest. Each logic block can be provided inputs as follow:


.. list-table:: Single input declaration for SISO
    :widths: 50 50
    :header-rows: 1

    * - Keyword
      - Example of use

    * - ``cellZone``
      - .. code :: cpp

            inputRegionType cellZone;
            inputRegionName detector0; // Name of the cellZone
            inputField      mappedNeutronFlux; // Name of the field

    * - ``faceZone``
      - .. code :: cpp

            inputRegionType faceZone;
            inputRegionName detector0; // Name of the faceZone
            inputField      mappedNeutronFlux; // Name of the field

    * - ``uniform``
      - .. code :: cpp

            inputRegionType uniform;
            inputField      processVariable2; // Name of the variable (not attached to a field)


The ``uniform`` option writes and read values from the
**<timeFolder>/uniform/controllerState**.

For MISO logic blocks, multiple inputs can be declared and mixed different input
types such as ``cellZone`` and ``uniform``. If ``uniform`` keyword is used,
place a ``none`` key in the list of region names (``inputRegionNames``).

.. code :: cpp

    inputRegionTypes ( cellZone             uniform );
    inputRegionNames ( detector0            none    ); // Name of the cellZone
    inputFields      ( mappedNeutronFlux    pv1     ); // Name of the field


Each logic block is also provided with an output.

.. list-table:: Output declaration for SISO and MISO
    :widths: 50 50
    :header-rows: 1

    * - Keyword
      - Example of use

    * - ``cellZone``
      - .. code :: cpp

            outputRegionType cellZone;
            outputRegionName powerZone; // Name of the cellZone
            outputField      power; // Name of the field

    * - ``faceZone``
      - .. code :: cpp

            outputRegionType faceZone;
            outputRegionName HVAC_inputFaceZone; // Name of the faceZone
            outputField      T_outlet; // Name of the field

    * - ``uniform``
      - .. code :: cpp

            outputRegionType uniform;
            outputField      processVariable_y; // Name of the variable (not attached to a field)


Logic blocks may have additional inputs parameters depending on the block type.
For instance, the ``pidController`` requires the target value, gain, time
constants and limits.

.. code :: cpp

    logicBlocks
    {
        pid_neutronFlux
        {
            type                pidController;

            targetRegionType    uniform;
            targetField         neutronFlux_u;

            inputRegionType     cellZone;
            inputRegionName     detector0;
            inputField          mappedNeutronFlux;

            outputRegionType    uniform;
            outputField         pid_neutronFlux_y;

            gain                1e-06;
            integrationTimeConstant 10;
            derivativeTimeConstant 0;

            limiterMax          0.001;
            limiterMin          -0.001;
        }
    }


The controller solver can be used as any solver in the foamForNuclear platform.
In the **system/regionsDict**:

.. code :: cpp

    regionSolvers
    {
        Level_0
        {
            controller      controllerModel;
            neutroRegion    pointKinetics;
        }
    }

    mappings
    {
        controller
        {
            neutroRegion // -> controller
            {
                sourceFields    ( flux0 );
                targetFields    ( mappedNeutronFlux );
            }
        }
        neutroRegion
        {
        }
    }


The output of the controller can be used using the region mapping feature or
the timeProfile feature using the type ``mesh``. Here is an example with the
``externalReactivityTimeProfile`` in the **nuclearData** file. The parameters
follow the syntax for functionObject.

.. code :: cpp

    externalReactivityTimeProfile
    {
        type            mesh;
        region          controller; // Name of the region
        regionName      output_controlRod; // Name of the cellZone
        field           controlRodInsertion_y;
    }
