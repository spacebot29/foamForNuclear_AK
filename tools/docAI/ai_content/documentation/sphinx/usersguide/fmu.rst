FMU coupling
============

foamForNuclear provides several interface points for communicating with
`Functional Mock-up Units <https://fmi-standard.org/>`_ (FMUs). FMUs are
software and data containers based on a widely used communication standard
called the Functional Mock-up Interface (FMI). The FMI is developed by an
industrial consortium led by the Modelica Association.


Compiling
---------

Follow the instructions for:

- ECI4FOAM: https://gitlab.com/foam-for-nuclear/ECI4FOAM
- FMU4FOAM: https://gitlab.com/foam-for-nuclear/FMU4FOAM

To include FMU support in foamForNuclear, export the ``LIB_ECI4FOAM``
environment variable as follows:

.. code :: bash

    # In your .bashrc, must end with "ECI4FOAM"
    export LIB_ECI4FOAM="/home/.../path/to/ECI4FOAM"


Then execute:

.. code :: bash

    ./Allwmake --fmi
    # or
    ./Allwmake --fmi -j<N>


.. warning::

  Make sure that you install the Python development package for the
  appropriate Python version (``XX``). Then, update the following file with the
  correct Python version:
  ``thirdParty/FMU4FOAM/ECI4FOAM/src/embeddingPython/Make/options``

    .. code :: bash

        sudo apt-get install python3.XX-dev


Alternative installation from the original FMU4FOAM repository
--------------------------------------------------------------

To use the FMI coupling interface in foamForNuclear, install the
`FMU4FOAM <https://github.com/DLR-RY/FMU4FOAM>`_ project developed by the DLR
using the following commands.

First, install an older version of **conan**. Version 2.x is not supported.

.. code :: bash

    pip install oftest conan==1.58.0


Clone the repository into the ``src`` folder:

.. code :: bash

    cd src
    git clone https://github.com/DLR-RY/FMU4FOAM.git


Run the following commands:

.. code :: bash

    cd FMU4FOAM
    ./build-ECI4FOAM.sh


Then run ``Allwmake`` in ``ECI4FOAM`` and in the ``FMU4FOAM`` root folder:

.. code :: bash

    cd ECI4FOAM
    ./Allwmake
    # Get to the root folder of FMU4FOAM
    cd ..
    ./Allwmake


Finally, install the Python packages required for FMUs:

.. code :: bash

    pip install fmu4foam OMSimulator pythonfmu


To test the installation:

.. code :: bash

    cd examples/heatedRoom
    ./Allrun


To include FMU support in foamForNuclear, export the ``LIB_ECI4FOAM``
environment variable as follows:

.. code :: bash

    # In your .bashrc, must end with "ECI4FOAM"
    export LIB_ECI4FOAM="/home/.../path/to/ECI4FOAM"

You can then build the foamForNuclear project as usual.


Features
--------

This section lists the FMI inputs and outputs available in foamForNuclear,
together with a link to each class.

Inputs from FMUs
~~~~~~~~~~~~~~~~

.. list-table:: Inputs from FMUs
    :widths: 50 50
    :header-rows: 1

    * - Feature
      - Description
    * - :ref:`pump <pump>`
      - Momentum source
    * - :ref:`fixedTemperature <fixedTemperature>`
      - Fixed-temperature structure
    * - :ref:`fixedPower <fixedPower>`
      - Fixed-power structure
    * - :ref:`NusseltWallAndHfromFMU <NusseltWallAndHfromFMUFSHeatTransferCoefficient>`
      - Additional heat transfer coefficient in series
    * - :ref:`pointKinetics <pointKineticNeutronics>`
      - External reactivity in the point-kinetics solver
    * - :ref:`pointKinetics <pointKineticNeutronics>`
      - External neutron-source modulation in the point-kinetics solver
    * - :ref:`pointKinetics <pointKineticNeutronics>`
      - Boron reactivity in the point-kinetics solver
    * - :ref:`pointKinetics <pointKineticNeutronics>`
      - Decay power in the point-kinetics solver
    * - :ref:`timeProfile <timeProfile>`
      - Time-profile object


Outputs to FMUs
~~~~~~~~~~~~~~~

.. list-table:: Outputs to FMUs
    :widths: 50 50
    :header-rows: 1

    * - Feature
      - Description
    * - FMU4FOAM
      - External sensor
    * - ``fieldIntegralToFMU``
      - Field integral over a cellZone


Inputs and outputs from/to an FMU
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table:: Inputs and outputs from/to an FMU
    :widths: 50 50
    :header-rows: 1

    * - Feature
      - Description
    * - :ref:`nuclearFuelFMU <nuclearFuelFMU>`
      - Nuclear fuel structure based on an FMU


Tips
----

If your simulation crashes because of an unexpected error from the externalComm
JSON, make sure that you have provided all FMI ports in both codes with the
correct spelling.



.. warning::

   The FMI capabilities in **foamForNuclear** are advanced features that require the coordinated use of multiple software packages, each with critical dependencies. Installation and configuration issues are relatively common. Therefore, this functionality is recommended only for experienced users who are highly familiar with:

   - **Linux** system administration
   - **OpenFOAM**
   - **Python**
   - The **FMI interface**
   - Any FMI-compliant software intended for coupling with **foamForNuclear**