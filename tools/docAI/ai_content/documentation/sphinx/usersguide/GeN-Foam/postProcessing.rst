.. _postProcessing:


Visualization and postprocessing
================================

ParaFoam and ParaView
---------------------

The most common method for visualizing and postprocessing simulation results in OpenFOAM is to use ``paraFoam``. Launch ``paraFoam`` from the command line:

.. code :: bash

    paraFoam

``paraFoam`` is an extension of ParaView and requires ParaView to be installed. In the `openfoam.com <https://openfoam.com>`_ distribution, ParaView is not distributed with OpenFOAM and must be installed separately (see the `ParaView website <https://www.paraview.org/>`_). On Ubuntu, it is normally sufficient to enter the following command in a terminal:

.. code :: bash

    sudo apt-get -y install paraview


ParaView can also be used directly:

.. code :: bash

    touch para.foam
    paraview para.foam

Here, ``para.foam`` can be any empty file with the ``.foam`` extension.

For parallel calculations, first reconstruct each mesh using one of the following commands:

.. code :: bash

    reconstructPar -region regionName
    # or
    reconstructPar -allRegions


.. note::
    The ``<timeStep>/uniform`` folder is not a region and requires the ``-allRegions`` flag to be merged.


The log file
------------

The log file also contains useful information. It includes details about the numerical solution, such as time steps, residuals, and the number of iterations. It also reports quantities of interest, such as minimum and maximum temperatures in fluid solvers and the multiplication factor in k-eigenvalue solvers.

Create the log file by adding the ``| tee log.GeN-Foam`` command to the launch command:

.. code :: bash

    GeN-Foam | tee log.GeN-Foam
    # or
    mpirun -np <nProcessors> GeN-Foam -parallel | tee log.GeN-Foam


Python can be used effectively to extract information from ``log.GeN-Foam``. Several examples are available in the tutorials.

Function objects
----------------

OpenFOAM allows users to employ
`function objects <https://www.openfoam.com/documentation/guides/latest/doc/guide-function-objects.html>`_
to extract specific information after a simulation. In this
case, it is essential to indicate the region to which the function object should be
applied. For example:

.. code :: bash

    postProcess -func singleGraph -region neutroRegion


Function objects can also be employed at run time through *controlDict* (see, for
example, `2D_FFTF <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/2D_FFTF/rootCase/system/controlDict>`_).

foamForNuclear provides additional function objects beyond those available in standard OpenFOAM. These function objects have been found to be particularly useful in the nuclear field:

.. toctree::
   :maxdepth: 1
   :glob:

   ../../cppapi/generated/functionObjects/**

.. raw:: html

   <br><br>