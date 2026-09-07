Running GeN-Foam
================

GeN-Foam is launched like any other OpenFOAM solver by executing the following
commands in a terminal after sourcing the OpenFOAM environment:

.. code :: bash

    GeN-Foam
    # or
    mpirun -np <nProcessors> GeN-Foam -parallel


For parallel calculations, each region must first be decomposed using one of the
following commands:

.. code :: bash

    decomposePar -region regionName
    # or
    decomposePar -allRegions


The ``decomposePar`` utility operates according to the standard OpenFOAM
``decomposeParDict``, which must be placed in ``system/(regionName)``. Note that
the `-allRegions` option should be used to copy the ``timeStep/uniform`` folder,
which is not associated with a region.

.. note ::

    All meshes must be decomposed into the same number of domains.

In the tutorials, ``Allrun`` (and, in some cases, ``Allrun_parallel``) Bash
scripts are provided to run the case. These scripts perform mesh decomposition
for parallel cases and execute multiple GeN-Foam runs, for example, to:

1. achieve a steady state; and
2. run a transient simulation starting from that steady state.


.. warning::
    ``decomposePar`` and ``reconstructPar`` cannot operate on FieldFields
    (that is, fields of fields, such as fields of multi-node temperatures
    employed in sub-scale power models for porous-medium simulations). This
    limitation affects the parallel decomposition and reconstruction of objects
    such as ``T.lumpedNuclearStructure`` and ``T.nuclearFuelPin``. Consequently,
    a user cannot automatically restart a case that has been reconstructed and
    then decomposed again. The best approach is to avoid reconstructing or
    decomposing the case before a restart. If this is required for any reason,
    it may need to be done manually or with a dedicated Python script.