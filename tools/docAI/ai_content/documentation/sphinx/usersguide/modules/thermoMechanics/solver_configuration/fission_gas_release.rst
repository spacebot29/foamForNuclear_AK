Fission gas release
===================

The ``fissionGasRelease`` model handles the generation, diffusion, and
release of gaseous fission products in the thermomechanics module for the
OFFBEAT and GeN-Foam solid regions.

-------------------------------------------------------------------------------

.. rubric:: Selection in ``solverDict``

The fission gas release model is selected in ``solverDict`` through the
``fgr`` dictionary. For OFFBEAT, this dictionary is located in
``constant/``. For GeN-Foam, it is located in
``constant/<regionName>/``:

.. code-block:: cpp

   fgr
   {
       type SCIANTIX;
       // additional options (if any)
   }

If the ``fgr`` dictionary is not present in ``solverDict``, fission gas
release is neglected, and the gap gas composition remains as defined in the
``0/gapGas`` file.

-------------------------------------------------------------------------------

The thermomechanics module currently provides the following fission gas
release models:

.. toctree::
   :maxdepth: 1
   :caption: Fission gas release models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/fissionGasRelease/*