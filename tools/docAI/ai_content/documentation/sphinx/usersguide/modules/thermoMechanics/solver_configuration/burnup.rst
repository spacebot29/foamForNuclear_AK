Burnup
======

The ``burnup`` model describes the evolution of fuel burnup in the
thermo-mechanics module for the solid region of OFFBEAT or GeN-Foam.

The burnup field is named ``Bu`` and is expressed in
``MWd/MT_oxide``.

-------------------------------------------------------------------------------

.. rubric:: Selection in ``solverDict``

The burnup model is selected in ``solverDict`` through the ``burnup``
dictionary. This dictionary is located in ``constant/`` for OFFBEAT and in
``constant/<regionName>/`` for GeN-Foam:

.. code-block:: cpp

   burnup
   {
       type Lassmann;
       // additional options (if any)
   }

If the ``burnup`` dictionary is not present in ``solverDict``, burnup
evolution is neglected, and the burnup field is not created.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following burnup models:

.. toctree::
   :maxdepth: 1
   :caption: Burnup models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/burnup/*