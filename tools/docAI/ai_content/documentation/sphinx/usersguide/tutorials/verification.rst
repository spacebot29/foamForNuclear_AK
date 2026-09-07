.. _offbeat_verification:

------------------------------
Verification (OFFBEAT)
------------------------------

This section presents verification cases for the OFFBEAT fuel-performance
solver. Each case tests a specific physical model by comparing its results
with an analytical solution, a reference code, or a previously validated
snapshot. These cases are therefore closer to unit tests than to usage
examples.

.. note::

   The boundary between a tutorial and a verification case is not always
   clear. Several GeN-Foam cases in the :ref:`tutorials <tutorials_list>`
   section also serve as benchmarks. Additional verification cases for other
   physical models will be added over time.

All OFFBEAT verification cases are located under
`tutorials/offbeat/Verification <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/offbeat/Verification?ref_type=heads>`_
and are registered in the regression test suite (see :ref:`regression`).

.. include:: _gen_verification_table.rst

.. include:: _gen_verification_toctree.rst