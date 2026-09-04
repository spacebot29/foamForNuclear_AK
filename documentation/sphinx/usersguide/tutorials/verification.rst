.. _offbeat_verification:

------------------------------
Verification (OFFBEAT)
------------------------------

This section collects verification cases for the OFFBEAT fuel-performance
solver. Each case checks a specific physical model by comparing results against
an analytical solution, a reference code, or a previously validated snapshot —
making them closer to unit tests than to usage examples.

.. note::

   The boundary between a tutorial and a verification case is not always sharp;
   several GeN-Foam cases in the :ref:`tutorials <tutorials_list>` section also
   serve as benchmarks. More verification cases for other physics will be added
   over time.

All OFFBEAT verification cases live under
`tutorials/offbeat/Verification <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/offbeat/Verification?ref_type=heads>`_
and are registered in the regression test suite (see :ref:`regression`).

.. include:: _gen_verification_table.rst

.. include:: _gen_verification_toctree.rst
