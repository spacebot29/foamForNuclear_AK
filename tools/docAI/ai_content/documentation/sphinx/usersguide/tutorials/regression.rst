.. _regression:

-----------------------
Regression test suite
-----------------------

The `Alltest <https://gitlab.com/foamForNuclear/foamForNuclear/-/blob/master/tutorials/Alltest?ref_type=heads>`_
script runs all registered tutorials and OFFBEAT verification cases to check
that FFN behaves as expected after each change. This is an extensive process
that may require up to a day of computation, depending on the hardware.

Each registered case provides its own ``Alltest`` script. This script runs the
case through its ``Allrun`` script, checks that the solver reported normal
completion, and reports whether the case passed or failed through its exit
code.

Results are summarised in
`regressionResults.md <https://gitlab.com/foamForNuclear/foamForNuclear/-/blob/master/tutorials/regressionResults.md?ref_type=heads>`_.
In ``--fast`` mode, results are written to
`regressionResults-fast.md <https://gitlab.com/foamForNuclear/foamForNuclear/-/blob/master/tutorials/regressionResults-fast.md?ref_type=heads>`_.

.. code :: bash

    ./Alltest

    # Parallelize the cases
    ./Alltest -j<num_jobs>

    # To add fmi cases to be run, works in parallel
    ./Alltest --fmi

    # To run only fast cases, works in parallel (< 1 min per case)
    ./Alltest --fast

    # To run only the offbeat/Verification cases, results go to
    # regressionResults-offbeat.md instead of overwriting regressionResults.md
    ./Alltest --offbeat

    # To run with the minimum information printed on the terminal
    ./Alltest --quiet

.. include:: _gen_regression_list.rst