.. _regression:

-----------------------
Regression test suite
-----------------------

The `Alltest <https://gitlab.com/foamForNuclear/foamForNuclear/-/blob/master/tutorials/Alltest?ref_type=heads>`_
script runs all registered tutorials and OFFBEAT verification cases to check
that FFN behaves as expected after any change. It is an extensive process that
may require a day of computation depending on the hardware.

Each registered case provides its own ``Alltest`` script that runs the case
via its ``Allrun``, checks that the solver reported normal completion, and
reports pass/fail via its exit code.

Results are summarised in
`regressionResults.md <https://gitlab.com/foamForNuclear/foamForNuclear/-/blob/master/tutorials/regressionResults.md?ref_type=heads>`_.
In ``--fast`` mode, results go to
`regressionResults-fast.md <https://gitlab.com/foamForNuclear/foamForNuclear/-/blob/master/tutorials/regressionResults-fast.md?ref_type=heads>`_.

.. code :: bash

    ./Alltest

    # Parallelize the cases
    ./Alltest -j<num_jobs>

    # To add fmi cases to be run, works in parallel
    ./Alltest --fmi

    # To run only fast cases: a small GeN-Foam subset and the
    # offbeat/Verification cases (about 10 min with -j 20)
    ./Alltest --fast

    # TEMPORARY, until the tutorials are split into verification and
    # validation cases: all cases except the multi-hour ones (listed in
    # slowTutorials in Alltest), under 1 h on a free ~30-core node with -j 20.
    # The skipped cases keep their previous result in regressionResults.md,
    # marked as not re-run, with the date and commit of that run
    ./Alltest --quick

    # To run only the offbeat/Verification cases, results go to
    # regressionResults-offbeat.md instead of overwriting regressionResults.md
    # (combined with --fast: the fast offbeat/Verification cases)
    ./Alltest --offbeat

    # To run with the minimum information printed on the terminal
    ./Alltest --quiet

.. include:: _gen_regression_list.rst
