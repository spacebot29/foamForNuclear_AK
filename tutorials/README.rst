---------
Tutorials
---------

A set of tutorials is distributed to provide a relatively comprehensive outlook
on the functionalities of FFN. In each tutorial:

- a ``README.md`` file provides a general description of the tutorials
- the input files (dictionaries) are normally commented to allow identifying the role of non-obvious parameters
- an ``Allrun`` bash script is provided that can be used to run the tutorial. The steps of the ``Allrun`` script can also give an understanding of the steps to take to run other simulations
- in computational-intensive cases, an ``Allrun_parallel`` bash script is provided to run the tutorial using multiple cores
- in complex cases, an ``Allclean`` script is provided to clean up a case after running it and before another simulation


Cases
=====

The Tutorials folder is divided into the following groups:

- `guidedCases <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/guidedCases?ref_type=heads>`_: simple cases to teach the user how to use FFN
- `reactorCases <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases?ref_type=heads>`_: complex cases representing partial or complete nuclear reactors
- `featureCases <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/featureCases?ref_type=heads>`_: tests and validation cases for specific features
- `fmuCases <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/fmuCases?ref_type=heads>`_: examples of use of the FMI standard
- `offbeat/Verification <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/offbeat/Verification?ref_type=heads>`_: verification cases for the OFFBEAT fuel-performance solver, each checking a computed result against an analytical/reference solution and against a snapshot of the last known-good result. Currently missing the ``corrosion`` and ``hydrogenTransport`` groups, pending separate fixes to those cases before they can be registered here.
- `unmaintainedCases <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/develop/tutorials/unmaintainedCases?ref_type=heads>`_: tutorials that do not run with the current version, kept until they are restored; their ``README.md`` says what fails. ``Alltest`` does not run them


Regression test suite
=====================

The `Alltest <https://gitlab.com/foamForNuclear/foamForNuclear/-/blob/master/tutorials/Alltest?ref_type=heads>`_ script can be used when developing to make sure that
FFN behaves as expected. This script runs the tutorials contained in this
folder, except those in ``unmaintainedCases``, including the GeN-Foam tutorials above and the OFFBEAT verification
cases under ``offbeat/Verification``. It is an extensive process that might
require a day of calculation depending on the hardware.

Each registered tutorial provides its own ``Alltest`` script that runs the
tutorial via its own ``Allrun``, checks that the underlying solver reported
normal completion, and reports pass/fail via its exit code.

The results of the test are summarized in the
`regressionResults.md <https://gitlab.com/foamForNuclear/foamForNuclear/-/blob/master/tutorials/regressionResults.md?ref_type=heads>`_
file. In ``--fast`` mode, the
results are summarized in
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
