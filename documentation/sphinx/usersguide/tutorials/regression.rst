.. _regression:

-----------------------
Regression test suite
-----------------------

Tests of the modules
--------------------

One command runs every test, in the OpenFOAM environment after ``./Allwmake``
(which also builds the unit tests), with MPI and with ``python3`` providing
numpy, matplotlib, pandas, scipy and openpyxl (the tests of the tutorials import them;
``./Alltest`` checks them at start):

.. code :: bash

    ./Alltest --merge   [-j <jobs>]   # before every merge
    ./Alltest --release [-j <jobs>]   # before a release

``--merge`` runs the unit tests, the verification cases, the tests of the
Python API that run no simulation (``pytest -m "not slow"`` in
``pythonapi/tutorials/featureCases``, about 30 s; skipped, not failed, when the
API or pytest does not import), the quick regression sets and the tutorials'
``Alltest --quick``; ``--release`` adds the validation
cases (comparisons with measurements), the long regression sets and the
complete tutorials' ``Alltest``. ``-j`` is the
number of tutorials that the tutorials' ``Alltest`` runs at the same time, each
as its own ``Allrun`` runs it (serially, or on the processors of its
``Allrun_parallel``, so that the processes add up); it decomposes no case, and
the other suites run one case at a time. The script prints one line per suite and exits with the
number of suites that failed. What it runs changes as the modules move.

The tests are being moved out of the tutorials, one module at a time; the
neutronics module is the first, the thermal-hydraulics (onePhase,
rhoPimpleFoam and twoPhase) the second. A moved module has up to four suites,
which can also be run alone:

.. code :: bash

    # Unit tests of single classes (tests/unit/<library>/<class>), seconds
    tests/Alltest

    # Regression cases, results compared with stored values (tests/regression)
    cd tests/regression
    ./Allrun --list neutronics/quickCases   # before every merge, about 25 min
    ./Allrun --list neutronics/longCases    # before a release, about 40 min
    ./Allrun --list thermalHydraulics/quickCases   # before every merge, about 4 min
    ./Allrun --list thermalHydraulics/longCases    # before a release, about 10 min
    UPDATE=1 ./Allrun <case> ...            # rewrite the stored values of the
                                            # cases whose results move on purpose

    # Verification cases, comparison with analytical solutions and benchmarks
    # (tutorials/verificationAndValidation/verification), before every merge,
    # about 8 min
    tutorials/verificationAndValidation/Allrun verification

    # Validation cases, comparison with measurements, with a band for each
    # compared quantity (tutorials/verificationAndValidation/validation),
    # before a release
    tutorials/verificationAndValidation/Allrun validation

Each runner exits with the number of failed tests and writes its results with
the date and the commit (``tests/regression/regressionResults.md``,
``regressionResults-long.md``, ``regressionResults-thermalHydraulics.md``,
``regressionResults-thermalHydraulics-long.md``,
``tutorials/verificationAndValidation/verificationResults.md`` and
``validationResults.md``, which also holds the computed and measured values
of each validation case), committed
with the change they were run on. ``tests/regression/README.md`` describes the
regression cases; the verification cases of the neutronics module and their
results are listed in :ref:`userguide_neutronics_verification`.

A regression case compares quantities taken from the solver logs (keff,
power, reactivity of the neutronics) with the values stored in its file
``reference``. The thermal-hydraulics cases also compare field values of the
last time step: a file ``quantities`` in the case lists, for a folder, a time
and a region, the fields whose volume-weighted average and integral, minimum
and maximum over the cells are stored (each component of a vector or tensor
field), and the series of values of other log lines (for instance the maximum
temperature that onePhase prints, or the value of a ``volFieldValue`` function
object). The format is described in ``tests/regression/README.md``.

The tutorials' ``Alltest`` below is still run at every release, and at every
commit until the other modules have unit tests and verification cases; for the
moved modules it checks that the tutorials run.

Tutorials
---------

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
