# Regression cases

Cases that check that results do not change unnoticed. They compare with
values written by an earlier run of the code, not with independent
references: those are the verification cases of
`tutorials/verificationAndValidation`. The tutorials' `Alltest` still checks
that the tutorials run.

## Running

`./Alltest --merge` and `./Alltest --release` at the root of the repository run
these cases together with the unit tests, the verification cases and the
tutorials. Alone:

```bash
cd tests/regression
./Allrun --list neutronics/quickCases    # before every merge (about 25 min)
./Allrun --list neutronics/longCases     # before a release (about 40 min)
./Allrun --list thermalHydraulics/quickCases   # before every merge (about 4 min)
./Allrun --list thermalHydraulics/longCases    # before a release (about 10 min)
./Allrun neutronics/slabSP3df            # one case
./Allclean
```

Each case writes `<case>/log.Allrun`; `summary.txt` lists the cases, and the
exit status of `Allrun` is the number of failed cases. A list writes its
results file: `regressionResults.md` and `regressionResults-long.md` for the
neutronics lists, `regressionResults-<module>.md` and
`regressionResults-<module>-long.md` for the lists of another module.

## A case

`tests/regression/<module>/<case>/`:

- `Allrun`: the tutorial copied and the command run in the copy;
- `setup`: the edits made to the copy (shorter runs, other solvers or
  options), with the functions shared by several cases in
  `common/setupFunctions.sh`; a line `not patched` that it prints means that an edit found
  nothing to change, and fails the case, as an error message does;
- `reference`: the stored quantities, written with `UPDATE=1`;
- `quantities` (optional): fields and log series that the case adds to the
  quantities below (see "Fields and series of a case");
- `expect` (negative cases): `<folder>|<exit status>|<message>[|<log>]`, the
  solver run in that folder must end with that exit status and print the
  message.

`common/runCase` copies the tutorial into `<case>/run`, runs its `Allclean`
there (so that the results of a run of the tutorial in place are not
copied with it), sets `writePrecision 17`, runs `setup` and the command, and
calls
`common/regression.py`, which takes from every `log.GeN-Foam*` of the run
the series of `keff`, `power`, the power and inner iterations of each call,
`totalPower`, `totalReactivity` and the reactivity terms, at their last
value and at a quarter, a half and three quarters of each series, with the
length of the series. The tolerance is 1e-6 relative and 1e-10 absolute
(the inner-iteration counts within 10 %, the lengths of the series exactly);
a `reference` can set others (`tolerance <relative> <absolute> [<pattern>]`).

## Fields and series of a case

The quantities of the logs above are those of the neutronics. A case adds
others in its file `quantities`, one per line (`#` starts a comment):

```
field <folder> <time> <region> <field> [<field> ...]
series <name> <regular expression>
```

A `field` line stores, for each field, the average and the integral weighted
with the cell volumes, the minimum and the maximum of its cell values, in
`<folder>/<time>/<region>` of the run (`<folder>` relative to `run`, `.` for
`run` itself; `<time>` a time folder or `latest`, the largest time written;
`<region>` the mesh region, `.` for none). A vector or tensor field gives them
for each component (`U.x`, `Kd.xy`, ...). The fields must be written in ASCII,
in a serial run or reconstructed. The cell volumes are those of the field `V` of
the same time folder, written by `postProcess -func writeCellVolumes` when it is
missing. The names are `<folder>/<time>/<region>/<field>: average` (and
`integral`, `min`, `max`), with the time folder that was found, so that a run
that ends at another time misses its quantities.

A `series` line adds a series of the logs, stored as the built-in ones: the
first group of each match of the expression in each `log.GeN-Foam*`, at its
last value, at a quarter, a half and three quarters, with its length. For
instance `series Tmax ^T \(avg min max\) = \S+ \S+ (\S+) K` takes the maximum
fluid temperature that onePhase prints at each corrector, and a function object
with `log true` (for instance `volFieldValue`) gives a series of its value.

Without a file `quantities` a case has the built-in quantities only, as the
neutronics cases.

`neutronics/parallelPairs` compares the stored values (not new runs) of serial and parallel
runs of the same case (`pairs`). `neutronics/negativeInputs`,
`thermalHydraulics/negativeInputs` and `thermalHydraulics/twoPhaseNegativeInputs`
hold the negative tests of the inputs as a table (`run.py`). `<module>/cases.md` lists the purpose of each case.

## Changing the references

A change that moves results on purpose: run the affected cases with
`UPDATE=1 ./Allrun <cases>`, check the change of each quantity
(`git diff` of the `reference` files) and commit the references with the
change, stating why they moved.
