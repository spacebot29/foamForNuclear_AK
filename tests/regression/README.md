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
./Allrun neutronics/slabSP3df            # one case
./Allclean
```

Each case writes `<case>/log.Allrun`; `summary.txt` lists the cases, and the
exit status of `Allrun` is the number of failed cases.

## A case

`tests/regression/<module>/<case>/`:

- `Allrun`: the tutorial copied and the command run in the copy;
- `setup`: the edits made to the copy (shorter runs, other solvers or
  options), with the functions shared by several cases in
  `common/setupFunctions.sh`; a line `not patched` that it prints means that an edit found
  nothing to change, and fails the case, as an error message does;
- `reference`: the stored quantities, written with `UPDATE=1`;
- `expect` (negative cases): `<folder>|<exit status>|<message>[|<log>]`, the
  solver run in that folder must end with that exit status and print the
  message.

`common/runCase` copies the tutorial into `<case>/run`, sets
`writePrecision 17`, runs `setup` and the command, and calls
`common/regression.py`, which takes from every `log.GeN-Foam*` of the run
the series of `keff`, `power`, the power and inner iterations of each call,
`totalPower`, `totalReactivity` and the reactivity terms, at their last
value and at a quarter, a half and three quarters of each series, with the
length of the series. The tolerance is 1e-6 relative and 1e-10 absolute
(the inner-iteration counts within 10 %, the lengths of the series exactly);
a `reference` can set others (`tolerance <relative> <absolute> [<pattern>]`).

`neutronics/parallelPairs` compares the stored values (not new runs) of serial and parallel
runs of the same case (`pairs`). `neutronics/negativeInputs` holds the
negative tests of the inputs as a table (`run.py`).

## Changing the references

A change that moves results on purpose: run the affected cases with
`UPDATE=1 ./Allrun <cases>`, check the change of each quantity
(`git diff` of the `reference` files) and commit the references with the
change, stating why they moved.
