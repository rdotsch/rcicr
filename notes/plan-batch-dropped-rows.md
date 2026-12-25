# Plan: the batch functions report the rows they leave out

## Problem

`batchCIs()` (`R/batch-ci.R`), the loop behind `batchGenerateCI()` and `batchGenerateCI2IFC()`, drops every row with `NA` in the `by` column. The rows belong to no group, so dropping them is right, but nothing says so and `?batchGenerateCI` does not mention it. Measured on 1.7.0 with 10 trials in two groups:

| `by` column | result |
|---|---|
| 2 of 10 values missing | two CIs, no message |
| all values missing | error "must have 'max' > 'min'", from `txtProgressBar()` |
| table without rows | the same error |

## Change

A helper `keepGroupedRows(data, by)` in `R/batch-ci.R` replaces the filter line:

- some values missing: a message, "Left out 2 of 10 rows: no value in column id.";
- no value at all, or no rows: an error saying that no row has a value in that column.

The `by` argument's help text says that such rows are left out and counted in a message. `NEWS.md` gets one entry under "New features" and one under "Bug fixes".

**A message, not a warning:** dropping these rows is intended, and a warning would stop existing scripts that run with `options(warn = 2)`. **Not an error for some missing values:** scripts that rely on the filter have to keep working.

No number changes: the same rows are kept as before. No argument, return value or `.Rdata` field changes.

## Tests

In `test-batch-ci.R`, for both functions: the message with its counts; no message when nothing is dropped; `expect_identical()` between the result with dropped rows and the result for the same data without them; the error for an all-`NA` column and for an empty table. The test has to fail on the current code.

The `quietly()` helper in that file also has to suppress messages, because `batch_data()` contains two rows without a group.

## Most likely to go wrong

Where a caller asserts silence. The full suite has to pass with only `quietly()` adapted; any other test that breaks shows a caller that this message reaches unexpectedly.
