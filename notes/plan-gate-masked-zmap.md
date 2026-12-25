# Plan: the release gate compares masked z-maps

## Problem

`tools/compare-harness.R` varies `mask` and `zmap` separately, never together. That combination was wrong up to 1.6.1: the masked quick z-map was standardised over the masked pixels too (#429). The gate could not see the defect, nor would it see a regression of the fix. Only `tests/testthat/` covers it.

## Measured

`generateCI(mask = , zmap = TRUE, zmapdecoration = FALSE)` with the gate's own base face, mask and responses. Pixels kept in the z-map:

| | v1.0.1 | v1.1.0 | v1.6.1 | v1.7.0 |
|---|---|---|---|---|
| quick, 128px | crashes | 0 | 292 | 92 |
| t-test, 128px | crashes | 7,604 | 7,604 | 7,604 |
| quick, 512px | | | 4,175 | 108 |
| t-test, 512px | | | 123,064 | 123,064 |

The t-test z-maps are identical across the versions that run them (`max|d| = 0`, same NA pattern).

## Change

Two extras in `tools/compare-harness.R`, both undecorated so they also run below 512px, on the two configurations that already carry `zmap_plain`:

- `zmap_masked_quick`, from reference 1.7.0. Versions 1.1.0 to 1.6.1 can run it but return a wrong number. A floor at the first correct version follows `infoval_seeded`, and needs no `EXPECTED` entries for old references that CI does not run.
- `zmap_masked_ttest`, from reference 1.1.0, the first version that accepts a mask.

`sinusoid-128-nscales3` is part of `--quick`, so every PR that can move a number runs both. No package code changes, so no `NEWS.md` entry.

## Checks

- `--ref=v1.7.0`, quick and full: both extras identical.
- `--ref=v1.0.1 --quick`: the same counts as before, because neither extra runs.
- With the floor of `zmap_masked_quick` lowered in a throwaway clone, `--ref=v1.6.1 --quick` has to report exactly that output as unexpected. Otherwise the case does not detect the defect it is for.

## Most likely to go wrong

A case that passes without testing anything: a z-map in which no pixel passes the threshold is all `NA` on both sides. The counts above rule that out for both configurations.
