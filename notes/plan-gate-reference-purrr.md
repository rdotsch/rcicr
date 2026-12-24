# Plan: a purrr that v1.0.1 can run with, in the release gate

## Problem

`compare` is a required check, and it fails on every pull request that runs the gate. v1.0.1 draws its reference responses with `purrr::rbernoulli()`, which is defunct in purrr 1.3.0 (on CRAN since 2026-12-15). The reference stops before anything is compared, as in <https://github.com/rdotsch/rcicr/actions/runs/51662495214/job/159694907047>. Of all tagged releases, only v1.0.1 imports purrr.

## Change

In `tools/compare-release-output.R`, when the reference imports purrr and the installed one is 1.3.0 or later:

- with `--install-deps`, download purrr 1.2.2 from the CRAN archive and install it into the reference's own library, which comes first on the reference's library path only;
- without it, stop with exit status 2 and name the version to install, as the script does for any missing dependency;
- treat a failed download as a setup failure, also exit status 2, because status 1 means a numeric difference.

1.2.2 is the last version with a working `rbernoulli()`, so it is the closest to the packages it is installed beside. Its body, `stats::runif(n) > (1 - p)`, is the same in 1.0.2 and 1.2.2.

No workflow, job name, `EXPECTED` entry or tolerance changes.

Rejected: replacing `rbernoulli()` in the reference with the equivalent `runif()` expression. The gate exists to run the published code, and this would run an edited copy.

## Measured

`--quick` against v1.0.1, with a stand-in for purrr 1.3.0: the 1.2.2 sources with 1.3.0's version number and its defunct `rbernoulli()`.

| | result |
|---|---|
| `main` | exit 2, the error CI shows |
| prototype, `--install-deps` | 186 identical, 21 expected deviations, 0 unexpected |
| prototype, without `--install-deps` | exit 2, naming purrr 1.2.2 |

## Most likely to fail

Building purrr 1.2.2 from source on the CI runner, beside newer rlang, vctrs and cli than were available for the measurement. purrr 1.3.0 requires rlang 1.3.0 or later; the measurement used rlang 1.1.3. The `compare` job of this pull request tests exactly that, because a change under `tools/` always runs the gate.
