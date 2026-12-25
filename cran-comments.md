# CRAN comments

## Submission type

Update of rcicr 1.6.1, accepted on 2026-11-11. The maintainer address is
unchanged.

## What changed

NEWS.md describes the changes. One of them changes numbers: a z-map made with
a mask and the default `zmapmethod = "quick"` is now standardised over the
kept pixels only. No other numeric output changes.

## Test environments and R CMD check results

The checks below used commit `aa1ef7b`, which the release matches in package
files.

* win-builder, Windows Server 2022 x64, checked on 2026-12-25: R 4.6.2
  (2026-10-29 ucrt) and R-devel (2026-12-24 r91153 ucrt). Status: OK on
  both (0 errors, 0 warnings, 0 NOTEs); CRAN incoming feasibility, tests,
  vignette rebuilds, and PDF and HTML manuals passed.
* R-hub, R-devel on Linux (x86_64, 2026-12-23 r91149) and Windows (x86_64
  ucrt, 2026-12-24 r91153)
  ([run 51741234107](https://github.com/rdotsch/rcicr/actions/runs/51741234107)):
  Status: OK on both; `--no-manual`. No macOS (Intel) result: three
  attempts were cancelled while downloading macOS utilities, before R was
  installed. The macOS R-hub check is deferred until January 2027.
* GitHub Actions ([run 51741242925](https://github.com/rdotsch/rcicr/actions/runs/51741242925)):
  R 4.6.2 on Ubuntu 26.04.1 LTS, Windows Server 2022 and macOS Tahoe
  (aarch64), and R-devel (2026-12-24 r91153) on Ubuntu: Status: OK on all
  four; `--no-manual`.
* Intel MKL as BLAS and LAPACK, R 4.3.3 on Ubuntu 24.04 (x86_64)
  ([run 51741242935](https://github.com/rdotsch/rcicr/actions/runs/51741242935)):
  Status: OK; `--no-manual`.
* Local: R 4.3.3, Ubuntu 24.04 LTS, x86_64. `R CMD check --as-cran`, PDF and
  HTML manuals included: 0 errors, 0 warnings, 2 NOTEs. Both are local: this
  environment could not verify the current time, and the superseded-package
  list in R 4.3.3 names 'doSNOW'.

The full reproducibility gate also passed
([run 51741243060](https://github.com/rdotsch/rcicr/actions/runs/51741243060)).
Against the published v1.0.1 baseline, 211 checks were identical within
tolerance, 22 documented expected deviations fired, and there were 0
unexpected deviations. Against v1.6.1, 369 checks were identical within
tolerance, with 0 expected and 0 unexpected deviations. The gate does not
cover the masked z-map; a test does.

## Downstream dependencies

There are no reverse dependencies on CRAN. The CRAN source package index
(`src/contrib/PACKAGES.gz`, last modified 2026-12-25 07:41 UTC) was checked for
all five dependency types (Depends, Imports, LinkingTo, Suggests, Enhances):
no package names rcicr as a dependency, so there are no recursive reverse
dependencies either.
