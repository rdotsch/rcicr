# Security policy

**Keep this file under 600 words.**

## Reporting a vulnerability

Email the maintainer at the address in `DESCRIPTION` rather than opening
a public issue. Include a reproducible example and the rcicr version.

`rcicr` generates images and reads `.png`, `.jpg` and `.Rdata` files
supplied by the user. It opens no network connections and runs no code
from the files it reads. The realistic attack surface is malformed input
reaching an image decoder, or an untrusted `.Rdata` file:
[`load()`](https://rdrr.io/r/base/load.html) can execute code on read, a
property of R rather than of this package. **Only load `.Rdata` files
that you or your collaborators generated.**

## Supported versions

Only the most recent release. Fixes are not backported; upgrade to the
current version.

## Dependency posture

`.github/dependabot.yml` covers GitHub Actions and nothing else, on
purpose.

**No tool here watches the R dependencies.** Dependabot has no CRAN
ecosystem. The R Consortium keeps an [advisory
database](https://github.com/RConsortium/r-advisory-database) for CRAN
and Bioconductor packages, but it is small: ten packages in December
2026. A package it does not list is unreported, not safe. Sonatype’s OSS
Index via `oysteR` was rejected for the same thin coverage. The other
realistic failure, an import being archived, is caught by `R CMD check`
on four platforms for every pull request, every push to `main`, and
weekly.

The real CVE surface is not in R code. It is in the C libraries that
compiled dependencies bind to (libpng via `png`, libjpeg via `jpeg`),
which the user’s operating system or, on Windows, Rtools supplies.

**One advisory names an import.**
[RSEC-2026-1](https://github.com/RConsortium/r-advisory-database/blob/main/vulns/png/RSEC-2026-1.yaml):
`png` before 0.1-9, installed from source on Windows with R below 4.2,
can download libpng 1.5.4 from 2011. Use R 4.2 or later there.
`DESCRIPTION` does not require `png` 0.1-9: users of Linux distributions
that ship 0.1-8, where the advisory does not apply, would have to build
it themselves.

**The actions do need watching.** Twelve of the thirteen were pinned to
floating major tags, so whoever controls those repositories could change
what runs in CI at any time. That is the one supply-chain surface here
with a real incident history, and the one Dependabot supports. Updates
arrive as a single grouped PR: `.github/workflows/` is not on the
reproducibility gate’s inert allowlist, so each separate bump would cost
a full CI round.
