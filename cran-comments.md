## Release summary

This is a new submission (approxCTVAR 0.1.0).

- The package converts continuous-time vector autoregressive models to structural and reduced-form discrete-time
  vector autoregressive models, and back, with the backward finite-difference approximations of Chow et al.
  (2023). The functions moved from 'simStateSpace' (they were never in a CRAN release of 'simStateSpace').
- It also converts the estimates of a fitted first-order model to continuous-time parameters, with delta-method,
  Monte Carlo, or bootstrap standard errors and confidence intervals (`FitCTVAR()`).
- It imports 'simStateSpace' (>= 1.2.17); version 1.3.0 is on CRAN.

## Test environments

- Linux (x86_64, Apptainer image): R 4.6.2, `R CMD check --as-cran` with `NOT_CRAN=true`:
  Status: 2 NOTEs (new submission; no HTML Tidy in the local image).
- win-builder, Windows (ucrt): R-devel, R-release, R-oldrelease: TODO.
- R-hub (GitHub Actions: rhub 1 essential, rhub 2 memory): TODO.

## R CMD check results

0 errors | 0 warnings | 1 note

- New submission.

## Reverse dependencies

None (new package).
