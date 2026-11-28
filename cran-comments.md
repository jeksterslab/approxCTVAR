## Release summary

This is a new submission (approxCTVAR 0.0.1).

- The package converts continuous-time vector autoregressive models to structural and reduced-form discrete-time
  vector autoregressive models, and back, with the backward finite-difference approximations of Chow et al.
  (2023). The functions moved from 'simStateSpace' (they were never in a CRAN release of 'simStateSpace').
- It imports 'simStateSpace' (>= 1.2.17), which was submitted to CRAN first.

## Test environments

- Linux (x86_64, Apptainer image), R 4.6.2: `R CMD check --as-cran`, with and without `NOT_CRAN=true`:
  Status: 1 NOTE, from the local image (no HTML Tidy).
- win-builder, Windows (ucrt): R-devel, R-release, R-oldrelease: TODO.
- R-hub (GitHub Actions: rhub 1 essential, rhub 2 memory): TODO.

## R CMD check results

0 errors | 0 warnings | 1 note

- New submission.

## Reverse dependencies

None (new package).
