# approxCTVAR: Continuous-Time and Discrete-Time Vector Autoregressive Models

[![CRAN
Status](https://www.r-pkg.org/badges/version/approxCTVAR)](https://cran.r-project.org/package=approxCTVAR)
[![Make
Project](https://github.com/jeksterslab/approxCTVAR/actions/workflows/make.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/make.yml)
[![R-CMD-check](https://github.com/jeksterslab/approxCTVAR/actions/workflows/check-full.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/check-full.yml)
[![R Package Test
Coverage](https://github.com/jeksterslab/approxCTVAR/actions/workflows/test-coverage.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/test-coverage.yml)
[![Lint R
Package](https://github.com/jeksterslab/approxCTVAR/actions/workflows/lint.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/lint.yml)
[![Package Website (GitHub
Pages)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/pkgdown-gh-pages.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/pkgdown-gh-pages.yml)
[![Compile
LaTeX](https://github.com/jeksterslab/approxCTVAR/actions/workflows/latex.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/latex.yml)
[![Shell
Check](https://github.com/jeksterslab/approxCTVAR/actions/workflows/shellcheck.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/shellcheck.yml)
[![pages-build-deployment](https://github.com/jeksterslab/approxCTVAR/actions/workflows/pages/pages-build-deployment/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/pages/pages-build-deployment)
[![codecov](https://codecov.io/gh/jeksterslab/approxCTVAR/branch/main/graph/badge.svg?token=KVLUET3DJ6)](https://codecov.io/gh/jeksterslab/approxCTVAR)

## Description

Converts higher-order continuous-time vector autoregressive models to
structural and reduced-form discrete-time vector autoregressive models,
and back, using the backward finite-difference approximations in Chow et
al. (2023). Interval noise is computed exactly with the matrix
exponential functions in `simStateSpace`.

## Installation

You can install the CRAN release of `approxCTVAR` with:

\
[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"approxCTVAR"``)`

You can install the development version of `approxCTVAR` from
[GitHub](https://github.com/jeksterslab/approxCTVAR) with:

\
`if`` ``(``!`[`require`](https://rdrr.io/r/base/library.html)`(`[`"pak"`](https://pak.r-lib.org/)`)``)`` `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"pak"``)`\
`pak``::`[`pkg_install`](https://pak.r-lib.org/reference/pkg_install.html)`(``"jeksterslab/approxCTVAR"``)`

## Example

In this example, a bivariate first-order continuous-time vector
autoregressive model is converted to a discrete-time vector
autoregressive model at a sampling interval of one with the
[`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md)
function, and the result is compared with the exact discretization from
[`simStateSpace::CTVAR2SSM()`](https://jeksterslab.github.io/simStateSpace//reference/CTVAR2SSM.html).

\
[`library`](https://rdrr.io/r/base/library.html)`(``package ``=`` ``"approxCTVAR"``)`

### Set the model parameters.

\
`iota`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.32``, ``0.23``)`\
`phi`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`      ``-``0.10``, ``0.05``,`\
`      ``0.05``, ``-``0.10`\
`    ``)``,`\
`    nrow ``=`` ``2`\
`  ``)`\
`)`\
`sigma`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``2.79``, ``0.06``,`\
`    ``0.06``, ``3.27`\
`  ``)``,`\
`  nrow ``=`` ``2`\
`)`\
`sigma_l`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(``x ``=`` `[`chol`](https://rdrr.io/r/base/chol.html)`(``x ``=`` ``sigma``)``)`

### Approximate transformation.

\
`approx`` ``<-`` `[`CTVAR2VAR`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md)`(`\
`  iota ``=`` ``iota``,`\
`  phi ``=`` ``phi``,`\
`  sigma_l ``=`` ``sigma_l``,`\
`  delta_t ``=`` ``1.0`\
`)`\
`approx`\
`#> $alpha`\
`#> [1] 0.3010352 0.2227743`\
`#> `\
`#> $beta`\
`#> $beta[[1]]`\
`#>            [,1]       [,2]`\
`#> [1,] 0.91097308 0.04140787`\
`#> [2,] 0.04140787 0.91097308`\
`#> `\
`#> `\
`#> $psi_l`\
`#>           [,1]     [,2]`\
`#> [1,] 1.5923846 0.000000`\
`#> [2,] 0.1176299 1.719563`

### Exact transformation.

\
`exact`` ``<-`` ``simStateSpace``::`[`CTVAR2SSM`](https://jeksterslab.github.io/simStateSpace//reference/CTVAR2SSM.html)`(`\
`  iota ``=`` ``iota``,`\
`  phi ``=`` ``phi``,`\
`  sigma_l ``=`` ``sigma_l``,`\
`  delta_t ``=`` ``1.0`\
`)`\
`exact`\
`#> $alpha`\
`#>           [,1]`\
`#> [1,] 0.3100258`\
`#> [2,] 0.2264506`\
`#> `\
`#> $beta`\
`#>            [,1]       [,2]`\
`#> [1,] 0.90596870 0.04526072`\
`#> [2,] 0.04526072 0.90596870`\
`#> `\
`#> $psi_l`\
`#>           [,1]     [,2]`\
`#> [1,] 1.5923846 0.000000`\
`#> [2,] 0.1176299 1.719563`\
`#> `\
`#> $lambda`\
`#>      [,1] [,2]`\
`#> [1,]    1    0`\
`#> [2,]    0    1`

### Compare.

The finite-difference approximation is close to the exact transition
matrix when the sampling interval is short relative to the dynamics. The
innovation covariance is exact in both.

\
`approx``$``beta``[[``1``]``]`` ``-`` ``exact``$``beta`\
`#>              [,1]         [,2]`\
`#> [1,]  0.005004384 -0.003852857`\
`#> [2,] -0.003852857  0.005004384`\
[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``approx``$``psi_l``)`` ``-`` `[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``exact``$``psi_l``)`\
`#>              [,1]          [,2]`\
`#> [1,] 0.000000e+00  2.775558e-17`\
`#> [2,] 2.775558e-17 -8.881784e-16`

## Other Features

The package provides the following functions, grouped as in the
[reference
index](https://jeksterslab.github.io/approxCTVAR/reference/index.html).

| Function | Purpose |
|----|----|
| [`CTVAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2SVAR.md) | Continuous-time VAR to structural VAR |
| [`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md) | Continuous-time VAR to reduced-form VAR |
| [`SVAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2CTVAR.md) | Structural VAR to continuous-time VAR |
| [`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md) | Reduced-form VAR to continuous-time VAR |
| [`SVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md) | Structural VAR to reduced-form VAR |
| [`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md) | Reduced-form VAR to structural VAR |
| [`FitCTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md) | Continuous-time parameters, intercepts, and means of a fitted VAR(1), with standard errors and confidence intervals |

## Documentation

See [GitHub Pages](https://jeksterslab.github.io/approxCTVAR/index.html)
for package documentation, including the
[transformations](https://jeksterslab.github.io/approxCTVAR/articles/transformations.html)
vignette, which compares exact sampling and the finite-difference
approximations, and the
[fitted-model](https://jeksterslab.github.io/approxCTVAR/articles/fit-ctvar.html)
vignette, which converts the estimates of a fitted model with their
uncertainty.

## Citation

To cite `approxCTVAR` in publications, please use
`utils::citation("approxCTVAR")`. The transformations follow Chow et al.
(2023).

## References

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), *Handbook
of structural equation modeling* (2nd ed.). The Guilford Press.

R Core Team. (2025). *R: A language and environment for statistical
computing*. R Foundation for Statistical Computing.
<https://www.R-project.org/>
