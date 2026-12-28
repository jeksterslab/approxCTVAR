approxCTVAR
================
Ivan Jacob Agaloos Pesigan

<!-- README.md is generated from .setup/readme/README.Rmd. Please edit that file -->

<!-- badges: start -->
[![CRAN Status](https://www.r-pkg.org/badges/version/approxCTVAR)](https://cran.r-project.org/package=approxCTVAR)
[![pages-build-deployment](https://github.com/jeksterslab/approxCTVAR/actions/workflows/pages/pages-build-deployment/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/pages/pages-build-deployment)
[![codecov](https://codecov.io/gh/jeksterslab/approxCTVAR/branch/main/graph/badge.svg?token=KVLUET3DJ6)](https://codecov.io/gh/jeksterslab/approxCTVAR)
[![Make Project (make all)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/make-all.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/make-all.yml)
[![Make Project](https://github.com/jeksterslab/approxCTVAR/actions/workflows/make.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/make.yml)
[![R-CMD-check-full](https://github.com/jeksterslab/approxCTVAR/actions/workflows/check-full.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/check-full.yml)
[![R-CMD-check-oldrel](https://github.com/jeksterslab/approxCTVAR/actions/workflows/check-oldrel.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/check-oldrel.yml)
[![R-CMD-check-standard](https://github.com/jeksterslab/approxCTVAR/actions/workflows/check-standard.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/check-standard.yml)
[![Compile LaTeX](https://github.com/jeksterslab/approxCTVAR/actions/workflows/latex.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/latex.yml)
[![Lint R Package](https://github.com/jeksterslab/approxCTVAR/actions/workflows/lint.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/lint.yml)
[![Non-ASCII Check](https://github.com/jeksterslab/approxCTVAR/actions/workflows/non-ascii-check.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/non-ascii-check.yml)
[![Package Website (GitHub Pages)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/pkgdown-gh-pages.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/pkgdown-gh-pages.yml)
[![rhub 1 (essential)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/rhub-1-essential.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/rhub-1-essential.yml)
[![rhub 2 (memory)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/rhub-2-memory.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/rhub-2-memory.yml)
[![rhub 3 (numerics), review only](https://github.com/jeksterslab/approxCTVAR/actions/workflows/rhub-3-numerics.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/rhub-3-numerics.yml)
[![rhub 4 (compilers), review only](https://github.com/jeksterslab/approxCTVAR/actions/workflows/rhub-4-compilers.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/rhub-4-compilers.yml)
[![Shell Check](https://github.com/jeksterslab/approxCTVAR/actions/workflows/shellcheck.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/shellcheck.yml)
[![Source Code](https://github.com/jeksterslab/approxCTVAR/actions/workflows/source.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/source.yml)
[![R Package Test Coverage](https://github.com/jeksterslab/approxCTVAR/actions/workflows/test-coverage.yml/badge.svg)](https://github.com/jeksterslab/approxCTVAR/actions/workflows/test-coverage.yml)
<!-- badges: end -->

## Description

Converts higher-order continuous-time vector autoregressive models to
structural and reduced-form discrete-time vector autoregressive models,
and back, using the backward finite-difference approximations in Chow et
al. (2023). Interval noise is computed exactly with the matrix
exponential functions in `simStateSpace`.

## Installation

You can install the CRAN release of `approxCTVAR` with:

``` r
install.packages("approxCTVAR")
```

You can install the development version of `approxCTVAR` from
[GitHub](https://github.com/jeksterslab/approxCTVAR) with:

``` r
if (!require("pak")) install.packages("pak")
pak::pkg_install("jeksterslab/approxCTVAR")
```

## Example

In this example, a bivariate first-order continuous-time vector
autoregressive model is converted to a discrete-time vector
autoregressive model at a sampling interval of one with the
`CTVAR2VAR()` function, and the result is compared with the exact
discretization from `simStateSpace::CTVAR2SSM()`.

``` r
library(package = "approxCTVAR")
```

### Set the model parameters.

``` r
iota <- c(0.32, 0.23)
phi <- list(
  matrix(
    data = c(
      -0.10, 0.05,
      0.05, -0.10
    ),
    nrow = 2
  )
)
sigma <- matrix(
  data = c(
    2.79, 0.06,
    0.06, 3.27
  ),
  nrow = 2
)
sigma_l <- t(x = chol(x = sigma))
```

### Approximate transformation.

``` r
approx <- CTVAR2VAR(
  iota = iota,
  phi = phi,
  sigma_l = sigma_l,
  delta_t = 1.0
)
approx
#> $alpha
#> [1] 0.3010352 0.2227743
#> 
#> $beta
#> $beta[[1]]
#>            [,1]       [,2]
#> [1,] 0.91097308 0.04140787
#> [2,] 0.04140787 0.91097308
#> 
#> 
#> $psi_l
#>           [,1]     [,2]
#> [1,] 1.5923846 0.000000
#> [2,] 0.1176299 1.719563
```

### Exact transformation.

``` r
exact <- simStateSpace::CTVAR2SSM(
  iota = iota,
  phi = phi,
  sigma_l = sigma_l,
  delta_t = 1.0
)
exact
#> $alpha
#>           [,1]
#> [1,] 0.3100258
#> [2,] 0.2264506
#> 
#> $beta
#>            [,1]       [,2]
#> [1,] 0.90596870 0.04526072
#> [2,] 0.04526072 0.90596870
#> 
#> $psi_l
#>           [,1]     [,2]
#> [1,] 1.5923846 0.000000
#> [2,] 0.1176299 1.719563
#> 
#> $lambda
#>      [,1] [,2]
#> [1,]    1    0
#> [2,]    0    1
```

### Compare.

The finite-difference approximation is close to the exact transition
matrix when the sampling interval is short relative to the dynamics. The
innovation covariance is exact in both.

``` r
approx$beta[[1]] - exact$beta
#>              [,1]         [,2]
#> [1,]  0.005004384 -0.003852857
#> [2,] -0.003852857  0.005004384
tcrossprod(x = approx$psi_l) - tcrossprod(x = exact$psi_l)
#>              [,1]          [,2]
#> [1,] 0.000000e+00  2.775558e-17
#> [2,] 2.775558e-17 -8.881784e-16
```

## Other Features

The package provides the following functions, grouped as in the
[reference
index](https://jeksterslab.github.io/approxCTVAR/reference/index.html).

| Function | Purpose |
|----|----|
| `CTVAR2SVAR()` | Continuous-time VAR to structural VAR |
| `CTVAR2VAR()` | Continuous-time VAR to reduced-form VAR |
| `SVAR2CTVAR()` | Structural VAR to continuous-time VAR |
| `VAR2CTVAR()` | Reduced-form VAR to continuous-time VAR |
| `SVAR2VAR()` | Structural VAR to reduced-form VAR |
| `VAR2SVAR()` | Reduced-form VAR to structural VAR |
| `FitCTVAR()` | Continuous-time parameters, intercepts, and means of a fitted VAR(1), with standard errors and confidence intervals |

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

<div id="refs" class="references csl-bib-body hanging-indent"
data-entry-spacing="0" data-line-spacing="2">

<div id="ref-Chow-Losardo-Park-etal-2023" class="csl-entry">

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), *Handbook
of structural equation modeling* (2nd ed.). The Guilford Press.

</div>

<div id="ref-RCoreTeam-2025" class="csl-entry">

R Core Team. (2025). *R: A language and environment for statistical
computing*. R Foundation for Statistical Computing.
<https://www.R-project.org/>

</div>

</div>
