# Changelog

## approxCTVAR 0.1.0

### New features

- [`FitCTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)
  converts the transition matrix and the innovation covariance matrix of
  a fitted first-order model (any fit with
  [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) methods, for example
  ‘dynr’ and ‘OpenMx’ fits, or a list with `coef` and `vcov`) to
  continuous-time parameters, by the exact route
  ([`simStateSpace::SSM2LinSDE()`](https://jeksterslab.github.io/simStateSpace//reference/SSM2LinSDE.html))
  and the approximate route of Chow et al. (2023)
  ([`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md)):
  drift, diffusion, the transition and innovation covariance matrices at
  other intervals, and the stationary covariance matrix.
- Standard errors and confidence intervals by the delta method
  (numerical Jacobian, ‘numDeriv’), the Monte Carlo method, or bootstrap
  estimates, with counts of the draws that fail by stage (innovation
  covariance, real logarithm, singular transition matrix, diffusion,
  stability).
- Methods for class `fitctvar`:
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) (a tidy data
  frame), [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), and
  [`confint()`](https://rdrr.io/r/stats/confint.html).

## approxCTVAR 0.0.1

### Initial release

- [`CTVAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2SVAR.md),
  [`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md),
  [`SVAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2CTVAR.md),
  [`SVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md),
  [`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md),
  and
  [`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md)
  moved from ‘simStateSpace’ 1.2.17 and rewritten in R. Results agree
  with the ‘simStateSpace’ 1.2.17 versions to 1e-10.
- Vectors (`alpha`, `alpha_star`, `iota`) are returned as numeric
  vectors instead of one-column matrices.
- The interval covariance of the diffusion is computed with
  [`simStateSpace::LinSDECovDeltaT()`](https://jeksterslab.github.io/simStateSpace//reference/LinSDECovDeltaT.html)
  instead of an internal copy of the same Van Loan (1978) algorithm
  (results agree to 1.4e-15).
- Documentation: the README and the landing vignette have an Example
  ([`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md)
  against the exact
  [`simStateSpace::CTVAR2SSM()`](https://jeksterslab.github.io/simStateSpace//reference/CTVAR2SSM.html))
  and an Other Features table; the help page of
  [`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md)
  gives the reduced-form equations; the reference index groups the
  functions by direction.
- Tests: one test file per exported function; a results check of all
  exported functions on fixed seeds (`.setup/tests-external/`).
