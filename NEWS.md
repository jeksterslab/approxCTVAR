# approxCTVAR 0.1.0

## New features

- `FitCTVAR()` converts the transition matrix and the innovation covariance
  matrix of a fitted first-order model (any fit with `coef()` and `vcov()`
  methods, for example 'dynr' and 'OpenMx' fits, or a list with `coef` and
  `vcov`) to continuous-time parameters, by the exact route
  (`simStateSpace::SSM2LinSDE()`) and the approximate route of Chow et al.
  (2023) (`VAR2CTVAR()`): drift, diffusion, the transition and innovation
  covariance matrices at other intervals, and the stationary covariance
  matrix.
- Standard errors and confidence intervals by the delta method (numerical
  Jacobian, 'numDeriv'), the Monte Carlo method, or bootstrap estimates,
  with counts of the draws that fail by stage (innovation covariance,
  real logarithm, singular transition matrix, diffusion, stability).
- Methods for class `fitctvar`: `print()`, `summary()` (a tidy data frame),
  `coef()`, `vcov()`, and `confint()`.

# approxCTVAR 0.0.1

## Initial release

- `CTVAR2SVAR()`, `CTVAR2VAR()`, `SVAR2CTVAR()`, `SVAR2VAR()`,
  `VAR2CTVAR()`, and `VAR2SVAR()` moved from 'simStateSpace' 1.2.17 and
  rewritten in R. Results agree with the 'simStateSpace' 1.2.17 versions to
  1e-10.
- Vectors (`alpha`, `alpha_star`, `iota`) are returned as numeric vectors
  instead of one-column matrices.
- The interval covariance of the diffusion is computed with
  `simStateSpace::LinSDECovDeltaT()` instead of an internal copy of the same
  Van Loan (1978) algorithm (results agree to 1.4e-15).
- Documentation: the README and the landing vignette have an Example
  (`CTVAR2VAR()` against the exact `simStateSpace::CTVAR2SSM()`) and an Other
  Features table; the help page of `CTVAR2VAR()` gives the reduced-form
  equations; the reference index groups the functions by direction.
- Tests: one test file per exported function; a results check of all
  exported functions on fixed seeds (`.setup/tests-external/`).
