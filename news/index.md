# Changelog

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
