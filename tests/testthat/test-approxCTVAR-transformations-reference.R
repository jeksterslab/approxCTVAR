## ---- test-approxCTVAR-transformations-reference
# Independent analytic fixtures complement the rounded chapter examples.
# Approximate (backward-difference) parts of
# simStateSpace's test-simStateSpace-transformations-reference.R.
lapply(
  X = c(
    0.2,
    0.5,
    1.0,
    2.0
  ),
  FUN = function(delta_t,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, delta_t),
      code = {
        testthat::skip_on_cran()
        # Scalar OU: closed-form interval covariance.
        drift <- -0.4
        diffusion <- 1.7
        intercept <- 0.3
        psi <- diffusion * expm1(x = 2 * drift * delta_t) / (2 * drift)
        # Table 1B coefficients use backward differences, not exp(A h).
        svar <- approxCTVAR::CTVAR2SVAR(
          iota = intercept,
          phi = list(matrix(data = drift)),
          sigma_l = matrix(data = sqrt(x = diffusion)),
          delta_t = delta_t
        )
        m <- 1 / delta_t - drift
        testthat::expect_equal(
          object = c(svar$beta_0_star),
          expected = 1 - m,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(svar$beta_star[[1]]),
          expected = 1 / delta_t,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(tcrossprod(x = svar$psi_star_l)),
          expected = m^2 * psi,
          tolerance = tol
        )
        inverse <- approxCTVAR::SVAR2CTVAR(
          alpha_star = svar$alpha_star,
          beta_0_star = svar$beta_0_star,
          beta_star = svar$beta_star,
          psi_star_l = svar$psi_star_l,
          delta_t = delta_t
        )
        testthat::expect_equal(
          object = c(inverse$iota),
          expected = intercept,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(inverse$phi[[1]]),
          expected = drift,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(tcrossprod(x = inverse$psi_l)),
          expected = psi,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(tcrossprod(x = inverse$sigma_l)),
          expected = diffusion,
          tolerance = tol
        )
        var <- approxCTVAR::CTVAR2VAR(
          iota = intercept,
          phi = list(matrix(data = drift)),
          sigma_l = matrix(data = sqrt(x = diffusion)),
          delta_t = delta_t
        )
        testthat::expect_equal(
          object = c(var$alpha),
          expected = intercept / m,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(var$beta[[1]]),
          expected = 1 / (1 - drift * delta_t),
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(tcrossprod(x = var$psi_l)),
          expected = psi,
          tolerance = tol
        )
      }
    )
  },
  text = "test-approxCTVAR-transformations-reference-scalar",
  tol = 1.0e-10
)

lapply(
  X = c(
    0.2,
    1.0,
    2.0
  ),
  FUN = function(delta_t,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = paste(text, delta_t),
      code = {
        testthat::skip_on_cran()
        # Integrated acceleration: state (position, velocity).
        h <- delta_t
        # Table 1B for p=2, and recovery of diffusion from projected Psi.
        svar <- approxCTVAR::CTVAR2SVAR(
          iota = 0.3,
          phi = list(
            matrix(data = 0),
            matrix(data = 0)
          ),
          sigma_l = matrix(data = 2),
          delta_t = h
        )
        testthat::expect_equal(
          object = c(svar$beta_0_star),
          expected = 1 - h^-2,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(svar$beta_star[[1]]),
          expected = 2 * h^-2,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(svar$beta_star[[2]]),
          expected = -h^-2,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(tcrossprod(x = svar$psi_star_l)),
          expected = 4 / (3 * h),
          tolerance = tol
        )
        inverse <- approxCTVAR::SVAR2CTVAR(
          alpha_star = svar$alpha_star,
          beta_0_star = svar$beta_0_star,
          beta_star = svar$beta_star,
          psi_star_l = svar$psi_star_l,
          delta_t = h
        )
        testthat::expect_equal(
          object = c(tcrossprod(x = inverse$sigma_l)),
          expected = 4,
          tolerance = tol
        )
        testthat::expect_equal(
          object = c(tcrossprod(x = inverse$psi_l)),
          expected = 4 * h^3 / 3,
          tolerance = tol
        )
      }
    )
  },
  text = "test-approxCTVAR-transformations-reference-singular-drift",
  tol = 1.0e-9
)

lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        phi <- list(
          matrix(
            data = c(
              -0.2,
              0.01,
              0.04,
              -0.3
            ),
            nrow = 2
          ),
          matrix(
            data = c(
              -0.5,
              0.03,
              0,
              -0.6
            ),
            nrow = 2
          ),
          matrix(
            data = c(
              -1,
              0,
              0.02,
              -1.2
            ),
            nrow = 2
          )
        )
        h <- 0.5
        sigma <- matrix(
          data = c(
            1,
            0.2,
            0.2,
            0.7
          ),
          nrow = 2
        )
        svar <- approxCTVAR::CTVAR2SVAR(
          iota = c(
            0.1,
            -0.2
          ),
          phi = phi,
          sigma_l = t(x = chol(x = sigma)),
          delta_t = h
        )
        testthat::expect_equal(
          object = svar$beta_0_star,
          expected = diag(x = 2) + phi[[1]] + phi[[2]] / h +
            phi[[3]] / h^2 - diag(x = 2) / h^3
        )
        testthat::expect_equal(
          object = svar$beta_star[[1]],
          expected = -phi[[2]] / h - 2 * phi[[3]] / h^2 + 3 * diag(x = 2) / h^3
        )
        testthat::expect_equal(
          object = svar$beta_star[[2]],
          expected = phi[[3]] / h^2 - 3 * diag(x = 2) / h^3
        )
        testthat::expect_equal(
          object = svar$beta_star[[3]],
          expected = diag(x = 2) / h^3
        )
        var <- approxCTVAR::SVAR2VAR(
          alpha_star = svar$alpha_star,
          beta_0_star = svar$beta_0_star,
          beta_star = svar$beta_star,
          psi_star_l = svar$psi_star_l
        )
        inverse <- approxCTVAR::VAR2CTVAR(
          alpha = var$alpha,
          beta = var$beta,
          psi_l = var$psi_l,
          delta_t = h
        )
        testthat::expect_equal(
          object = inverse$phi,
          expected = phi,
          tolerance = 1.0e-9
        )
        testthat::expect_equal(
          object = c(inverse$iota),
          expected = c(
            0.1,
            -0.2
          ),
          tolerance = 1.0e-9
        )
        testthat::expect_equal(
          object = tcrossprod(x = inverse$sigma_l),
          expected = sigma,
          tolerance = 1.0e-9
        )
      }
    )
  },
  text = "test-approxCTVAR-transformations-reference-third-order"
)

lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        testthat::expect_error(
          object = approxCTVAR::VAR2SVAR(
            alpha = 0,
            beta = list(),
            psi_l = matrix(data = 1)
          ),
          regexp = "positive length"
        )
        testthat::expect_error(
          object = approxCTVAR::VAR2SVAR(
            alpha = 0,
            beta = list(matrix(data = 0)),
            psi_l = matrix(data = 1)
          ),
          regexp = "nonsingular"
        )
        testthat::expect_error(
          object = approxCTVAR::CTVAR2VAR(
            iota = 0,
            phi = list(matrix(data = 1)),
            sigma_l = matrix(data = 1)
          ),
          regexp = "inverse"
        )
      }
    )
  },
  text = "test-approxCTVAR-transformations-reference-invalid-transforms"
)
