## ---- test-approxCTVAR-ctvar2-svar
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        delta_t <- 1.0
        iota <- c(0.32, 0.23)
        phi <- list(
          matrix(
            data = c(
              -0.10, 0.05,
              0.05, -0.10
            ),
            nrow = 2,
            ncol = 2
          )
        )
        sigma <- matrix(
          data = c(
            2.79, 0.06,
            0.06, 3.27
          ),
          nrow = 2,
          ncol = 2
        )
        sigma_l <- t(x = chol(x = sigma))
        alpha_star <- c(0.32, 0.23)
        beta_0_star <- matrix(
          data = c(
            -0.10, 0.05,
            0.05, -0.10
          ),
          nrow = 2,
          ncol = 2
        )
        beta_star <- list(
          matrix(
            data = c(
              1.0, 0.0,
              0.0, 1.0
            ),
            nrow = 2,
            ncol = 2
          )
        )
        psi_star <- matrix(
          data = c(
            3.06, -0.08,
            -0.08, 3.58
          ),
          nrow = 2,
          ncol = 2
        )
        psi_star_l <- t(x = chol(x = psi_star))
        out <- approxCTVAR::CTVAR2SVAR(
          iota = iota,
          phi = phi,
          sigma_l = sigma_l,
          delta_t = delta_t
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$alpha_star) - c(alpha_star)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$beta_0_star) - c(beta_0_star)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$beta_star[[1]]) - c(beta_star[[1]])
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$psi_star_l) - c(psi_star_l)
            ) <= 0.01
          )
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "column matrix iota"),
      code = {
        testthat::skip_on_cran()
        phi <- list(matrix(data = c(-0.5, 0.1, 0, -0.4), nrow = 2))
        sigma_l <- diag(x = c(0.3, 0.2))
        testthat::expect_identical(
          object = approxCTVAR::CTVAR2SVAR(
            iota = matrix(data = c(0.1, 0.2)),
            phi = phi,
            sigma_l = sigma_l
          ),
          expected = approxCTVAR::CTVAR2SVAR(
            iota = c(0.1, 0.2),
            phi = phi,
            sigma_l = sigma_l
          )
        )
      }
    )
  },
  text = "test-approxCTVAR-ctvar2-svar",
  tol = 1.0e-08
)
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        delta_t <- 1.0
        iota <- c(0, 0)
        phi <- list(
          matrix(
            data = c(
              -0.10, 0.05,
              0.05, -0.10
            ),
            nrow = 2,
            ncol = 2
          )
        )
        sigma_l <- sigma <- matrix(
          data = c(
            0, 0,
            0, 0
          ),
          nrow = 2,
          ncol = 2
        )
        alpha_star <- c(0, 0)
        beta_0_star <- matrix(
          data = c(
            -0.10, 0.05,
            0.05, -0.10
          ),
          nrow = 2,
          ncol = 2
        )
        beta_star <- list(
          matrix(
            data = c(
              1.0, 0.0,
              0.0, 1.0
            ),
            nrow = 2,
            ncol = 2
          )
        )
        psi_star_l <- psi_star <- matrix(
          data = c(
            0, 0,
            0, 0
          ),
          nrow = 2,
          ncol = 2
        )
        out <- approxCTVAR::CTVAR2SVAR(
          iota = iota,
          phi = phi,
          sigma_l = sigma_l,
          delta_t = delta_t
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$alpha_star) - c(alpha_star)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$beta_0_star) - c(beta_0_star)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$beta_star[[1]]) - c(beta_star[[1]])
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$psi_star_l) - c(psi_star_l)
            ) <= 0.01
          )
        )
      }
    )
  },
  text = "test-approxCTVAR-ctvar2-svar null",
  tol = 1.0e-08
)
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::test_that(
      desc = text,
      code = {
        testthat::skip_on_cran()
        delta_t <- 0.2
        iota <- c(0.32, 0.23)
        phi <- list(
          matrix(
            data = c(
              -0.10, 0.05,
              0.05, -0.10
            ),
            nrow = 2,
            ncol = 2
          )
        )
        sigma <- matrix(
          data = c(
            2.79, 0.06,
            0.06, 3.27
          ),
          nrow = 2,
          ncol = 2
        )
        sigma_l <- t(x = chol(x = sigma))
        alpha_star <- c(0.32, 0.23)
        beta_0_star <- matrix(
          data = c(
            -4.10, 0.05,
            0.05, -4.10
          ),
          nrow = 2,
          ncol = 2
        )
        beta_star <- list(
          matrix(
            data = c(
              5.0, 0.0,
              0.0, 5.0
            ),
            nrow = 2,
            ncol = 2
          )
        )
        psi_star <- matrix(
          data = c(
            14.22, 0.16,
            0.16, 16.67
          ),
          nrow = 2,
          ncol = 2
        )
        psi_star_l <- t(x = chol(x = psi_star))
        out <- approxCTVAR::CTVAR2SVAR(
          iota = iota,
          phi = phi,
          sigma_l = sigma_l,
          delta_t = delta_t
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$alpha_star) - c(alpha_star)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$beta_0_star) - c(beta_0_star)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$beta_star[[1]]) - c(beta_star[[1]])
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$psi_star_l) - c(psi_star_l)
            ) <= 0.01
          )
        )
      }
    )
  },
  text = "test-approxCTVAR-ctvar2-svar ver-2",
  tol = 1.0e-08
)
