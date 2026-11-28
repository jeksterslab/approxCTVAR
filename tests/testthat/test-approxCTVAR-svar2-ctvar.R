## ---- test-approxCTVAR-svar2-ctvar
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
        out <- approxCTVAR::SVAR2CTVAR(
          alpha_star = alpha_star,
          beta_0_star = beta_0_star,
          beta_star = beta_star,
          psi_star_l = psi_star_l,
          delta_t = delta_t
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$iota) - c(iota)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$phi[[1]]) - c(phi[[1]])
            ) <= tol
          )
        )
        # Diffusion recovered from the rounded chapter covariance.
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$sigma_l) - c(sigma_l)
            ) <= 0.01
          )
        )
      }
    )
  },
  text = "test-approxCTVAR-svar2-ctvar",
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
        k <- 2
        null_vec <- rep(
          x = 0.0,
          times = k
        )
        null_mat <- matrix(
          data = 0.0,
          nrow = k,
          ncol = k
        )
        phi_0 <- matrix(
          data = c(
            -0.10,
            0.05,
            0.05,
            -0.10
          ),
          nrow = k,
          ncol = k
        )
        beta_star <- list(diag(x = k))
        out <- approxCTVAR::SVAR2CTVAR(
          alpha_star = null_vec,
          beta_0_star = phi_0,
          beta_star = beta_star,
          psi_star_l = null_mat,
          delta_t = delta_t
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$iota) - c(null_vec)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$phi[[1]]) - c(phi_0)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$psi_l) - c(null_mat)
            ) <= tol
          )
        )
      }
    )
  },
  text = "test-approxCTVAR-svar2-ctvar null",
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
        k <- 2
        iota <- c(
          0.31,
          0.23
        )
        phi_0 <- matrix(
          data = c(
            -0.10,
            0.05,
            0.05,
            -0.10
          ),
          nrow = k,
          ncol = k
        )
        beta_0_star <- matrix(
          data = c(
            -4.10,
            0.05,
            0.05,
            -4.10
          ),
          nrow = k,
          ncol = k
        )
        beta_star <- list(diag(x = k) / delta_t)
        sigma <- matrix(
          data = c(
            0.55,
            0.02,
            0.02,
            0.64
          ),
          nrow = k,
          ncol = k
        )
        psi_star <- matrix(
          data = c(
            14.22,
            0.16,
            0.16,
            16.67
          ),
          nrow = k,
          ncol = k
        )
        psi_star_l <- t(x = chol(x = psi_star))
        out <- approxCTVAR::SVAR2CTVAR(
          alpha_star = iota,
          beta_0_star = beta_0_star,
          beta_star = beta_star,
          psi_star_l = psi_star_l,
          delta_t = delta_t
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$iota) - c(iota)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$phi[[1]]) - c(phi_0)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$psi_l %*% t(x = out$psi_l)) - c(sigma)
            ) <= tol
          )
        )
      }
    )
  },
  text = "test-approxCTVAR-svar2-ctvar ver-2",
  tol = 2.0e-02
)
