## ---- test-approxCTVAR-var2-ctvar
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
            -0.10,
            0.05,
            0.05,
            -0.10
          ),
          nrow = k,
          ncol = k
        )
        beta_1 <- matrix(
          data = c(
            0.91,
            0.05,
            0.05,
            0.91
          ),
          nrow = k,
          ncol = k
        )
        sigma <- matrix(
          data = c(
            2.54,
            0.19,
            0.19,
            2.97
          ),
          nrow = k,
          ncol = k
        )
        m <- diag(x = k) - beta_0_star
        alpha <- c(solve(
          a = m,
          b = iota
        ))
        beta <- list(beta_1)
        psi_l <- t(x = chol(x = sigma))
        out <- approxCTVAR::VAR2CTVAR(
          alpha = alpha,
          beta = beta,
          psi_l = psi_l,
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
  text = "test-approxCTVAR-var2-ctvar",
  tol = 2.0e-02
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
        beta_0_star <- matrix(
          data = c(
            -0.10,
            0.05,
            0.05,
            -0.10
          ),
          nrow = k,
          ncol = k
        )
        beta_1_star <- diag(x = k)
        beta_1 <- matrix(
          data = c(
            0.91,
            0.05,
            0.05,
            0.91
          ),
          nrow = k,
          ncol = k
        )
        beta <- list(beta_1)
        out <- approxCTVAR::VAR2SVAR(
          alpha = null_vec,
          beta = beta,
          psi_l = null_mat,
          delta_t = delta_t
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$alpha_star) - c(null_vec)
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
              x = c(out$beta_star[[1]]) - c(beta_1_star)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$psi_star_l) - c(null_mat)
            ) <= tol
          )
        )
      }
    )
  },
  text = "test-approxCTVAR-var2-ctvar null",
  tol = 2.0e-02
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
        alpha_star <- c(
          0.31,
          0.23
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
        beta_1_star <- diag(x = k) / delta_t
        beta_1 <- matrix(
          data = c(
            0.98,
            0.01,
            0.01,
            0.98
          ),
          nrow = k,
          ncol = k
        )
        psi <- matrix(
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
        m <- diag(x = k) - beta_0_star
        alpha <- c(solve(
          a = m,
          b = alpha_star
        ))
        beta <- list(beta_1)
        psi_l <- t(x = chol(x = psi))
        out <- approxCTVAR::VAR2SVAR(
          alpha = alpha,
          beta = beta,
          psi_l = psi_l,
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
              x = c(out$beta_star[[1]]) - c(beta_1_star)
            ) <= tol
          )
        )
        testthat::expect_true(
          object = all(
            abs(
              x = c(out$psi_star_l %*% t(x = out$psi_star_l)) - c(psi_star)
            ) <= tol
          )
        )
      }
    )
  },
  text = "test-approxCTVAR-var2-ctvar ver-2",
  tol = 1.0e-01
)
