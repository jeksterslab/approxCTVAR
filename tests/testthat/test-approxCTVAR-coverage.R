## ---- test-approxCTVAR-coverage
lapply(
  X = 1,
  FUN = function(i, text) {
    testthat::skip_on_cran()
    testthat::test_that(
      desc = paste(text, "factors singular positive semidefinite matrices"),
      code = {
        matrices <- list(
          matrix(data = 0, nrow = 2, ncol = 2),
          tcrossprod(x = c(1, 2, 0)),
          tcrossprod(x = c(0, 1, 2))
        )
        for (x in matrices) {
          out <- .LowerCholPSD(x = x, name = "x")
          testthat::expect_equal(object = tcrossprod(x = out), expected = x)
          testthat::expect_true(object = all(out[upper.tri(x = out)] == 0))
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "rejects invalid matrices in the lower factor"),
      code = {
        testthat::expect_error(
          object = .LowerCholPSD(x = diag(x = c(1, -1)), name = "x"),
          regexp = "x is not positive semidefinite"
        )
        testthat::expect_error(
          object = .LowerCholPSD(x = diag(x = c(1, Inf)), name = "x"),
          regexp = "x must be finite"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "rejects inconsistent near-semidefinite matrices"),
      code = {
        # These matrices pass the eigenvalue tolerance check. The first two
        # expose a negative updated pivot and an inconsistent zero pivot.
        eps <- .Machine$double.eps
        negative_pivot <- diag(x = c(eps^2, 0, 1))
        negative_pivot[1, 2] <- eps
        negative_pivot[2, 1] <- eps
        zero_pivot <- matrix(data = c(0, 1e-8, 1e-8, 1), nrow = 2)
        testthat::expect_error(
          object = .LowerCholPSD(x = negative_pivot, name = "x"),
          regexp = "x is not positive semidefinite"
        )
        testthat::expect_error(
          object = .LowerCholPSD(x = zero_pivot, name = "x"),
          regexp = "x factorization failed"
        )

        # Each omitted entry is below the pivot tolerance. Together they
        # exceed the reconstruction tolerance in the first row.
        large_residual <- diag(x = c(0, rep(x = 1, times = 12)))
        off_diagonal <- 0.9 * 100 * eps * nrow(x = large_residual)
        large_residual[1, -1] <- off_diagonal
        large_residual[-1, 1] <- off_diagonal
        testthat::expect_error(
          object = .LowerCholPSD(x = large_residual, name = "x"),
          regexp = "x factorization residual is too large"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "detects loss of diffusion identifiability"),
      code = {
        drift <- matrix(data = -1, nrow = 1)
        testthat::expect_error(
          object = .RecoverCTDiffusion(
            phi = list(drift, drift),
            psi = matrix(data = 0, nrow = 1),
            h = 1e-120
          ),
          regexp = "CTVAR diffusion is not uniquely recoverable"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "rejects a singular final lag in VAR conversion"),
      code = {
        zero <- matrix(data = 0, nrow = 1)
        testthat::expect_error(
          object = .VAR2SVAR(
            alpha = 0,
            beta = list(zero),
            psi_l = zero,
            delta_t = 1
          ),
          regexp = "Solving for the inverse of the final VAR lag failed"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "accepts matrix intercepts in second-order models"),
      code = {
        alpha <- 0.1
        beta <- list(
          matrix(data = 0.9, nrow = 1),
          matrix(data = -0.2, nrow = 1)
        )
        psi_l <- matrix(data = 1, nrow = 1)
        svar <- approxCTVAR::VAR2SVAR(
          alpha = alpha,
          beta = beta,
          psi_l = psi_l
        )
        svar_matrix <- svar
        svar_matrix$alpha_star <- as.matrix(x = svar$alpha_star)
        testthat::expect_equal(
          object = do.call(what = approxCTVAR::SVAR2VAR, args = svar_matrix),
          expected = list(alpha = alpha, beta = beta, psi_l = psi_l)
        )
        testthat::expect_equal(
          object = do.call(what = approxCTVAR::SVAR2CTVAR, args = svar_matrix),
          expected = do.call(what = approxCTVAR::SVAR2CTVAR, args = svar)
        )
        testthat::expect_equal(
          object = approxCTVAR::VAR2CTVAR(
            alpha = as.matrix(x = alpha),
            beta = beta,
            psi_l = psi_l
          ),
          expected = approxCTVAR::VAR2CTVAR(
            alpha = alpha,
            beta = beta,
            psi_l = psi_l
          )
        )
      }
    )
  },
  text = "test-approxCTVAR-coverage"
)
