## ---- test-approxCTVAR-svar2-var
lapply(
  X = 1,
  FUN = function(i, text) {
    testthat::skip_on_cran()
    for (case_name in names(x = var_reference_fixtures)) {
      fixture <- var_reference_fixtures[[case_name]]
      testthat::test_that(
        desc = paste(text, case_name, "archived C++ reference"),
        code = {
          out <- do.call(what = approxCTVAR::SVAR2VAR, args = fixture$svar)
          testthat::expect_identical(
            object = names(x = out),
            expected = c("alpha", "beta", "psi_l")
          )
          testthat::expect_type(object = out$alpha, type = "double")
          testthat::expect_null(object = dim(x = out$alpha))
          testthat::expect_length(object = out$alpha, n = 2)
          testthat::expect_type(object = out$beta, type = "list")
          testthat::expect_length(
            object = out$beta,
            n = length(x = fixture$svar$beta_star)
          )
          testthat::expect_true(
            object = all(vapply(
              X = out$beta,
              FUN = function(beta) {
                identical(x = dim(x = beta), y = c(2L, 2L))
              },
              FUN.VALUE = logical(length = 1)
            ))
          )
          testthat::expect_identical(
            object = dim(x = out$psi_l),
            expected = c(2L, 2L)
          )
          testthat::expect_true(
            object = all(out$psi_l[upper.tri(x = out$psi_l)] == 0)
          )
          testthat::expect_equal(
            object = out,
            expected = fixture$expected,
            tolerance = 1.0e-10
          )
        }
      )
    }
    testthat::test_that(
      desc = paste(text, "input validation"),
      code = {
        bad <- list(
          list(
            args = list(alpha_star = array(data = 1, dim = c(1, 1, 2))),
            regexp = "must be a vector"
          ),
          list(
            args = list(alpha_star = c("bad", "bad")),
            regexp = "must be numeric"
          ),
          list(
            args = list(alpha_star = c(NA_real_, 0)),
            regexp = "only finite"
          ),
          list(args = list(beta_0_star = 1), regexp = "must be a matrix"),
          list(
            args = list(beta_0_star = matrix(
              data = "bad",
              nrow = 2,
              ncol = 2
            )),
            regexp = "must be numeric"
          ),
          list(
            args = list(beta_0_star = matrix(
              data = NA_real_,
              nrow = 2,
              ncol = 2
            )),
            regexp = "only finite"
          ),
          list(
            args = list(beta_star = diag(x = 2)),
            regexp = "must be a list"
          ),
          list(args = list(beta_star = list()), regexp = "positive length"),
          list(args = list(beta_star = list(1)), regexp = "list of matrices"),
          list(
            args = list(beta_star = list(matrix(
              data = "bad",
              nrow = 2,
              ncol = 2
            ))),
            regexp = "numeric matrices"
          ),
          list(
            args = list(beta_star = list(matrix(
              data = NA_real_,
              nrow = 2,
              ncol = 2
            ))),
            regexp = "only finite"
          ),
          list(args = list(psi_star_l = 1), regexp = "must be a matrix"),
          list(
            args = list(psi_star_l = matrix(
              data = "bad",
              nrow = 2,
              ncol = 2
            )),
            regexp = "must be numeric"
          ),
          list(
            args = list(psi_star_l = matrix(
              data = NA_real_,
              nrow = 2,
              ncol = 2
            )),
            regexp = "only finite"
          ),
          list(
            args = list(beta_0_star = matrix(
              data = numeric(length = 0),
              nrow = 0,
              ncol = 0
            )),
            regexp = "positive dimensions"
          ),
          list(
            args = list(beta_0_star = matrix(data = 0, nrow = 2, ncol = 3)),
            regexp = "must be square"
          ),
          list(args = list(alpha_star = 0), regexp = "length equal"),
          list(
            args = list(beta_star = list(diag(x = 3))),
            regexp = "same square dimensions"
          ),
          list(
            args = list(psi_star_l = diag(x = 3)),
            regexp = "dimensions compatible"
          ),
          list(
            args = list(psi_star_l = matrix(
              data = c(0.6, 0, 0.1, 0.5),
              nrow = 2
            )),
            regexp = "lower triangular"
          ),
          list(
            args = list(psi_star_l = diag(x = c(-0.6, 0.5))),
            regexp = "non-negative diagonal"
          ),
          list(
            args = list(beta_0_star = diag(x = 2)),
            regexp = "nonsingular"
          )
        )
        for (check in bad) {
          args <- var_reference_fixtures[[1]]$svar
          args[names(x = check$args)] <- check$args
          testthat::expect_error(
            object = do.call(what = approxCTVAR::SVAR2VAR, args = args),
            regexp = check$regexp
          )
        }
      }
    )
  },
  text = "test-approxCTVAR-svar2-var"
)
