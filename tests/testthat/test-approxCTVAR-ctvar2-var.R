## ---- test-approxCTVAR-ctvar2-var
lapply(
  X = 1,
  FUN = function(i, text) {
    testthat::skip_on_cran()
    for (case_name in names(x = var_reference_fixtures)) {
      fixture <- var_reference_fixtures[[case_name]]
      testthat::test_that(
        desc = paste(text, case_name, "archived C++ reference"),
        code = {
          out <- do.call(what = approxCTVAR::CTVAR2VAR, args = fixture$input)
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
            n = length(x = fixture$input$phi)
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
      testthat::test_that(
        desc = paste(text, case_name, "structural composition"),
        code = {
          structural <- do.call(
            what = approxCTVAR::CTVAR2SVAR,
            args = fixture$input
          )
          testthat::expect_equal(
            object = do.call(what = approxCTVAR::SVAR2VAR, args = structural),
            expected = fixture$expected,
            tolerance = 1.0e-10
          )
        }
      )
      if (length(x = fixture$input$phi) == 1L) {
        testthat::test_that(
          desc = paste(text, case_name, "first-order inverse"),
          code = {
            forward <- do.call(
              what = approxCTVAR::CTVAR2VAR,
              args = fixture$input
            )
            inverse <- do.call(
              what = approxCTVAR::VAR2CTVAR,
              args = c(forward, list(delta_t = fixture$input$delta_t))
            )
            testthat::expect_equal(
              object = inverse$iota,
              expected = fixture$input$iota,
              tolerance = 1.0e-10
            )
            testthat::expect_equal(
              object = inverse$phi,
              expected = fixture$input$phi,
              tolerance = 1.0e-10
            )
            testthat::expect_equal(
              object = tcrossprod(x = inverse$sigma_l),
              expected = tcrossprod(x = fixture$input$sigma_l),
              tolerance = 1.0e-10
            )
          }
        )
      }
    }
    testthat::test_that(
      desc = paste(text, "input validation"),
      code = {
        bad <- list(
          list(
            args = list(iota = array(data = 1, dim = c(1, 1, 2))),
            regexp = "must be a vector"
          ),
          list(
            args = list(iota = c("bad", "bad")),
            regexp = "must be numeric"
          ),
          list(
            args = list(iota = c(NA_real_, 0)),
            regexp = "only finite"
          ),
          list(args = list(phi = diag(x = 2)), regexp = "must be a list"),
          list(args = list(phi = list()), regexp = "positive length"),
          list(args = list(phi = list(1)), regexp = "list of matrices"),
          list(
            args = list(phi = list(matrix(
              data = "bad",
              nrow = 2,
              ncol = 2
            ))),
            regexp = "numeric matrices"
          ),
          list(
            args = list(phi = list(matrix(
              data = NA_real_,
              nrow = 2,
              ncol = 2
            ))),
            regexp = "only finite"
          ),
          list(args = list(sigma_l = 1), regexp = "must be a matrix"),
          list(
            args = list(sigma_l = matrix(data = "bad", nrow = 2, ncol = 2)),
            regexp = "must be numeric"
          ),
          list(
            args = list(sigma_l = matrix(
              data = NA_real_,
              nrow = 2,
              ncol = 2
            )),
            regexp = "only finite"
          ),
          list(args = list(delta_t = "bad"), regexp = "must be numeric"),
          list(args = list(delta_t = c(1, 2)), regexp = "length 1"),
          list(args = list(delta_t = Inf), regexp = "must be finite"),
          list(args = list(delta_t = 0), regexp = "must be positive"),
          list(
            args = list(phi = list(matrix(
              data = numeric(length = 0),
              nrow = 0,
              ncol = 0
            ))),
            regexp = "positive dimensions"
          ),
          list(
            args = list(phi = list(matrix(data = 0, nrow = 2, ncol = 3))),
            regexp = "must be square"
          ),
          list(args = list(iota = 0), regexp = "length equal"),
          list(
            args = list(phi = list(diag(x = 2), diag(x = 3))),
            regexp = "same square dimensions"
          ),
          list(
            args = list(sigma_l = diag(x = 3)),
            regexp = "dimensions compatible"
          ),
          list(
            args = list(sigma_l = matrix(
              data = c(0.6, 0, 0.1, 0.5),
              nrow = 2
            )),
            regexp = "lower triangular"
          ),
          list(
            args = list(sigma_l = diag(x = c(-0.6, 0.5))),
            regexp = "non-negative diagonal"
          ),
          list(
            args = list(
              iota = 0,
              phi = list(matrix(data = 1)),
              sigma_l = matrix(data = 1),
              delta_t = 1
            ),
            regexp = "inverse"
          )
        )
        for (check in bad) {
          args <- var_reference_fixtures[[1]]$input
          args[names(x = check$args)] <- check$args
          testthat::expect_error(
            object = do.call(what = approxCTVAR::CTVAR2VAR, args = args),
            regexp = check$regexp
          )
        }
      }
    )
  },
  text = "test-approxCTVAR-ctvar2-var"
)
