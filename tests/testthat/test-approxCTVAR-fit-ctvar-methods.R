## ---- test-approxCTVAR-fit-ctvar-methods
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::skip_on_cran()
    fixture <- .FitCTVARFixture()
    delta <- FitCTVAR(
      object = fixture$fit,
      beta = fixture$beta,
      psi = fixture$psi,
      intervals = c(1, 2)
    )
    mc <- FitCTVAR(
      object = fixture$fit,
      beta = fixture$beta,
      psi = fixture$psi,
      intervals = c(1, 2),
      method = "mc",
      R = 100L,
      seed = 1
    )
    testthat::test_that(
      desc = paste(text, "print"),
      code = {
        testthat::expect_output(
          object = print(x = delta),
          regexp = "Method: delta"
        )
        testthat::expect_output(
          object = print(x = mc, alpha = c(0.05, 0.01)),
          regexp = "Draws by route and stage"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "summary"),
      code = {
        s <- summary(object = delta, alpha = c(0.05, 0.01))
        testthat::expect_equal(
          object = names(x = s)[-(1:9)],
          expected = c("0.5%", "2.5%", "97.5%", "99.5%")
        )
        testthat::expect_equal(
          object = s[["97.5%"]],
          expected = s$est + stats::qnorm(p = 0.975) * s$se
        )
        s_mc <- summary(object = mc)
        testthat::expect_equal(
          object = s_mc$R,
          expected = rep(x = 100, times = nrow(x = s_mc))
        )
        testthat::expect_true(
          object = all(s_mc[["2.5%"]] <= s_mc[["97.5%"]])
        )
        testthat::expect_error(
          object = summary(object = delta, alpha = 2),
          regexp = "alpha"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "coef, vcov, confint"),
      code = {
        testthat::expect_equal(
          object = stats::coef(object = delta),
          expected = delta$est
        )
        testthat::expect_equal(
          object = stats::vcov(object = delta),
          expected = delta$vcov
        )
        ci <- stats::confint(object = delta)
        testthat::expect_equal(
          object = dim(x = ci),
          expected = c(length(x = delta$est), 2)
        )
        ci_one <- stats::confint(
          object = mc,
          parm = "exact:drift[x,x]",
          level = 0.9
        )
        testthat::expect_equal(
          object = colnames(x = ci_one),
          expected = c("5%", "95%")
        )
        testthat::expect_equal(
          object = rownames(x = ci_one),
          expected = "exact:drift[x,x]"
        )
      }
    )
  },
  text = "test-approxCTVAR-fit-ctvar-methods"
)
