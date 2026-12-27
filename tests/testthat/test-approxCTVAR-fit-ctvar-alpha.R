## ---- test-approxCTVAR-fit-ctvar-alpha
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::skip_on_cran()
    fixture <- .FitCTVARFixture()
    a <- c(0.5, 0.2)
    est <- c(fixture$fit$coef, alpha_1 = a[1], alpha_2 = a[2])
    vcov_est <- diag(x = 0.001, nrow = length(x = est))
    vcov_est[1, 9] <- 0.0003
    vcov_est[9, 1] <- 0.0003
    dimnames(x = vcov_est) <- list(names(x = est), names(x = est))
    fit <- list(coef = est, vcov = vcov_est)
    b <- matrix(data = c(0.6, 0.2, 0.1, 0.5), nrow = 2)
    psi_l <- t(
      x = chol(x = matrix(data = c(0.3, 0.05, 0.05, 0.4), nrow = 2))
    )
    intervals <- c(0.5, 1, 2)
    Fit <- function(...) {
      FitCTVAR(
        object = fit,
        beta = fixture$beta,
        psi = fixture$psi,
        intervals = intervals,
        ...
      )
    }
    out <- Fit(alpha = c("alpha_1", "alpha_2"))
    base <- Fit()
    Pick <- function(route,
                     quantity,
                     interval = NA) {
      unname(
        obj = out$est[
          out$key$route == route &
            out$key$quantity == quantity &
            out$key$interval %in% interval
        ]
      )
    }
    testthat::test_that(
      desc = paste(text, "the other quantities do not change"),
      code = {
        testthat::expect_false(
          object = any(
            c("iota", "alpha", "mean") %in% base$key$quantity
          )
        )
        testthat::expect_equal(
          object = out$est[base$key$name],
          expected = base$est,
          tolerance = tol
        )
        testthat::expect_equal(
          object = out$vcov[base$key$name, base$key$name],
          expected = base$vcov,
          tolerance = 1e-8
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "exact route equals simStateSpace"),
      code = {
        exact <- simStateSpace::SSM2LinSDE(
          alpha = a,
          beta = b,
          psi_l = psi_l,
          delta_t = 1
        )
        trans <- simStateSpace::LinSDE2SSM(
          iota = exact$iota,
          phi = exact$phi,
          sigma_l = exact$sigma_l,
          delta_t = 2
        )
        testthat::expect_equal(
          object = Pick(route = "exact", quantity = "iota"),
          expected = c(exact$iota),
          tolerance = tol
        )
        testthat::expect_equal(
          object = Pick(route = "exact", quantity = "alpha", interval = 2),
          expected = c(trans$alpha),
          tolerance = tol
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "approximate route equals VAR2CTVAR"),
      code = {
        approx <- VAR2CTVAR(
          alpha = a,
          beta = list(b),
          psi_l = psi_l,
          delta_t = 1
        )
        trans <- CTVAR2VAR(
          iota = approx$iota,
          phi = approx$phi,
          sigma_l = approx$sigma_l,
          delta_t = 0.5
        )
        testthat::expect_equal(
          object = Pick(route = "approximate", quantity = "iota"),
          expected = approx$iota,
          tolerance = tol
        )
        testthat::expect_equal(
          object = Pick(
            route = "approximate",
            quantity = "alpha",
            interval = 0.5
          ),
          expected = trans$alpha,
          tolerance = tol
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "both routes give the discrete-time mean"),
      code = {
        for (route in c("exact", "approximate")) {
          testthat::expect_equal(
            object = Pick(route = route, quantity = "mean"),
            expected = solve(a = diag(x = 2) - b, b = a),
            tolerance = tol
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "delta and Monte Carlo standard errors agree"),
      code = {
        mc <- Fit(
          alpha = c("alpha_1", "alpha_2"),
          method = "mc",
          R = 500L,
          seed = 42
        )
        keep <- out$key$quantity %in% c("iota", "alpha")
        ratio <- sqrt(x = diag(x = mc$vcov) / diag(x = out$vcov))[keep]
        testthat::expect_true(object = all(abs(x = ratio - 1) < 0.15))
      }
    )
    testthat::test_that(
      desc = paste(text, "names, fixed zeros, instability, and errors"),
      code = {
        testthat::expect_true(
          object = all(
            c(
              "exact:iota[x]",
              "exact:alpha(0.5)[y]",
              "approximate:mean[y]"
            ) %in% names(x = stats::coef(object = out))
          )
        )
        zero <- Fit(alpha = c(NA, NA))
        testthat::expect_equal(
          object = unname(obj = zero$est[["exact:mean[x]"]]),
          expected = 0
        )
        unstable <- suppressWarnings(
          expr = FitCTVAR(
            object = list(
              coef = c(b = 2, p = 1, a = 1),
              vcov = diag(x = 1e-6, nrow = 3)
            ),
            beta = matrix(data = "b"),
            psi = matrix(data = "p"),
            alpha = "a"
          )
        )
        testthat::expect_true(
          object = is.na(x = unstable$est[["exact:mean[y1]"]])
        )
        testthat::expect_true(
          object = is.finite(x = unstable$est[["exact:iota[y1]"]])
        )
        testthat::expect_error(
          object = Fit(alpha = "alpha_1"),
          regexp = "alpha"
        )
        testthat::expect_error(
          object = Fit(alpha = c(1, 2)),
          regexp = "alpha"
        )
        testthat::expect_error(
          object = Fit(alpha = c("alpha_1", "zeta")),
          regexp = "zeta"
        )
      }
    )
  },
  text = "test-approxCTVAR-fit-ctvar-alpha",
  tol = 1e-10
)
