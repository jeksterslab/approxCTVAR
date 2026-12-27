## ---- test-approxCTVAR-fit-ctvar-jacobian
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::skip_on_cran()
    fixture <- .FitCTVARFixture()
    est <- c(fixture$fit$coef, a1 = 0.5, a2 = 0.2, b0 = 0.3)
    k <- length(x = est)
    vcov_est <- diag(x = 0.001, nrow = k) +
      1e-4 * crossprod(x = matrix(data = sin(x = seq_len(k^2)), nrow = k))
    dimnames(x = vcov_est) <- list(names(x = est), names(x = est))
    Fit <- function(...) {
      FitCTVAR(
        object = list(coef = est, vcov = vcov_est),
        beta = fixture$beta,
        psi = fixture$psi,
        intervals = c(0.5, 1, 2, 5),
        ...
      )
    }
    alpha <- c("a1", "a2")
    beta_0 <- matrix(data = c(NA, "b0", NA, NA), nrow = 2)
    testthat::test_that(
      desc = paste(text, "analytic equals numerical"),
      code = {
        for (args in list(
          list(),
          list(alpha = alpha),
          list(alpha = alpha, beta_0 = beta_0),
          list(beta_0 = beta_0)
        )) {
          numerical <- do.call(what = Fit, args = args)
          analytic <- do.call(
            what = Fit,
            args = c(args, list(jacobian = "analytic"))
          )
          testthat::expect_equal(
            object = unname(obj = analytic$jacobian),
            expected = unname(obj = numerical$jacobian),
            tolerance = tol
          )
          testthat::expect_equal(
            object = analytic$vcov,
            expected = numerical$vcov,
            tolerance = tol
          )
          testthat::expect_equal(
            object = analytic$est,
            expected = numerical$est
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "one variable, against the closed form"),
      code = {
        b <- 0.5
        one <- FitCTVAR(
          object = list(
            coef = c(b = b, p = 1),
            vcov = diag(x = 0.01, nrow = 2)
          ),
          beta = matrix(data = "b"),
          psi = matrix(data = "p"),
          delta_t = 2,
          intervals = 3,
          jacobian = "analytic"
        )
        slope <- one$jacobian[, "b"]
        names(x = slope) <- one$key$name
        # drift: log(b) / 2 and (1 - 1 / b) / 2; beta(3) = b^(3 / 2)
        testthat::expect_equal(
          object = unname(
            obj = slope[c(
              "exact:drift[y1,y1]",
              "approximate:drift[y1,y1]",
              "exact:beta(3)[y1,y1]",
              "exact:stationary[y1,y1]"
            )]
          ),
          expected = c(
            1 / (2 * b),
            1 / (2 * b^2),
            1.5 * b^0.5,
            2 * b / (1 - b^2)^2
          ),
          tolerance = 1e-10
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "inadmissible estimates and higher orders"),
      code = {
        Scalar <- function(b,
                           b0 = 0) {
          suppressWarnings(
            expr = FitCTVAR(
              object = list(
                coef = c(b = b, p = 1, b0 = b0),
                vcov = diag(x = 1e-6, nrow = 3)
              ),
              beta = matrix(data = "b"),
              psi = matrix(data = "p"),
              jacobian = "analytic",
              beta_0 = matrix(data = "b0")
            )
          )
        }
        # no real logarithm: only the approximate route has derivatives,
        # and its drift is not stable
        negative <- Scalar(b = -0.5)
        exact <- negative$key$route == "exact"
        testthat::expect_true(
          object = all(is.na(x = negative$jacobian[exact, ]))
        )
        testthat::expect_equal(
          object = is.na(x = negative$jacobian[!exact, "b"]),
          expected = negative$key$quantity[!exact] == "stationary"
        )
        # unstable: only the stationary covariance has no derivative
        unstable <- Scalar(b = 1.5)
        keep <- unstable$key$route == "exact"
        testthat::expect_equal(
          object = is.na(x = unstable$jacobian[keep, "b"]),
          expected = unstable$key$quantity[keep] == "stationary"
        )
        # singular I - beta_0
        testthat::expect_true(
          object = all(is.na(x = Scalar(b = 0.5, b0 = 1)$jacobian))
        )
        testthat::expect_message(
          object = order_2 <- FitCTVAR(
            object = list(
              coef = c(b1 = 1.4, b2 = -0.5, p = 0.1),
              vcov = diag(x = 1e-4, nrow = 3)
            ),
            beta = list(matrix(data = "b1"), matrix(data = "b2")),
            psi = matrix(data = "p"),
            jacobian = "analytic"
          ),
          regexp = "first-order"
        )
        testthat::expect_equal(
          object = order_2$args$jacobian,
          expected = "numerical"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "the grid of intervals"),
      code = {
        phi <- matrix(data = c(-0.5, 0.35, 0.15, -0.7), nrow = 2)
        rotation <- matrix(data = c(-0.2, 1, -1, -0.2), nrow = 2)
        sigma_l <- matrix(data = c(0.6, 0.1, 0, 0.5), nrow = 2)
        iota <- c(0.3, -0.1)
        intervals <- c(0.01, 0.5, 3, 20)
        lower <- c(1, 2, 4)
        # real and complex eigenvalues
        for (drift in list(phi, rotation)) {
          for (route in c("exact", "approximate")) {
            direct <- lapply(
              X = intervals,
              FUN = function(h) {
                if (route == "exact") {
                  out <- simStateSpace::LinSDE2SSM(
                    iota = iota,
                    phi = drift,
                    sigma_l = sigma_l,
                    delta_t = h
                  )
                } else {
                  out <- CTVAR2VAR(
                    iota = iota,
                    phi = list(drift),
                    sigma_l = sigma_l,
                    delta_t = h
                  )
                }
                c(
                  unlist(x = out$beta),
                  tcrossprod(x = out$psi_l)[lower],
                  out$alpha
                )
              }
            )
            testthat::expect_equal(
              object = .FitCTVARGrid(
                route = route,
                phi = drift,
                stationary = .LyapunovCT(
                  drift = drift,
                  diffusion = tcrossprod(x = sigma_l)
                ),
                center = -solve(a = drift, b = iota),
                intervals = intervals
              ),
              expected = unlist(x = direct),
              tolerance = 1e-10
            )
          }
        }
        # a defective drift has no eigendecomposition: the direct route
        testthat::expect_null(
          object = .FitCTVARGrid(
            route = "exact",
            phi = matrix(data = c(-0.5, 0, 1, -0.5), nrow = 2),
            stationary = diag(x = 2),
            center = NULL,
            intervals = 1
          )
        )
        defective <- FitCTVAR(
          object = list(
            coef = c(d = 0.5, u = 0.3, p = 1),
            vcov = diag(x = 1e-6, nrow = 3)
          ),
          beta = matrix(data = c("d", NA, "u", "d"), nrow = 2),
          psi = matrix(data = c("p", NA, NA, "p"), nrow = 2),
          intervals = 2,
          jacobian = "analytic"
        )
        testthat::expect_equal(
          object = unname(
            obj = defective$est[
              defective$key$route == "exact" &
                defective$key$quantity == "beta"
            ]
          ),
          expected = c(0.25, 0, 0.3, 0.25),
          tolerance = 1e-10
        )
      }
    )
  },
  text = "test-approxCTVAR-fit-ctvar-jacobian",
  tol = 1e-6
)
