## ---- test-approxCTVAR-fit-ctvar
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::skip_on_cran()
    fixture <- .FitCTVARFixture()
    intervals <- c(0.5, 1, 2)
    out <- FitCTVAR(
      object = fixture$fit,
      beta = fixture$beta,
      psi = fixture$psi,
      delta_t = 1,
      intervals = intervals
    )
    b <- matrix(data = c(0.6, 0.2, 0.1, 0.5), nrow = 2)
    psi <- matrix(data = c(0.3, 0.05, 0.05, 0.4), nrow = 2)
    psi_l <- t(x = chol(x = psi))
    lower <- lower.tri(x = psi, diag = TRUE)
    Pick <- function(route,
                     quantity,
                     interval = NA) {
      keep <- out$key$route == route & out$key$quantity == quantity
      if (!is.na(x = interval)) {
        keep <- keep & out$key$interval %in% interval
      }
      unname(obj = out$est[keep])
    }
    testthat::test_that(
      desc = paste(text, "exact route equals simStateSpace"),
      code = {
        exact <- simStateSpace::SSM2LinSDE(
          alpha = c(0, 0),
          beta = b,
          psi_l = psi_l,
          delta_t = 1
        )
        trans <- simStateSpace::LinSDE2SSM(
          iota = c(0, 0),
          phi = exact$phi,
          sigma_l = exact$sigma_l,
          delta_t = 2
        )
        testthat::expect_equal(
          object = Pick(route = "exact", quantity = "drift"),
          expected = c(exact$phi),
          tolerance = tol
        )
        testthat::expect_equal(
          object = Pick(route = "exact", quantity = "diffusion"),
          expected = tcrossprod(x = exact$sigma_l)[lower],
          tolerance = tol
        )
        testthat::expect_equal(
          object = Pick(route = "exact", quantity = "beta", interval = 2),
          expected = c(trans$beta),
          tolerance = tol
        )
        testthat::expect_equal(
          object = Pick(route = "exact", quantity = "psi", interval = 2),
          expected = tcrossprod(x = trans$psi_l)[lower],
          tolerance = tol
        )
        # the round trip at delta_t
        testthat::expect_equal(
          object = Pick(route = "exact", quantity = "beta", interval = 1),
          expected = c(b),
          tolerance = tol
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "approximate route equals VAR2CTVAR"),
      code = {
        approx <- VAR2CTVAR(
          alpha = c(0, 0),
          beta = list(b),
          psi_l = psi_l,
          delta_t = 1
        )
        trans <- CTVAR2VAR(
          iota = c(0, 0),
          phi = approx$phi,
          sigma_l = approx$sigma_l,
          delta_t = 0.5
        )
        testthat::expect_equal(
          object = Pick(route = "approximate", quantity = "drift"),
          expected = c(approx$phi[[1]]),
          tolerance = tol
        )
        testthat::expect_equal(
          object = Pick(
            route = "approximate",
            quantity = "beta",
            interval = 0.5
          ),
          expected = c(trans$beta[[1]]),
          tolerance = tol
        )
        testthat::expect_equal(
          object = Pick(
            route = "approximate",
            quantity = "psi",
            interval = 0.5
          ),
          expected = tcrossprod(x = trans$psi_l)[lower],
          tolerance = tol
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "stationary covariance solves the Lyapunov equation"),
      code = {
        for (route in c("exact", "approximate")) {
          drift <- matrix(
            data = Pick(route = route, quantity = "drift"),
            nrow = 2
          )
          diffusion <- matrix(data = 0, nrow = 2, ncol = 2)
          diffusion[lower] <- Pick(route = route, quantity = "diffusion")
          diffusion[upper.tri(x = diffusion)] <- diffusion[2, 1]
          p <- matrix(data = 0, nrow = 2, ncol = 2)
          p[lower] <- Pick(route = route, quantity = "stationary")
          p[upper.tri(x = p)] <- p[2, 1]
          testthat::expect_equal(
            object = drift %*% p + p %*% t(x = drift) + diffusion,
            expected = matrix(data = 0, nrow = 2, ncol = 2),
            tolerance = tol
          )
        }
        # the exact route reproduces the discrete stationary covariance
        vec_p <- solve(
          a = diag(x = 4) - kronecker(X = b, Y = b),
          b = c(psi)
        )
        testthat::expect_equal(
          object = Pick(route = "exact", quantity = "stationary"),
          expected = matrix(data = vec_p, nrow = 2)[lower],
          tolerance = tol
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "delta method"),
      code = {
        testthat::expect_s3_class(object = out, class = "fitctvar")
        testthat::expect_equal(
          object = dim(x = out$vcov),
          expected = rep(x = nrow(x = out$key), times = 2)
        )
        testthat::expect_equal(
          object = out$vcov,
          expected = t(x = out$vcov),
          tolerance = tol
        )
        testthat::expect_equal(
          object = names(x = out$theta),
          expected = c(
            "beta_1_1",
            "beta_2_1",
            "beta_1_2",
            "beta_2_2",
            "psi_1_1",
            "psi_2_1",
            "psi_2_2"
          )
        )
        # beta(delta_t) is beta itself: its Jacobian is the identity
        testthat::expect_equal(
          object = unname(
            obj = out$jacobian[
              out$key$route == "exact" &
                out$key$quantity == "beta" &
                out$key$interval %in% 1,
              1:4
            ]
          ),
          expected = diag(x = 4),
          tolerance = 1e-6
        )
        testthat::expect_null(object = out$draws)
        testthat::expect_null(object = out$failures)
      }
    )
    testthat::test_that(
      desc = paste(text, "Monte Carlo and bootstrap"),
      code = {
        mc <- FitCTVAR(
          object = fixture$fit,
          beta = fixture$beta,
          psi = fixture$psi,
          intervals = intervals,
          method = "mc",
          R = 500L,
          seed = 42
        )
        testthat::expect_equal(
          object = mc$est,
          expected = out$est
        )
        testthat::expect_equal(
          object = mc$failures$count[mc$failures$stage == "kept"],
          expected = c(500, 500)
        )
        ratio <- sqrt(x = diag(x = mc$vcov)) / sqrt(x = diag(x = out$vcov))
        testthat::expect_true(
          object = all(abs(x = ratio - 1) < 0.15)
        )
        mc_small <- FitCTVAR(
          object = fixture$fit,
          beta = fixture$beta,
          psi = fixture$psi,
          intervals = intervals,
          method = "mc",
          R = 50L,
          seed = 42
        )
        set.seed(seed = 42)
        thetas <- .MVNDraws(
          n = 50L,
          mu = mc$theta,
          sigma = mc$vcov_theta
        )
        boot <- FitCTVAR(
          object = fixture$fit,
          beta = fixture$beta,
          psi = fixture$psi,
          intervals = intervals,
          method = "boot",
          boot = thetas
        )
        testthat::expect_equal(
          object = boot$draws,
          expected = mc_small$draws
        )
        mc_no_seed <- FitCTVAR(
          object = fixture$fit,
          beta = fixture$beta,
          psi = fixture$psi,
          method = "mc",
          R = 2L
        )
        testthat::expect_equal(
          object = nrow(x = mc_no_seed$draws),
          expected = 2
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "failures by stage"),
      code = {
        # beta = 2: the exact drift is unstable;
        # I - 2 * phi is singular for the approximate drift (phi = 0.5)
        testthat::expect_warning(
          object = unstable <- FitCTVAR(
            object = list(
              coef = c(b = 2, p = 1),
              vcov = diag(x = 1e-6, nrow = 2)
            ),
            beta = matrix(data = "b"),
            psi = matrix(data = "p"),
            intervals = 2
          ),
          regexp = "not admissible"
        )
        testthat::expect_equal(
          object = unstable$admissibility$exact$stage,
          expected = "stability"
        )
        testthat::expect_false(object = unstable$admissibility$exact$stable)
        testthat::expect_true(
          object = is.na(x = unstable$est[["exact:stationary[y1,y1]"]])
        )
        testthat::expect_equal(
          object = unstable$admissibility$approximate$stage,
          expected = "singular"
        )
        # beta = -0.5: no real logarithm
        negative <- suppressWarnings(
          expr = FitCTVAR(
            object = list(
              coef = c(b = -0.5, p = 1),
              vcov = diag(x = 1e-6, nrow = 2)
            ),
            beta = matrix(data = "b"),
            psi = matrix(data = "p"),
            method = "mc",
            R = 10L,
            seed = 1
          )
        )
        testthat::expect_equal(
          object = negative$admissibility$exact$stage,
          expected = "real_log"
        )
        testthat::expect_equal(
          object = negative$failures$count[
            negative$failures$route == "exact" &
              negative$failures$stage == "real_log"
          ],
          expected = 10
        )
        ci <- summary(object = negative)
        testthat::expect_true(
          object = all(is.na(x = ci$est[ci$route == "exact"]))
        )
        testthat::expect_true(
          object = all(is.na(x = ci[ci$route == "exact", "2.5%"]))
        )
        # psi = -1: not positive definite
        bad_psi <- suppressWarnings(
          expr = FitCTVAR(
            object = list(
              coef = c(b = 0.5, p = -1),
              vcov = diag(x = 1e-6, nrow = 2)
            ),
            beta = matrix(data = "b"),
            psi = matrix(data = "p"),
            method = "boot",
            boot = cbind(b = c(0.5, 0.5), p = c(-1, 1))
          )
        )
        testthat::expect_equal(
          object = bad_psi$admissibility$approximate$stage,
          expected = "psi"
        )
        testthat::expect_equal(
          object = bad_psi$failures$count[bad_psi$failures$stage == "psi"],
          expected = c(1, 1)
        )
        testthat::expect_equal(
          object = .FitCTVARStage(
            message = "sigma is not positive semidefinite."
          ),
          expected = "diffusion"
        )
        testthat::expect_equal(
          object = .FitCTVARStage(message = "Something else."),
          expected = "other"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "names and inputs"),
      code = {
        # unnamed variables, unnamed vcov, a fixed zero, a fitted object
        fit <- structure(
          .Data = list(
            est = c(b11 = 0.5, b22 = 0.4, p11 = 1, p22 = 1)
          ),
          class = "fitctvarmock"
        )
        registerS3method(
          genname = "coef",
          class = "fitctvarmock",
          method = function(object, ...) {
            object$est
          },
          envir = asNamespace(ns = "stats")
        )
        registerS3method(
          genname = "vcov",
          class = "fitctvarmock",
          method = function(object, ...) {
            diag(x = 1e-4, nrow = 4)
          },
          envir = asNamespace(ns = "stats")
        )
        diagonal <- FitCTVAR(
          object = fit,
          beta = matrix(data = c("b11", NA, NA, "b22"), nrow = 2),
          psi = matrix(data = c("p11", NA, NA, "p22"), nrow = 2)
        )
        testthat::expect_equal(
          object = unname(
            obj = diagonal$est[c(
              "exact:drift[y1,y1]",
              "exact:drift[y2,y1]"
            )]
          ),
          expected = c(log(x = 0.5), 0),
          tolerance = tol
        )
        testthat::expect_equal(
          object = .FitCTVARVars(
            beta = matrix(
              data = "b",
              dimnames = list(NULL, "a")
            )
          ),
          expected = "a"
        )
        params <- .FitCTVARParams(
          object = list(coef = c(a = 1), vcov = matrix(data = 1))
        )
        testthat::expect_equal(
          object = dimnames(x = params$vcov),
          expected = list("a", "a")
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        testthat::expect_error(
          object = FitCTVAR(
            object = fixture$fit,
            beta = fixture$beta,
            psi = matrix(data = c("psi_1_1", "psi_2_1", NA, "zeta"), nrow = 2)
          ),
          regexp = "zeta"
        )
        testthat::expect_error(
          object = FitCTVAR(
            object = fixture$fit,
            beta = fixture$beta,
            psi = fixture$psi,
            method = "mc",
            R = 1.5
          ),
          regexp = "R"
        )
        testthat::expect_error(
          object = FitCTVAR(
            object = fixture$fit,
            beta = fixture$beta,
            psi = fixture$psi,
            method = "boot"
          ),
          regexp = "boot"
        )
        testthat::expect_error(
          object = FitCTVAR(
            object = fixture$fit,
            beta = fixture$beta,
            psi = fixture$psi,
            intervals = -1
          ),
          regexp = "intervals"
        )
      }
    )
  },
  text = "test-approxCTVAR-fit-ctvar",
  tol = 1e-10
)
