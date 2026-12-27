## ---- test-approxCTVAR-fit-ctvar-order
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::skip_on_cran()
    q <- 2
    Names <- function(prefix) {
      matrix(
        data = paste0(prefix, "_", c("1_1", "2_1", "1_2", "2_2")),
        nrow = q
      )
    }
    # Admissible VAR(p) parameters from a stable CTVAR(p)
    cases <- list(
      list(
        phi = list(
          matrix(data = c(-0.2, 0.01, 0.04, -0.3), nrow = q),
          matrix(data = c(-0.5, 0.03, 0, -0.6), nrow = q)
        )
      ),
      list(
        phi = list(
          matrix(data = c(-0.5, 0.01, 0.04, -0.4), nrow = q),
          matrix(data = c(-1.5, 0.03, 0, -1.4), nrow = q),
          matrix(data = c(-2, 0, 0.01, -1.8), nrow = q)
        )
      )
    )
    Setup <- function(phi) {
      p <- length(x = phi)
      iota <- c(0.1, -0.2)
      sigma_l <- matrix(data = c(0.6, 0.1, 0, 0.5), nrow = q)
      var <- CTVAR2VAR(
        iota = iota,
        phi = phi,
        sigma_l = sigma_l,
        delta_t = 0.5
      )
      beta <- lapply(
        X = seq_len(length.out = p),
        FUN = function(j) {
          Names(prefix = paste0("beta", j))
        }
      )
      psi <- Names(prefix = "psi")
      lower <- lower.tri(x = psi, diag = TRUE)
      est <- c(
        unlist(x = var$beta),
        tcrossprod(x = var$psi_l)[lower],
        var$alpha
      )
      names(x = est) <- c(
        unlist(x = beta),
        psi[lower],
        "alpha_1",
        "alpha_2"
      )
      vcov_est <- diag(x = 1e-10, nrow = length(x = est))
      dimnames(x = vcov_est) <- list(names(x = est), names(x = est))
      list(
        iota = iota,
        sigma_l = sigma_l,
        lower = lower,
        beta = beta,
        psi = psi,
        fit = list(coef = est, vcov = vcov_est)
      )
    }
    Pick <- function(out,
                     quantity,
                     interval = NA) {
      unname(
        obj = out$est[
          out$key$quantity == quantity & out$key$interval %in% interval
        ]
      )
    }
    testthat::test_that(
      desc = paste(text, "orders 2 and 3 return the generating model"),
      code = {
        for (case in cases) {
          phi <- case$phi
          p <- length(x = phi)
          setup <- Setup(phi = phi)
          out <- FitCTVAR(
            object = setup$fit,
            beta = setup$beta,
            psi = setup$psi,
            delta_t = 0.5,
            intervals = c(0.5, 0.25),
            alpha = c("alpha_1", "alpha_2")
          )
          testthat::expect_equal(
            object = unique(x = out$key$route),
            expected = "approximate"
          )
          testthat::expect_equal(
            object = out$admissibility$exact$stage,
            expected = "not_available"
          )
          for (m in seq_len(length.out = p)) {
            testthat::expect_equal(
              object = Pick(out = out, quantity = paste0("drift_", m - 1)),
              expected = c(phi[[m]]),
              tolerance = tol
            )
          }
          testthat::expect_equal(
            object = Pick(out = out, quantity = "diffusion"),
            expected = tcrossprod(x = setup$sigma_l)[setup$lower],
            tolerance = tol
          )
          var_h <- CTVAR2VAR(
            iota = setup$iota,
            phi = phi,
            sigma_l = setup$sigma_l,
            delta_t = 0.25
          )
          testthat::expect_equal(
            object = Pick(
              out = out,
              quantity = paste0("beta_", p),
              interval = 0.25
            ),
            expected = c(var_h$beta[[p]]),
            tolerance = tol
          )
          testthat::expect_equal(
            object = Pick(out = out, quantity = "mean"),
            expected = c(-solve(a = phi[[1]], b = setup$iota)),
            tolerance = tol
          )
          # the interval covariance tends to the stationary covariance
          a <- .DerivativeCompanion(phi = phi)
          n <- nrow(x = a)
          noise <- (n - q) + seq_len(length.out = q)
          input <- matrix(data = 0, nrow = n, ncol = n)
          input[noise, noise] <- tcrossprod(x = setup$sigma_l)
          limit <- simStateSpace::LinSDECovDeltaT(
            phi = a,
            sigma = input,
            delta_t = 200
          )[seq_len(length.out = q), seq_len(length.out = q)]
          testthat::expect_equal(
            object = Pick(out = out, quantity = "stationary"),
            expected = limit[setup$lower],
            tolerance = 1e-6
          )
        }
      }
    )
    testthat::test_that(
      desc = paste(text, "structural, Monte Carlo, and a list of one lag"),
      code = {
        setup <- Setup(phi = cases[[1]]$phi)
        Fit <- function(...) {
          FitCTVAR(
            object = setup$fit,
            beta = setup$beta,
            psi = setup$psi,
            delta_t = 0.5,
            ...
          )
        }
        svar <- Fit(beta_0 = matrix(data = NA, nrow = q, ncol = q))
        testthat::expect_equal(
          object = Pick(
            out = svar,
            quantity = "beta_star_2",
            interval = 0.5
          ),
          expected = c(-4, 0, 0, -4),
          tolerance = tol
        )
        mc <- Fit(method = "mc", R = 20L, seed = 1)
        testthat::expect_equal(
          object = mc$failures$count[mc$failures$stage == "kept"],
          expected = 20
        )
        fixture <- .FitCTVARFixture()
        testthat::expect_equal(
          object = FitCTVAR(
            object = fixture$fit,
            beta = list(fixture$beta),
            psi = fixture$psi
          )$est,
          expected = FitCTVAR(
            object = fixture$fit,
            beta = fixture$beta,
            psi = fixture$psi
          )$est
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "errors"),
      code = {
        setup <- Setup(phi = cases[[1]]$phi)
        for (beta in list(
          list(),
          list(setup$beta[[1]], "beta2_1_1"),
          list(setup$beta[[1]], matrix(data = "beta2_1_1"))
        )) {
          testthat::expect_error(
            object = FitCTVAR(
              object = setup$fit,
              beta = beta,
              psi = setup$psi
            ),
            regexp = "beta"
          )
        }
      }
    )
  },
  text = "test-approxCTVAR-fit-ctvar-order",
  tol = 1e-8
)
