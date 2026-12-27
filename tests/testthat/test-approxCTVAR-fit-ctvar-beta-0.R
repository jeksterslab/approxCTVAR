## ---- test-approxCTVAR-fit-ctvar-beta-0
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::skip_on_cran()
    fixture <- .FitCTVARFixture()
    b0 <- matrix(data = c(0, 0.3, 0, 0), nrow = 2)
    b1 <- matrix(data = c(0.6, 0.2, 0.1, 0.5), nrow = 2)
    psi_star <- matrix(data = c(0.3, 0.05, 0.05, 0.4), nrow = 2)
    a <- c(0.5, 0.2)
    est <- c(
      fixture$fit$coef,
      alpha_1 = a[1],
      alpha_2 = a[2],
      beta_0_2_1 = 0.3
    )
    vcov_est <- diag(x = 0.001, nrow = length(x = est))
    dimnames(x = vcov_est) <- list(names(x = est), names(x = est))
    fit <- list(coef = est, vcov = vcov_est)
    beta_0 <- matrix(data = c(NA, "beta_0_2_1", NA, NA), nrow = 2)
    alpha <- c("alpha_1", "alpha_2")
    intervals <- c(0.5, 1)
    out <- FitCTVAR(
      object = fit,
      beta = fixture$beta,
      psi = fixture$psi,
      intervals = intervals,
      alpha = alpha,
      beta_0 = beta_0
    )
    testthat::test_that(
      desc = paste(text, "equals the reduced form converted by hand"),
      code = {
        m_inv <- solve(a = diag(x = 2) - b0)
        psi <- m_inv %*% psi_star %*% t(x = m_inv)
        reduced <- est
        reduced[c(fixture$beta)] <- c(m_inv %*% b1)
        reduced[c("psi_1_1", "psi_2_1", "psi_2_2")] <- psi[c(1, 2, 4)]
        reduced[alpha] <- c(m_inv %*% a)
        by_hand <- FitCTVAR(
          object = list(coef = reduced, vcov = vcov_est),
          beta = fixture$beta,
          psi = fixture$psi,
          intervals = intervals,
          alpha = alpha
        )
        testthat::expect_equal(
          object = out$est[by_hand$key$name],
          expected = by_hand$est,
          tolerance = tol
        )
        # an all-zero beta_0 is the reduced-form model
        zero <- FitCTVAR(
          object = fit,
          beta = fixture$beta,
          psi = fixture$psi,
          beta_0 = matrix(data = NA, nrow = 2, ncol = 2)
        )
        base <- FitCTVAR(
          object = fit,
          beta = fixture$beta,
          psi = fixture$psi
        )
        testthat::expect_equal(
          object = zero$vcov[base$key$name, base$key$name],
          expected = base$vcov,
          tolerance = 1e-8
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "structural form equals CTVAR2SVAR"),
      code = {
        reduced <- SVAR2VAR(
          alpha_star = a,
          beta_0_star = b0,
          beta_star = list(b1),
          psi_star_l = t(x = chol(x = psi_star))
        )
        ct <- VAR2CTVAR(
          alpha = reduced$alpha,
          beta = reduced$beta,
          psi_l = reduced$psi_l,
          delta_t = 1
        )
        svar <- CTVAR2SVAR(
          iota = ct$iota,
          phi = ct$phi,
          sigma_l = ct$sigma_l,
          delta_t = 0.5
        )
        Pick <- function(quantity) {
          unname(
            obj = out$est[
              out$key$quantity == quantity & out$key$interval %in% 0.5
            ]
          )
        }
        testthat::expect_equal(
          object = Pick(quantity = "beta_0_star"),
          expected = c(svar$beta_0_star),
          tolerance = tol
        )
        testthat::expect_equal(
          object = Pick(quantity = "beta_star"),
          expected = c(svar$beta_star[[1]]),
          tolerance = tol
        )
        testthat::expect_equal(
          object = Pick(quantity = "psi_star"),
          expected = tcrossprod(x = svar$psi_star_l)[c(1, 2, 4)],
          tolerance = tol
        )
        testthat::expect_equal(
          object = unique(
            x = out$key$route[out$key$quantity == "beta_0_star"]
          ),
          expected = "approximate"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "singular I - beta_0 and errors"),
      code = {
        bad <- suppressWarnings(
          expr = FitCTVAR(
            object = list(
              coef = c(b = 0.5, p = 1, b0 = 1),
              vcov = diag(x = 1e-6, nrow = 3)
            ),
            beta = matrix(data = "b"),
            psi = matrix(data = "p"),
            method = "boot",
            boot = cbind(b = c(0.5, 0.5), p = c(1, 1), b0 = c(1, 0.2)),
            beta_0 = matrix(data = "b0")
          )
        )
        testthat::expect_equal(
          object = bad$failures$count[bad$failures$stage == "singular"],
          expected = c(1, 1)
        )
        testthat::expect_error(
          object = FitCTVAR(
            object = fit,
            beta = fixture$beta,
            psi = fixture$psi,
            beta_0 = "beta_0_2_1"
          ),
          regexp = "beta_0"
        )
        testthat::expect_error(
          object = FitCTVAR(
            object = fit,
            beta = fixture$beta,
            psi = fixture$psi,
            beta_0 = matrix(data = "beta_0_2_1")
          ),
          regexp = "beta_0"
        )
      }
    )
  },
  text = "test-approxCTVAR-fit-ctvar-beta-0",
  tol = 1e-10
)
