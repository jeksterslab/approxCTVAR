#' Transform the Discrete-Time Parameters by One Route
#'
#' Converts \eqn{\boldsymbol{\beta}} and \eqn{\boldsymbol{\Psi}}
#' at the interval \eqn{\Delta t} to the drift and the diffusion,
#' then computes \eqn{\boldsymbol{\beta}(h)},
#' \eqn{\boldsymbol{\Psi}(h)}, and the stationary covariance matrix,
#' and, with an intercept, \eqn{\boldsymbol{\iota}},
#' \eqn{\boldsymbol{\alpha}(h)}, and the mean,
#' by the exact route ([simStateSpace::SSM2LinSDE()],
#' [simStateSpace::LinSDE2SSM()]) or the approximate route
#' ([VAR2CTVAR()], [CTVAR2VAR()]).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param route Character string. `"exact"` or `"approximate"`.
#' @param alpha Numeric vector of length \eqn{q}. Intercept,
#'   or `NULL` for a model without intercept quantities.
#' @param beta List of numeric \eqn{q \times q} matrices,
#'   one per lag (one for the exact route).
#' @param psi_l Numeric \eqn{q \times q} lower triangular factor
#'   of the innovation covariance matrix.
#' @param structural Logical.
#'   If `TRUE`, the approximate route also returns
#'   the structural form at each interval.
#' @inheritParams FitCTVAR
#'
#' @return A list with the elements
#'   `values` (numeric vector in the order of [.FitCTVARKey()] for one
#'   route, or `NULL` when the conversion fails),
#'   `stage` (`NA` when admissible), `message`,
#'   `eigen_drift`, `stable`, and `eigen_diffusion`.
#'
#' @examples
#' approxCTVAR:::.FitCTVARRoute(
#'   route = "exact",
#'   alpha = NULL,
#'   beta = list(matrix(data = 0.5)),
#'   psi_l = matrix(data = 1),
#'   delta_t = 1,
#'   intervals = 1
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARRoute <- function(route,
                           alpha,
                           beta,
                           psi_l,
                           structural = FALSE,
                           delta_t,
                           intervals) {
  q <- nrow(x = psi_l)
  intercept <- !is.null(x = alpha)
  if (!intercept) {
    alpha <- rep(x = 0, times = q)
  }
  lower <- lower.tri(
    x = matrix(data = 0, nrow = q, ncol = q),
    diag = TRUE
  )
  ct <- tryCatch(
    expr = {
      if (route == "exact") {
        out <- simStateSpace::SSM2LinSDE(
          alpha = alpha,
          beta = beta[[1]],
          psi_l = psi_l,
          delta_t = delta_t
        )
        list(
          iota = c(out$iota),
          phi = list(out$phi),
          sigma_l = out$sigma_l
        )
      } else {
        out <- VAR2CTVAR(
          alpha = alpha,
          beta = beta,
          psi_l = psi_l,
          delta_t = delta_t
        )
        list(
          iota = c(out$iota),
          phi = out$phi,
          sigma_l = out$sigma_l
        )
      }
    },
    error = function(e) {
      list(message = conditionMessage(c = e))
    }
  )
  if (!is.null(x = ct$message)) {
    list(
      values = NULL,
      stage = .FitCTVARStage(message = ct$message),
      message = ct$message,
      eigen_drift = NULL,
      stable = NA,
      eigen_diffusion = NULL
    )
  } else {
    diffusion <- tcrossprod(x = ct$sigma_l)
    drift <- .DerivativeCompanion(phi = ct$phi)
    eigen_drift <- eigen(x = drift, only.values = TRUE)$values
    eigen_diffusion <- eigen(
      x = diffusion,
      symmetric = TRUE,
      only.values = TRUE
    )$values
    stable <- max(Re(z = eigen_drift)) < 0
    grid <- NULL
    if (stable) {
      n <- nrow(x = drift)
      noise <- (n - q) + seq_len(length.out = q)
      level <- seq_len(length.out = q)
      input <- matrix(data = 0, nrow = n, ncol = n)
      input[noise, noise] <- diffusion
      stationary <- .LyapunovCT(
        drift = drift,
        diffusion = input
      )[level, level, drop = FALSE]
      center <- -solve(a = ct$phi[[1]], b = ct$iota)
      if (n == q && !structural) {
        # all intervals from one eigendecomposition
        grid <- .FitCTVARGrid(
          route = route,
          phi = drift,
          stationary = stationary,
          center = if (intercept) {
            center
          },
          intervals = intervals
        )
      }
    }
    transitions <- tryCatch(
      expr = if (!is.null(x = grid)) {
        list(grid)
      } else {
        lapply(
          X = intervals,
          FUN = function(h) {
            form <- NULL
            if (route == "exact") {
              out <- simStateSpace::LinSDE2SSM(
                iota = ct$iota,
                phi = ct$phi[[1]],
                sigma_l = ct$sigma_l,
                delta_t = h
              )
            } else {
              svar <- .CTVAR2SVAR(
                iota = ct$iota,
                phi = ct$phi,
                sigma_l = ct$sigma_l,
                delta_t = h
              )
              out <- .SVAR2VAR(
                alpha_star = svar$alpha_star,
                beta_0_star = svar$beta_0_star,
                beta_star = svar$beta_star,
                psi_star_l = svar$psi_star_l
              )
              if (structural) {
                form <- c(
                  c(svar$beta_0_star),
                  unlist(x = svar$beta_star),
                  tcrossprod(x = svar$psi_star_l)[lower]
                )
              }
            }
            psi_h <- tcrossprod(x = out$psi_l)
            c(
              unlist(x = out$beta),
              psi_h[lower],
              if (intercept) {
                c(out$alpha)
              },
              form
            )
          }
        )
      },
      error = function(e) {
        conditionMessage(c = e)
      }
    )
    if (is.character(x = transitions)) {
      list(
        values = NULL,
        stage = .FitCTVARStage(message = transitions),
        message = transitions,
        eigen_drift = eigen_drift,
        stable = stable,
        eigen_diffusion = eigen_diffusion
      )
    } else {
      if (stable) {
        stationary <- stationary[lower]
        stage <- NA_character_
        message <- NA_character_
      } else {
        stationary <- rep(x = NA_real_, times = sum(lower))
        center <- rep(x = NA_real_, times = q)
        stage <- "stability"
        message <- "The drift matrix is not stable."
      }
      list(
        values = c(
          unlist(x = ct$phi),
          diffusion[lower],
          if (intercept) {
            ct$iota
          },
          unlist(x = transitions),
          stationary,
          if (intercept) {
            center
          }
        ),
        stage = stage,
        message = message,
        eigen_drift = eigen_drift,
        stable = stable,
        eigen_diffusion = eigen_diffusion
      )
    }
  }
}
