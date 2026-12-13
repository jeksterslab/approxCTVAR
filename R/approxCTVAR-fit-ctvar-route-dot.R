#' Transform the Discrete-Time Parameters by One Route
#'
#' Converts \eqn{\boldsymbol{\beta}} and \eqn{\boldsymbol{\Psi}}
#' at the interval \eqn{\Delta t} to the drift and the diffusion,
#' then computes \eqn{\boldsymbol{\beta}(h)},
#' \eqn{\boldsymbol{\Psi}(h)}, and the stationary covariance matrix,
#' by the exact route ([simStateSpace::SSM2LinSDE()],
#' [simStateSpace::LinSDE2SSM()]) or the approximate route
#' ([VAR2CTVAR()], [CTVAR2VAR()]).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param route Character string. `"exact"` or `"approximate"`.
#' @param beta Numeric \eqn{q \times q} transition matrix.
#' @param psi_l Numeric \eqn{q \times q} lower triangular factor
#'   of the innovation covariance matrix.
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
#'   beta = matrix(data = 0.5),
#'   psi_l = matrix(data = 1),
#'   delta_t = 1,
#'   intervals = 1
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARRoute <- function(route,
                           beta,
                           psi_l,
                           delta_t,
                           intervals) {
  q <- nrow(x = beta)
  alpha <- rep(x = 0, times = q)
  lower <- lower.tri(
    x = matrix(data = 0, nrow = q, ncol = q),
    diag = TRUE
  )
  ct <- tryCatch(
    expr = {
      if (route == "exact") {
        out <- simStateSpace::SSM2LinSDE(
          alpha = alpha,
          beta = beta,
          psi_l = psi_l,
          delta_t = delta_t
        )
        list(
          drift = out$phi,
          sigma_l = out$sigma_l,
          phi = out$phi
        )
      } else {
        out <- VAR2CTVAR(
          alpha = alpha,
          beta = list(beta),
          psi_l = psi_l,
          delta_t = delta_t
        )
        list(
          drift = out$phi[[1]],
          sigma_l = out$sigma_l,
          phi = out$phi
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
    eigen_drift <- eigen(x = ct$drift, only.values = TRUE)$values
    eigen_diffusion <- eigen(
      x = diffusion,
      symmetric = TRUE,
      only.values = TRUE
    )$values
    stable <- max(Re(z = eigen_drift)) < 0
    transitions <- tryCatch(
      expr = lapply(
        X = intervals,
        FUN = function(h) {
          if (route == "exact") {
            out <- simStateSpace::LinSDE2SSM(
              iota = alpha,
              phi = ct$phi,
              sigma_l = ct$sigma_l,
              delta_t = h
            )
            b_h <- out$beta
          } else {
            out <- .CTVAR2VAR(
              iota = alpha,
              phi = ct$phi,
              sigma_l = ct$sigma_l,
              delta_t = h
            )
            b_h <- out$beta[[1]]
          }
          psi_h <- tcrossprod(x = out$psi_l)
          c(c(b_h), psi_h[lower])
        }
      ),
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
        stationary <- .LyapunovCT(
          drift = ct$drift,
          diffusion = diffusion
        )[lower]
        stage <- NA_character_
        message <- NA_character_
      } else {
        stationary <- rep(x = NA_real_, times = sum(lower))
        stage <- "stability"
        message <- "The drift matrix is not stable."
      }
      list(
        values = c(
          c(ct$drift),
          diffusion[lower],
          unlist(x = transitions),
          stationary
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
