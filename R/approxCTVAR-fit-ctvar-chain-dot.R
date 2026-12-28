#' Chain Rule for One Route
#'
#' Differentiates the quantities of one route
#' in the direction of each parameter.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param route Character string. `"exact"` or `"approximate"`.
#' @param point List with the reduced-form `beta`, `psi`, and `alpha`.
#' @param steps List with one element per parameter:
#'   the derivatives of `beta`, `psi`, and `alpha`.
#' @param intercept Logical. Include the intercept quantities.
#' @param structural Logical. Include the structural form.
#' @param stable Logical. If `FALSE`, the derivatives of the stationary
#'   covariance matrix and the mean are `NA`.
#' @inheritParams FitCTVAR
#'
#' @return Numeric matrix with one row per quantity of the route,
#'   in the order of [.FitCTVARKey()], and one column per parameter.
#'
#' @examples
#' unit <- matrix(data = 1)
#' zero <- matrix(data = 0)
#' approxCTVAR:::.FitCTVARChain(
#'   route = "exact",
#'   point = list(beta = matrix(data = 0.5), psi = unit, alpha = 0),
#'   steps = list(
#'     list(beta = unit, psi = zero, alpha = 0),
#'     list(beta = zero, psi = unit, alpha = 0)
#'   ),
#'   delta_t = 1,
#'   intervals = 1,
#'   intercept = FALSE,
#'   structural = FALSE,
#'   stable = TRUE
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARChain <- function(route,
                           point,
                           steps,
                           delta_t,
                           intervals,
                           intercept,
                           structural,
                           stable) {
  q <- nrow(x = point$beta)
  identity <- diag(x = q)
  zero <- matrix(data = 0, nrow = q, ncol = q)
  none <- rep(x = 0, times = q)
  lower <- lower.tri(x = zero, diag = TRUE)
  beta_inv <- solve(a = point$beta)
  Unit <- function(i) {
    out <- zero
    out[i] <- 1
    out
  }
  if (route == "exact") {
    phi <- simStateSpace::LogMat(x = point$beta) / delta_t
  } else {
    phi <- (identity - beta_inv) / delta_t
  }
  # interval covariance as a linear map of the diffusion
  cov_map <- vapply(
    X = which(x = lower),
    FUN = function(i) {
      basis <- Unit(i = i)
      c(
        simStateSpace::LinSDECovDeltaT(
          phi = phi,
          sigma = pmax(basis, t(x = basis)),
          delta_t = delta_t
        )
      )
    },
    FUN.VALUE = numeric(length = q * q)
  )
  cov_map <- qr(x = matrix(data = cov_map, nrow = q * q))
  Diffusion <- function(x) {
    out <- zero
    out[lower] <- qr.coef(qr = cov_map, y = c(x))
    out[upper.tri(x = out)] <- t(x = out)[upper.tri(x = out)]
    out
  }
  sigma <- Diffusion(x = point$psi)
  if (route == "exact") {
    # transition matrix as a function of the drift
    exp_map <- vapply(
      X = seq_len(length.out = q * q),
      FUN = function(i) {
        c(
          .FitCTVARTangent(
            phi = phi,
            iota = none,
            sigma = zero,
            d_phi = Unit(i = i),
            d_iota = none,
            d_sigma = zero,
            h = delta_t
          )$beta
        )
      },
      FUN.VALUE = numeric(length = q * q)
    )
    exp_map <- matrix(data = exp_map, nrow = q * q)
    # intercept at delta_t as a linear map of iota
    int_map <- vapply(
      X = seq_len(length.out = q),
      FUN = function(i) {
        c(
          simStateSpace::LinSDE2SSM(
            iota = identity[, i],
            phi = phi,
            sigma_l = zero,
            delta_t = delta_t
          )$alpha
        )
      },
      FUN.VALUE = numeric(length = q)
    )
    int_map <- matrix(data = int_map, nrow = q)
    iota <- solve(a = int_map, b = point$alpha)
  } else {
    iota <- c(beta_inv %*% point$alpha) / delta_t
  }
  if (stable) {
    stationary <- .LyapunovCT(drift = phi, diffusion = sigma)
    center <- -solve(a = phi, b = iota)
  }
  if (structural) {
    psi_h <- lapply(
      X = intervals,
      FUN = function(h) {
        simStateSpace::LinSDECovDeltaT(
          phi = phi,
          sigma = sigma,
          delta_t = h
        )
      }
    )
  }
  One <- function(d) {
    if (route == "exact") {
      d_phi <- matrix(data = solve(a = exp_map, b = c(d$beta)), nrow = q)
    } else {
      d_phi <- beta_inv %*% d$beta %*% beta_inv / delta_t
    }
    # the part of the change at delta_t that comes from the drift
    part <- .FitCTVARTangent(
      phi = phi,
      iota = iota,
      sigma = sigma,
      d_phi = d_phi,
      d_iota = none,
      d_sigma = zero,
      h = delta_t
    )
    d_sigma <- Diffusion(x = d$psi - part$psi)
    if (route == "exact") {
      d_iota <- solve(a = int_map, b = d$alpha - part$alpha)
    } else {
      d_iota <- c(beta_inv %*% d$alpha) / delta_t - c(d_phi %*% point$alpha)
    }
    At <- function(i) {
      h <- intervals[i]
      out <- .FitCTVARTangent(
        phi = phi,
        iota = iota,
        sigma = sigma,
        d_phi = d_phi,
        d_iota = d_iota,
        d_sigma = d_sigma,
        h = h
      )
      form <- NULL
      if (route == "approximate") {
        b_h <- solve(a = identity - h * phi)
        out$beta <- h * b_h %*% d_phi %*% b_h
        out$alpha <- h * c(out$beta %*% iota + b_h %*% d_iota)
      }
      if (structural) {
        m <- identity / h - phi
        turn <- -d_phi %*% psi_h[[i]] %*% t(x = m)
        form <- c(
          c(d_phi),
          c(zero),
          (m %*% out$psi %*% t(x = m) + turn + t(x = turn))[lower]
        )
      }
      c(
        c(out$beta),
        out$psi[lower],
        if (intercept) {
          out$alpha
        },
        form
      )
    }
    if (stable) {
      turn <- d_phi %*% stationary
      d_stationary <- .LyapunovCT(
        drift = phi,
        diffusion = d_sigma + turn + t(x = turn)
      )[lower]
      d_center <- -solve(a = phi, b = d_iota + c(d_phi %*% center))
    } else {
      d_stationary <- rep(x = NA_real_, times = sum(lower))
      d_center <- rep(x = NA_real_, times = q)
    }
    c(
      c(d_phi),
      d_sigma[lower],
      if (intercept) {
        d_iota
      },
      unlist(
        x = lapply(
          X = seq_along(along.with = intervals),
          FUN = At
        )
      ),
      d_stationary,
      if (intercept) {
        d_center
      }
    )
  }
  do.call(
    what = cbind,
    args = lapply(
      X = steps,
      FUN = One
    )
  )
}
