#' Convert VAR Parameters to SVAR Parameters Internally
#'
#' Applies the Chow et al. (2023) normalization to a reduced-form VAR.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param alpha Numeric VAR intercept vector.
#' @param beta List of VAR lag matrices.
#' @param psi_l Numeric lower triangular VAR innovation factor.
#' @param delta_t Positive finite numeric scalar sampling interval.
#'
#' @return List containing the SVAR intercept, contemporaneous and lag
#'   matrices, and innovation covariance factor.
#'
#' @examples
#' approxCTVAR:::.VAR2SVAR(
#'   alpha = 0,
#'   beta = list(matrix(data = exp(x = -1), nrow = 1)),
#'   psi_l = matrix(data = sqrt(x = 1 - exp(x = -2)), nrow = 1),
#'   delta_t = 1
#' )
#'
#' @noRd
.VAR2SVAR <- function(alpha,
                      beta,
                      psi_l,
                      delta_t) {
  lag_order <- length(x = beta)
  q <- nrow(x = beta[[1]])
  beta_p_inv <- tryCatch(
    expr = solve(a = beta[[lag_order]]),
    error = function(e) {
      stop("Solving for the inverse of the final VAR lag failed.")
    }
  )
  sign <- if ((lag_order + 1) %% 2 == 0) {
    1
  } else {
    -1
  }
  m <- sign * delta_t^(-lag_order) * beta_p_inv
  alpha_star <- rep(x = 0, times = q)
  if (!all(x = alpha == 0)) {
    alpha_star <- c(m %*% alpha)
  }
  beta_star <- lapply(
    X = beta,
    FUN = function(x) {
      m %*% x
    }
  )
  if (all(x = psi_l == 0)) {
    psi_star_l <- matrix(data = 0, nrow = q, ncol = q)
  } else {
    psi <- tcrossprod(x = psi_l)
    psi <- 0.5 * (psi + t(x = psi))
    psi_star <- m %*% psi %*% t(x = m)
    psi_star <- 0.5 * (psi_star + t(x = psi_star))
    psi_star_l <- .LowerCholPSD(x = psi_star, name = "psi_star")
  }
  list(
    alpha_star = alpha_star,
    beta_0_star = diag(x = q) - m,
    beta_star = beta_star,
    psi_star_l = psi_star_l
  )
}
