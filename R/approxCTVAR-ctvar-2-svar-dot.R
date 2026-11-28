#' Convert CTVAR Parameters to SVAR Parameters Internally
#'
#' Uses the backward finite-difference approximation of Chow et al. (2023)
#' to transform continuous-time vector autoregressive parameters.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param iota Numeric CTVAR intercept vector.
#' @param phi List of CTVAR drift matrices in increasing derivative order.
#' @param sigma_l Numeric lower triangular diffusion factor.
#' @param delta_t Positive finite numeric scalar sampling interval.
#'
#' @return List containing the SVAR intercept, contemporaneous and lag
#'   matrices, and innovation covariance factor.
#'
#' @examples
#' approxCTVAR:::.CTVAR2SVAR(
#'   iota = 0,
#'   phi = list(matrix(data = -1, nrow = 1)),
#'   sigma_l = matrix(data = 1, nrow = 1),
#'   delta_t = 1
#' )
#'
#' @noRd
.CTVAR2SVAR <- function(iota,
                        phi,
                        sigma_l,
                        delta_t) {
  p <- length(x = phi)
  q <- nrow(x = phi[[1]])
  identity <- diag(x = q)
  # phi_m is phi_vec[[m + 1]], m = 0, ..., p
  phi_vec <- c(phi, list(-identity))
  beta_0_star <- identity
  for (m in seq.int(from = 0, to = p)) {
    beta_0_star <- beta_0_star + phi_vec[[m + 1]] * delta_t^(-m)
  }
  beta_star <- lapply(
    X = seq_len(length.out = p),
    FUN = function(j) {
      out <- matrix(data = 0, nrow = q, ncol = q)
      for (m in j:p) {
        out <- out + choose(n = m, k = j) * phi_vec[[m + 1]] * delta_t^(-m)
      }
      (-1)^j * out
    }
  )
  if (all(x = sigma_l == 0)) {
    psi_star_l <- matrix(data = 0, nrow = q, ncol = q)
  } else {
    sigma <- tcrossprod(x = sigma_l)
    sigma <- 0.5 * (sigma + t(x = sigma))
    a_comp <- .DerivativeCompanion(phi = phi)
    n <- nrow(x = a_comp)
    noise <- (n - q) + seq_len(length.out = q)
    q_comp <- matrix(data = 0, nrow = n, ncol = n)
    q_comp[noise, noise] <- sigma
    psi_comp <- simStateSpace::LinSDECovDeltaT(
      phi = a_comp,
      sigma = q_comp,
      delta_t = delta_t
    )
    level <- seq_len(length.out = q)
    psi_delta <- psi_comp[level, level, drop = FALSE]
    psi_delta <- 0.5 * (psi_delta + t(x = psi_delta))
    m_svar <- identity - beta_0_star
    psi_star <- m_svar %*% psi_delta %*% t(x = m_svar)
    psi_star <- 0.5 * (psi_star + t(x = psi_star))
    psi_star_l <- .LowerCholPSD(x = psi_star, name = "psi_star")
  }
  list(
    alpha_star = iota,
    beta_0_star = beta_0_star,
    beta_star = beta_star,
    psi_star_l = psi_star_l
  )
}
