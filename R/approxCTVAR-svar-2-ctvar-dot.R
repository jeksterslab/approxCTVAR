#' Convert SVAR Parameters to CTVAR Parameters Internally
#'
#' Inverts the backward finite-difference recursion and recovers the
#' continuous-time diffusion from reduced-form interval noise.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param alpha_star Numeric SVAR intercept vector.
#' @param beta_0_star Numeric SVAR contemporaneous coefficient matrix.
#' @param beta_star List of SVAR lag matrices.
#' @param psi_star_l Numeric lower triangular SVAR innovation factor.
#' @param delta_t Positive finite numeric scalar sampling interval.
#'
#' @return List containing the CTVAR intercept, drift matrices, diffusion
#'   factor, and VAR innovation factor.
#'
#' @examples
#' approxCTVAR:::.SVAR2CTVAR(
#'   alpha_star = 0,
#'   beta_0_star = matrix(data = 0, nrow = 1),
#'   beta_star = list(matrix(data = exp(x = -1), nrow = 1)),
#'   psi_star_l = matrix(data = sqrt(x = 1 - exp(x = -2)), nrow = 1),
#'   delta_t = 1
#' )
#'
#' @noRd
.SVAR2CTVAR <- function(alpha_star,
                        beta_0_star,
                        beta_star,
                        psi_star_l,
                        delta_t) {
  p <- length(x = beta_star)
  q <- nrow(x = beta_star[[1]])
  identity <- diag(x = q)
  # phi_m is phi_vec[[m + 1]], m = 0, ..., p
  phi_vec <- vector(mode = "list", length = p + 1)
  phi_vec[[p + 1]] <- -identity
  for (j in rev(x = seq_len(length.out = p - 1))) {
    phi_j <- (-1)^j * beta_star[[j]]
    for (m in seq.int(from = j + 1, to = p)) {
      phi_j <- phi_j - choose(n = m, k = j) * phi_vec[[m + 1]] * delta_t^(-m)
    }
    phi_vec[[j + 1]] <- delta_t^j * phi_j
  }
  phi_0 <- beta_0_star - identity
  for (m in seq_len(length.out = p)) {
    phi_0 <- phi_0 - phi_vec[[m + 1]] * delta_t^(-m)
  }
  phi_vec[[1]] <- phi_0
  phi <- phi_vec[seq_len(length.out = p)]
  psi_l <- .SVAR2VAR(
    alpha_star = alpha_star,
    beta_0_star = beta_0_star,
    beta_star = beta_star,
    psi_star_l = psi_star_l
  )$psi_l
  sigma_l <- .RecoverCTDiffusion(
    phi = phi,
    psi = tcrossprod(x = psi_l),
    h = delta_t
  )
  list(
    iota = alpha_star,
    phi = phi,
    sigma_l = sigma_l,
    psi_l = psi_l
  )
}
