#' Convert CTVAR Parameters to VAR Parameters Internally
#'
#' Converts continuous-time vector autoregressive parameters to reduced-form
#' vector autoregressive parameters through the structural representation.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param iota Numeric CTVAR intercept vector.
#' @param phi List of CTVAR drift matrices in increasing derivative order.
#' @param sigma_l Numeric lower triangular diffusion factor.
#' @param delta_t Positive finite numeric scalar sampling interval.
#'
#' @return List containing the VAR intercept, lag matrices, and innovation
#'   covariance factor.
#'
#' @examples
#' approxCTVAR:::.CTVAR2VAR(
#'   iota = 0,
#'   phi = list(matrix(data = -1, nrow = 1)),
#'   sigma_l = matrix(data = 1, nrow = 1),
#'   delta_t = 1
#' )
#'
#' @noRd
.CTVAR2VAR <- function(iota,
                       phi,
                       sigma_l,
                       delta_t) {
  svar <- .CTVAR2SVAR(
    iota = iota,
    phi = phi,
    sigma_l = sigma_l,
    delta_t = delta_t
  )
  .SVAR2VAR(
    alpha_star = svar$alpha_star,
    beta_0_star = svar$beta_0_star,
    beta_star = svar$beta_star,
    psi_star_l = svar$psi_star_l
  )
}
