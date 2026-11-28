#' Convert VAR Parameters to CTVAR Parameters Internally
#'
#' Converts reduced-form vector autoregressive parameters to continuous-time
#' vector autoregressive parameters through the structural representation.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param alpha Numeric VAR intercept vector.
#' @param beta List of VAR lag matrices.
#' @param psi_l Numeric lower triangular VAR innovation factor.
#' @param delta_t Positive finite numeric scalar sampling interval.
#'
#' @return List containing the CTVAR intercept, drift matrices, diffusion
#'   factor, and VAR innovation factor.
#'
#' @examples
#' approxCTVAR:::.VAR2CTVAR(
#'   alpha = 0,
#'   beta = list(matrix(data = exp(x = -1), nrow = 1)),
#'   psi_l = matrix(data = sqrt(x = 1 - exp(x = -2)), nrow = 1),
#'   delta_t = 1
#' )
#'
#' @noRd
.VAR2CTVAR <- function(alpha,
                       beta,
                       psi_l,
                       delta_t) {
  svar <- .VAR2SVAR(
    alpha = alpha,
    beta = beta,
    psi_l = psi_l,
    delta_t = delta_t
  )
  .SVAR2CTVAR(
    alpha_star = svar$alpha_star,
    beta_0_star = svar$beta_0_star,
    beta_star = svar$beta_star,
    psi_star_l = svar$psi_star_l,
    delta_t = delta_t
  )
}
