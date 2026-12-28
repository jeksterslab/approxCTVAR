#' Directional Derivative of an Interval Transformation
#'
#' Differentiates the exact transition matrix, intercept,
#' and interval covariance at the interval \eqn{h}
#' in the direction of a change in the drift, the intercept,
#' and the diffusion.
#'
#' @details
#' The process and its derivative follow one linear system
#' with the block lower triangular drift
#' \eqn{
#'   \left(
#'   \begin{array}{cc}
#'   \boldsymbol{\Phi} & \boldsymbol{0} \\
#'   \dot{\boldsymbol{\Phi}} & \boldsymbol{\Phi}
#'   \end{array}
#'   \right)
#' }.
#' The lower left block of its exponential is the Frechet derivative
#' of the matrix exponential
#' (Mathias, 1996; Najfeld & Havel, 1995),
#' and the derivative of the interval covariance is the sum
#' of its off-diagonal block and the transpose.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param phi Numeric matrix. Drift.
#' @param iota Numeric vector. Intercept.
#' @param sigma Numeric matrix. Diffusion.
#' @param d_phi Numeric matrix. Change in the drift.
#' @param d_iota Numeric vector. Change in the intercept.
#' @param d_sigma Numeric matrix. Change in the diffusion (symmetric).
#' @param h Positive numeric scalar. Interval.
#'
#' @return A list with the derivatives `beta`, `alpha`, and `psi`.
#'
#' @references
#'   Mathias, R. (1996).
#'   A chain rule for matrix functions and applications.
#'   _SIAM Journal on Matrix Analysis and Applications_, _17_(3), 610--620.
#'   \doi{10.1137/S0895479895283409}
#'
#'   Najfeld, I., & Havel, T. F. (1995).
#'   Derivatives of the matrix exponential and their computation.
#'   _Advances in Applied Mathematics_, _16_(3), 321--375.
#'   \doi{10.1006/aama.1995.1017}
#'
#' @examples
#' approxCTVAR:::.FitCTVARTangent(
#'   phi = matrix(data = -0.5),
#'   iota = 1,
#'   sigma = matrix(data = 1),
#'   d_phi = matrix(data = 1),
#'   d_iota = 0,
#'   d_sigma = matrix(data = 0),
#'   h = 1
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARTangent <- function(phi,
                             iota,
                             sigma,
                             d_phi,
                             d_iota,
                             d_sigma,
                             h) {
  q <- nrow(x = phi)
  first <- seq_len(length.out = q)
  second <- q + first
  zero <- matrix(data = 0, nrow = q, ncol = q)
  drift <- rbind(
    cbind(phi, zero),
    cbind(d_phi, phi)
  )
  moments <- simStateSpace::LinSDE2SSM(
    iota = c(iota, d_iota),
    phi = drift,
    sigma_l = matrix(data = 0, nrow = 2 * q, ncol = 2 * q),
    delta_t = h
  )
  cross <- simStateSpace::LinSDECovDeltaT(
    phi = drift,
    sigma = rbind(
      cbind(sigma, d_sigma / 2),
      cbind(d_sigma / 2, zero)
    ),
    delta_t = h
  )[first, second, drop = FALSE]
  list(
    beta = moments$beta[second, first, drop = FALSE],
    alpha = c(moments$alpha)[second],
    psi = cross + t(x = cross)
  )
}
