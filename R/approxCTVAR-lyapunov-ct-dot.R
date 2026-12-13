#' Stationary Covariance Matrix of a Continuous-Time Model
#'
#' Solves the continuous Lyapunov equation
#' \eqn{
#'   \boldsymbol{\Phi} \boldsymbol{P}
#'   + \boldsymbol{P} \boldsymbol{\Phi}^{\prime}
#'   + \boldsymbol{\Sigma} = \boldsymbol{0}
#' }
#' for \eqn{\boldsymbol{P}}.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param drift Numeric \eqn{q \times q} stable drift matrix.
#' @param diffusion Numeric \eqn{q \times q} diffusion matrix.
#'
#' @return Numeric \eqn{q \times q} symmetric matrix.
#'
#' @examples
#' approxCTVAR:::.LyapunovCT(
#'   drift = matrix(data = -0.5),
#'   diffusion = matrix(data = 1)
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.LyapunovCT <- function(drift,
                        diffusion) {
  q <- nrow(x = drift)
  identity <- diag(x = q)
  vec_p <- solve(
    a = kronecker(X = identity, Y = drift) +
      kronecker(X = drift, Y = identity),
    b = -c(diffusion)
  )
  out <- matrix(data = vec_p, nrow = q)
  0.5 * (out + t(x = out))
}
