#' Draws from a Multivariate Normal Distribution
#'
#' Draws from a multivariate normal distribution
#' with a positive semidefinite covariance matrix,
#' using its eigendecomposition.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param n Positive integer. Number of draws.
#' @param mu Named numeric vector. Mean vector.
#' @param sigma Numeric matrix. Covariance matrix.
#'
#' @return Numeric matrix with `n` rows and the columns named as `mu`.
#'
#' @examples
#' approxCTVAR:::.MVNDraws(
#'   n = 5,
#'   mu = c(a = 0, b = 0),
#'   sigma = diag(x = 2)
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.MVNDraws <- function(n,
                      mu,
                      sigma) {
  k <- length(x = mu)
  eig <- eigen(x = sigma, symmetric = TRUE)
  root <- eig$vectors %*% diag(
    x = sqrt(x = pmax(eig$values, 0)),
    nrow = k
  )
  z <- matrix(
    data = stats::rnorm(n = n * k),
    nrow = n,
    ncol = k
  )
  out <- z %*% t(x = root) + matrix(
    data = mu,
    nrow = n,
    ncol = k,
    byrow = TRUE
  )
  colnames(x = out) <- names(x = mu)
  out
}
