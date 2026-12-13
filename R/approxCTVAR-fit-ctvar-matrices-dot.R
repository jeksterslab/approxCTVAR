#' Build the Transition and Innovation Covariance Matrices
#'
#' Fills \eqn{\boldsymbol{\beta}} and the symmetric
#' \eqn{\boldsymbol{\Psi}} from a named vector of parameters.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param theta Named numeric vector of parameters.
#' @inheritParams FitCTVAR
#'
#' @return A list with the numeric matrices `beta` and `psi`.
#'
#' @examples
#' approxCTVAR:::.FitCTVARMatrices(
#'   theta = c(b = 0.5, p = 1),
#'   beta = matrix(data = "b"),
#'   psi = matrix(data = "p")
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARMatrices <- function(theta,
                              beta,
                              psi) {
  q <- nrow(x = beta)
  Fill <- function(names) {
    out <- matrix(data = 0, nrow = q, ncol = q)
    free <- !is.na(x = names)
    out[free] <- theta[names[free]]
    out
  }
  psi[upper.tri(x = psi)] <- NA_character_
  psi_num <- Fill(names = psi)
  psi_num[upper.tri(x = psi_num)] <- t(x = psi_num)[upper.tri(x = psi_num)]
  list(
    beta = Fill(names = beta),
    psi = psi_num
  )
}
