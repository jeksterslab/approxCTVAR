#' Build the Numeric Parameter Matrices
#'
#' Fills \eqn{\boldsymbol{\beta}}, the symmetric
#' \eqn{\boldsymbol{\Psi}}, \eqn{\boldsymbol{\alpha}},
#' and \eqn{\boldsymbol{\beta}_{0}^{\ast}} from a named vector of parameters.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param theta Named numeric vector of parameters.
#' @inheritParams FitCTVAR
#'
#' @return A list with `beta` (list of numeric matrices, one per lag),
#'   the numeric matrix `psi`,
#'   the numeric vector `alpha` (`NULL` without an intercept),
#'   and the numeric matrix `beta_0` (`NULL` for a reduced-form model).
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
                              psi,
                              alpha = NULL,
                              beta_0 = NULL) {
  Fill <- function(names) {
    out <- array(data = 0, dim = dim(x = names))
    free <- !is.na(x = names)
    out[free] <- theta[names[free]]
    out
  }
  if (!is.list(x = beta)) {
    beta <- list(beta)
  }
  psi[upper.tri(x = psi)] <- NA_character_
  psi_num <- Fill(names = psi)
  psi_num[upper.tri(x = psi_num)] <- t(x = psi_num)[upper.tri(x = psi_num)]
  list(
    beta = lapply(
      X = beta,
      FUN = Fill
    ),
    psi = psi_num,
    alpha = if (!is.null(x = alpha)) {
      c(Fill(names = as.matrix(x = alpha)))
    },
    beta_0 = if (!is.null(x = beta_0)) {
      Fill(names = beta_0)
    }
  )
}
