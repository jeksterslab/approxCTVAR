#' Transform to a Grid of Intervals
#'
#' Computes \eqn{\boldsymbol{\beta}(h)}, \eqn{\boldsymbol{\Psi}(h)},
#' and \eqn{\boldsymbol{\alpha}(h)} of a stable first-order model
#' at all intervals from one eigendecomposition of the drift.
#'
#' @details
#' With \eqn{\boldsymbol{\Phi} =
#' \boldsymbol{V} \boldsymbol{\Lambda} \boldsymbol{V}^{-1}},
#' a function of the drift is
#' \eqn{\boldsymbol{V} f(\boldsymbol{\Lambda}) \boldsymbol{V}^{-1}}
#' (Higham, 2008).
#' The interval covariance follows from the stationary covariance matrix,
#' \eqn{
#'   \boldsymbol{\Psi}(h) = \boldsymbol{P}
#'   - \exp(\boldsymbol{\Phi} h) \boldsymbol{P}
#'   \exp(\boldsymbol{\Phi} h)^{\prime}
#' },
#' and the intercept from the mean,
#' \eqn{
#'   \boldsymbol{\alpha}(h)
#'   = (\boldsymbol{I} - \boldsymbol{\beta}(h)) \boldsymbol{\mu}
#' }.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param route Character string. `"exact"` or `"approximate"`.
#' @param phi Numeric matrix. Drift, with stable eigenvalues.
#' @param stationary Numeric matrix. Stationary covariance matrix.
#' @param center Numeric vector. Mean, or `NULL` without an intercept.
#' @inheritParams FitCTVAR
#'
#' @return Numeric vector in the order of [.FitCTVARKey()],
#'   or `NULL` when the eigenvectors are too close to singular.
#'
#' @references
#'   Higham, N. J. (2008).
#'   _Functions of matrices: Theory and computation_.
#'   Society for Industrial and Applied Mathematics.
#'   \doi{10.1137/1.9780898717778}
#'
#' @examples
#' approxCTVAR:::.FitCTVARGrid(
#'   route = "exact",
#'   phi = matrix(data = -0.5),
#'   stationary = matrix(data = 1),
#'   center = NULL,
#'   intervals = c(1, 2)
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARGrid <- function(route,
                          phi,
                          stationary,
                          center,
                          intervals) {
  q <- nrow(x = phi)
  decomposition <- eigen(x = phi)
  v <- decomposition$vectors
  if (rcond(x = v) < 1e-4) {
    NULL
  } else {
    v_inv <- solve(a = v)
    # columns: v_i (row i of v_inv), one per eigenvalue
    basis <- vapply(
      X = seq_len(length.out = q),
      FUN = function(i) {
        as.complex(x = outer(X = v[, i], Y = v_inv[i, ]))
      },
      FUN.VALUE = complex(length.out = q * q)
    )
    basis <- matrix(data = basis, nrow = q * q)
    rate <- outer(X = decomposition$values, Y = intervals)
    decay <- Re(z = basis %*% exp(x = rate))
    beta <- if (route == "exact") {
      decay
    } else {
      Re(z = basis %*% (1 / (1 - rate)))
    }
    lower <- lower.tri(x = phi, diag = TRUE)
    out <- vapply(
      X = seq_along(along.with = intervals),
      FUN = function(i) {
        b <- matrix(data = beta[, i], nrow = q)
        e <- matrix(data = decay[, i], nrow = q)
        psi <- stationary - e %*% stationary %*% t(x = e)
        c(
          beta[, i],
          psi[lower],
          if (!is.null(x = center)) {
            center - c(b %*% center)
          }
        )
      },
      FUN.VALUE = numeric(
        length = q * q + sum(lower) + length(x = center)
      )
    )
    c(out)
  }
}
