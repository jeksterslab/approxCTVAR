#' Compute a Lower Cholesky Factor for a Positive Semidefinite Matrix
#'
#' Computes a lower triangular factor of a positive semidefinite matrix.
#' The function first uses [chol()] and otherwise applies an elementwise
#' factorization that permits zero pivots.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param x Numeric square positive semidefinite matrix.
#' @param name Character scalar used to identify `x` in error messages.
#'
#' @return Numeric lower triangular factor `L` whose product
#'   `L %*% t(x = L)` equals `x`.
#'
#' @examples
#' approxCTVAR:::.LowerCholPSD(
#'   x = matrix(data = c(1, 1, 1, 1), nrow = 2),
#'   name = "x"
#' )
#'
#' @noRd
.LowerCholPSD <- function(x,
                          name) {
  sym <- 0.5 * (x + t(x = x))
  if (!all(x = is.finite(x = sym))) {
    stop(name, " must be finite.")
  }
  n <- nrow(x = sym)
  out <- tryCatch(
    expr = t(x = chol(x = sym)),
    error = function(e) {
      NULL
    }
  )
  if (is.null(x = out)) {
    out <- matrix(data = 0, nrow = n, ncol = n)
    scale <- max(x = rowSums(x = abs(x = sym)))
    if (scale != 0) {
      tol <- 100 * .Machine$double.eps * n * scale
      values <- eigen(
        x = sym,
        symmetric = TRUE,
        only.values = TRUE
      )$values
      if (min(x = values) < -tol) {
        stop(name, " is not positive semidefinite.")
      }
      for (j in seq_len(length.out = n)) {
        pivot <- sym[j, j] - sum(x = out[j, seq_len(length.out = j - 1)]^2)
        if (pivot < -tol) {
          stop(name, " is not positive semidefinite.")
        }
        if (pivot > 0) {
          out[j, j] <- sqrt(x = pivot)
        }
        for (i in seq_len(length.out = n)[seq_len(length.out = n) > j]) {
          residual <- sym[i, j] -
            sum(
              x = out[i, seq_len(length.out = j - 1)] *
                out[j, seq_len(length.out = j - 1)]
            )
          if (out[j, j] > 0) {
            out[i, j] <- residual / out[j, j]
          } else if (abs(x = residual) > tol) {
            stop(name, " factorization failed.")
          }
        }
      }
      if (
        max(x = rowSums(x = abs(x = out %*% t(x = out) - sym))) > 10 * tol
      ) {
        stop(name, " factorization residual is too large.")
      }
    }
  }
  out
}
