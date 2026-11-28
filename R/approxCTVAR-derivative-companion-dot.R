#' Construct a Derivative Companion Matrix
#'
#' Constructs the drift matrix for the first-order derivative-state system.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param phi List of square CTVAR drift matrices in increasing derivative
#'   order.
#'
#' @return Numeric companion drift matrix.
#'
#' @examples
#' approxCTVAR:::.DerivativeCompanion(
#'   phi = list(matrix(data = -1, nrow = 1))
#' )
#'
#' @noRd
.DerivativeCompanion <- function(phi) {
  q <- nrow(x = phi[[1]])
  p <- length(x = phi)
  n <- p * q
  a <- matrix(data = 0, nrow = n, ncol = n)
  last <- (n - q) + seq_len(length.out = q)
  for (j in seq_len(length.out = p)) {
    block <- (j - 1) * q + seq_len(length.out = q)
    a[last, block] <- phi[[j]]
    if (j < p) {
      a[block, block + q] <- diag(x = q)
    }
  }
  a
}
