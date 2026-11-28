#' Recover a CTVAR Diffusion Factor
#'
#' Recovers the continuous-time diffusion factor whose level-state interval
#' covariance equals a supplied reduced-form covariance matrix.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param phi List of CTVAR drift matrices in increasing derivative order.
#' @param psi Numeric level-state interval covariance matrix.
#' @param h Positive finite numeric scalar sampling interval.
#'
#' @return Numeric lower triangular CTVAR diffusion factor.
#'
#' @examples
#' approxCTVAR:::.RecoverCTDiffusion(
#'   phi = list(matrix(data = -1, nrow = 1)),
#'   psi = matrix(data = 1 - exp(x = -2), nrow = 1),
#'   h = 1
#' )
#'
#' @noRd
.RecoverCTDiffusion <- function(phi,
                                psi,
                                h) {
  q <- nrow(x = psi)
  a <- .DerivativeCompanion(phi = phi)
  n <- nrow(x = a)
  level <- seq_len(length.out = q)
  noise <- (n - q) + seq_len(length.out = q)
  op <- matrix(data = 0, nrow = q * q, ncol = q * (q + 1) / 2)
  col <- 0
  for (j in seq_len(length.out = q)) {
    for (i in seq_len(length.out = q)[seq_len(length.out = q) >= j]) {
      basis <- matrix(data = 0, nrow = n, ncol = n)
      basis[noise[i], noise[j]] <- 1
      basis[noise[j], noise[i]] <- 1
      accumulated <- simStateSpace::LinSDECovDeltaT(
        phi = a,
        sigma = basis,
        delta_t = h
      )
      col <- col + 1
      op[, col] <- c(accumulated[level, level])
    }
  }
  qr_op <- qr(x = op, tol = 1e-10)
  if (qr_op$rank < ncol(x = op)) {
    stop("CTVAR diffusion is not uniquely recoverable.")
  }
  solution <- qr.coef(qr = qr_op, y = c(psi))
  sigma <- matrix(data = 0, nrow = q, ncol = q)
  sigma[lower.tri(x = sigma, diag = TRUE)] <- solution
  sigma[upper.tri(x = sigma)] <- t(x = sigma)[upper.tri(x = sigma)]
  .LowerCholPSD(x = sigma, name = "sigma")
}
