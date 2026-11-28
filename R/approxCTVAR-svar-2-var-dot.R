#' Convert SVAR Parameters to VAR Parameters Internally
#'
#' Premultiplies the structural representation by the inverse of its
#' contemporaneous coefficient matrix.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param alpha_star Numeric SVAR intercept vector.
#' @param beta_0_star Numeric SVAR contemporaneous coefficient matrix.
#' @param beta_star List of SVAR lag matrices.
#' @param psi_star_l Numeric lower triangular SVAR innovation factor.
#'
#' @return List containing the VAR intercept, lag matrices, and innovation
#'   covariance factor.
#'
#' @examples
#' approxCTVAR:::.SVAR2VAR(
#'   alpha_star = 0,
#'   beta_0_star = matrix(data = 0, nrow = 1),
#'   beta_star = list(matrix(data = exp(x = -1), nrow = 1)),
#'   psi_star_l = matrix(data = sqrt(x = 1 - exp(x = -2)), nrow = 1)
#' )
#'
#' @noRd
.SVAR2VAR <- function(alpha_star,
                      beta_0_star,
                      beta_star,
                      psi_star_l) {
  q <- nrow(x = beta_star[[1]])
  m_inv <- tryCatch(
    expr = solve(a = diag(x = q) - beta_0_star),
    error = function(e) {
      stop("Solving for the inverse of I - beta_0_star failed.")
    }
  )
  alpha <- rep(x = 0, times = q)
  if (!all(x = alpha_star == 0)) {
    alpha <- c(m_inv %*% alpha_star)
  }
  beta <- lapply(
    X = beta_star,
    FUN = function(x) {
      m_inv %*% x
    }
  )
  if (all(x = psi_star_l == 0)) {
    psi_l <- matrix(data = 0, nrow = q, ncol = q)
  } else {
    psi_star <- tcrossprod(x = psi_star_l)
    psi_star <- 0.5 * (psi_star + t(x = psi_star))
    psi <- m_inv %*% psi_star %*% t(x = m_inv)
    psi <- 0.5 * (psi + t(x = psi))
    psi_l <- .LowerCholPSD(x = psi, name = "psi")
  }
  list(
    alpha = alpha,
    beta = beta,
    psi_l = psi_l
  )
}
