#' Analytic Jacobian of the Transformations
#'
#' Computes the Jacobian of the transformed quantities
#' of a first-order model with respect to the parameters
#' by the chain rule.
#'
#' @details
#' The derivative of the matrix logarithm is found
#' from that of the matrix exponential:
#' the change in the drift solves the linear system whose matrix
#' has the Frechet derivatives of the exponential
#' in the directions of the unit matrices as columns (Higham, 2008).
#' The change in the diffusion solves the linear system
#' that recovers the diffusion from the innovation covariance matrix.
#' See [.FitCTVARTangent()] for the derivatives at each interval.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param theta Named numeric vector of parameters.
#' @param key Data frame from [.FitCTVARKey()].
#' @param admissibility List from [.FitCTVARMap()] at `theta`.
#' @inheritParams FitCTVAR
#'
#' @return Numeric matrix with one row per transformed quantity
#'   and one column per parameter.
#'   The rows of a quantity that does not exist at `theta` are `NA`.
#'
#' @references
#'   Higham, N. J. (2008).
#'   _Functions of matrices: Theory and computation_.
#'   Society for Industrial and Applied Mathematics.
#'   \doi{10.1137/1.9780898717778}
#'
#' @examples
#' # See FitCTVAR(), argument `jacobian`.
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARJacobianAnalytic <- function(theta,
                                      beta,
                                      psi,
                                      alpha,
                                      beta_0,
                                      delta_t,
                                      intervals,
                                      key,
                                      admissibility) {
  Matrices <- function(x) {
    out <- .FitCTVARMatrices(
      theta = x,
      beta = beta,
      psi = psi,
      alpha = alpha,
      beta_0 = beta_0
    )
    out$beta <- out$beta[[1]]
    if (is.null(x = out$alpha)) {
      out$alpha <- rep(x = 0, times = nrow(x = psi))
    }
    out
  }
  k <- length(x = theta)
  # the parameter matrices are linear in the parameters:
  # the matrices at a unit vector are the derivatives
  point <- Matrices(x = theta)
  steps <- lapply(
    X = seq_len(length.out = k),
    FUN = function(j) {
      unit <- 0 * theta
      unit[j] <- 1
      Matrices(x = unit)
    }
  )
  if (!is.null(x = beta_0)) {
    # reduced form: M b = b_star, M = I - beta_0
    m_inv <- tryCatch(
      expr = solve(a = diag(x = nrow(x = psi)) - point$beta_0),
      error = function(e) {
        matrix(data = NA_real_, nrow = nrow(x = psi), ncol = nrow(x = psi))
      }
    )
    point$beta <- m_inv %*% point$beta
    point$alpha <- c(m_inv %*% point$alpha)
    point$psi <- m_inv %*% point$psi %*% t(x = m_inv)
    steps <- lapply(
      X = steps,
      FUN = function(d) {
        shift <- m_inv %*% d$beta_0
        turn <- shift %*% point$psi
        list(
          beta = m_inv %*% d$beta + shift %*% point$beta,
          alpha = c(m_inv %*% d$alpha + shift %*% point$alpha),
          psi = m_inv %*% d$psi %*% t(x = m_inv) + turn + t(x = turn)
        )
      }
    )
  }
  out <- matrix(
    data = NA_real_,
    nrow = nrow(x = key),
    ncol = k,
    dimnames = list(NULL, names(x = theta))
  )
  for (route in unique(x = key$route)) {
    if (admissibility[[route]]$stage %in% c(NA, "stability")) {
      out[key$route == route, ] <- .FitCTVARChain(
        route = route,
        point = point,
        steps = steps,
        delta_t = delta_t,
        intervals = intervals,
        intercept = !is.null(x = alpha),
        structural = !is.null(x = beta_0) && route == "approximate",
        stable = admissibility[[route]]$stable
      )
    }
  }
  out
}
