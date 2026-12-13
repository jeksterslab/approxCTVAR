#' Transform One Set of Parameters by Both Routes
#'
#' Builds \eqn{\boldsymbol{\beta}} and \eqn{\boldsymbol{\Psi}}
#' from a named vector of parameters and transforms them
#' by the exact and the approximate route.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param theta Named numeric vector of parameters.
#' @param key Data frame from [.FitCTVARKey()].
#' @inheritParams FitCTVAR
#'
#' @return A list with the elements
#'   `est` (named numeric vector in the order of `key`,
#'   `NA` where a route fails)
#'   and `admissibility` (a list with one element per route).
#'
#' @examples
#' vars <- "y1"
#' approxCTVAR:::.FitCTVARMap(
#'   theta = c(b = 0.5, p = 1),
#'   beta = matrix(data = "b"),
#'   psi = matrix(data = "p"),
#'   delta_t = 1,
#'   intervals = 1,
#'   key = approxCTVAR:::.FitCTVARKey(vars = vars, intervals = 1)
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARMap <- function(theta,
                         beta,
                         psi,
                         delta_t,
                         intervals,
                         key) {
  routes <- c("exact", "approximate")
  mats <- .FitCTVARMatrices(
    theta = theta,
    beta = beta,
    psi = psi
  )
  psi_l <- tryCatch(
    expr = t(x = chol(x = mats$psi)),
    error = function(e) {
      NULL
    }
  )
  est <- rep(x = NA_real_, times = nrow(x = key))
  names(x = est) <- key$name
  admissibility <- list()
  for (route in routes) {
    if (is.null(x = psi_l)) {
      result <- list(
        values = NULL,
        stage = "psi",
        message = "psi is not positive definite.",
        eigen_drift = NULL,
        stable = NA,
        eigen_diffusion = NULL
      )
    } else {
      result <- .FitCTVARRoute(
        route = route,
        beta = mats$beta,
        psi_l = psi_l,
        delta_t = delta_t,
        intervals = intervals
      )
    }
    if (!is.null(x = result$values)) {
      est[key$route == route] <- result$values
    }
    result$values <- NULL
    admissibility[[route]] <- result
  }
  list(
    est = est,
    admissibility = admissibility
  )
}
