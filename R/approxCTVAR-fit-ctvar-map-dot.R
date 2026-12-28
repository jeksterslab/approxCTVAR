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
                         alpha = NULL,
                         beta_0 = NULL,
                         delta_t,
                         intervals,
                         key) {
  routes <- unique(x = key$route)
  mats <- .FitCTVARMatrices(
    theta = theta,
    beta = beta,
    psi = psi,
    alpha = alpha,
    beta_0 = beta_0
  )
  reduced <- .FitCTVARReduce(mats = mats)
  est <- rep(x = NA_real_, times = nrow(x = key))
  names(x = est) <- key$name
  admissibility <- list()
  if (!("exact" %in% routes)) {
    admissibility$exact <- list(
      stage = "not_available",
      message = "The exact route is for first-order models.",
      eigen_drift = NULL,
      stable = NA,
      eigen_diffusion = NULL
    )
  }
  for (route in routes) {
    if (!is.na(x = reduced$stage)) {
      result <- list(
        values = NULL,
        stage = reduced$stage,
        message = reduced$message,
        eigen_drift = NULL,
        stable = NA,
        eigen_diffusion = NULL
      )
    } else {
      result <- .FitCTVARRoute(
        route = route,
        alpha = reduced$alpha,
        beta = reduced$beta,
        psi_l = reduced$psi_l,
        structural = !is.null(x = beta_0),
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
