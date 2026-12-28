#' Select the Routes of a `fitctvar` Object
#'
#' Keeps the quantities of one route, or replaces the quantities with
#' the difference between the routes (approximate minus exact).
#' The covariance matrix of the differences comes from the joint
#' covariance matrix (`"delta"`) or from the draws kept by both routes
#' (`"mc"`, `"boot"`).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object Object of class `fitctvar`.
#' @param route Character string.
#'   `"both"`, `"exact"`, `"approximate"`, or `"difference"`.
#'
#' @return `object` with the elements
#'   `key`, `est`, `vcov`, and `draws` of the selection.
#'
#' @examples
#' # See summary.fitctvar().
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARSelect <- function(object,
                            route = c(
                              "both",
                              "exact",
                              "approximate",
                              "difference"
                            )) {
  route <- match.arg(arg = route)
  key <- object$key
  needed <- switch(
    EXPR = route,
    both = character(length = 0),
    difference = c("exact", "approximate"),
    route
  )
  if (!all(needed %in% key$route)) {
    stop("The exact route is not available for a model of this order.")
  }
  if (route %in% c("exact", "approximate")) {
    keep <- key$name[key$route == route]
    object$key <- key[key$route == route, ]
    object$est <- object$est[keep]
    object$vcov <- object$vcov[keep, keep, drop = FALSE]
    if (!is.null(x = object$draws)) {
      object$draws <- object$draws[, keep, drop = FALSE]
    }
  } else if (route == "difference") {
    # differences at the level of rounding are zero
    Subtract <- function(x,
                         y) {
      out <- x - y
      noise <- abs(x = out) <= 1e-12 * pmax(abs(x = x), abs(x = y))
      out[!is.na(x = noise) & noise] <- 0
      out
    }
    exact <- key$name[key$route == "exact"]
    approximate <- sub(
      pattern = "^exact",
      replacement = "approximate",
      x = exact
    )
    name <- sub(
      pattern = "^exact",
      replacement = "difference",
      x = exact
    )
    object$est <- Subtract(
      x = object$est[approximate],
      y = object$est[exact]
    )
    names(x = object$est) <- name
    if (is.null(x = object$draws)) {
      v <- object$vcov
      object$vcov <- v[approximate, approximate, drop = FALSE] -
        v[approximate, exact, drop = FALSE] -
        v[exact, approximate, drop = FALSE] +
        v[exact, exact, drop = FALSE]
      # rounding can leave a zero variance slightly negative
      diag(x = object$vcov) <- pmax(diag(x = object$vcov), 0)
    } else {
      object$draws <- Subtract(
        x = object$draws[, approximate, drop = FALSE],
        y = object$draws[, exact, drop = FALSE]
      )
      colnames(x = object$draws) <- name
      object$vcov <- stats::cov(
        x = object$draws,
        use = "pairwise.complete.obs"
      )
    }
    dimnames(x = object$vcov) <- list(name, name)
    object$key <- key[key$route == "exact", ]
    object$key$route <- "difference"
    object$key$name <- name
  }
  object
}
