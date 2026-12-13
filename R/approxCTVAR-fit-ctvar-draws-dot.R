#' Transform Draws of the Parameters
#'
#' Transforms each row of a matrix of parameter draws
#' (Monte Carlo draws or bootstrap estimates)
#' and counts the failures of each route by stage.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param thetas Numeric matrix of parameter draws,
#'   one row per draw, with named columns.
#' @param Map Function of one argument, `x`,
#'   that returns the output of [.FitCTVARMap()] at `x`.
#' @param key Data frame from [.FitCTVARKey()].
#'
#' @return A list with the elements
#'   `draws` (numeric matrix, one row per draw, the columns named as
#'   `key$name`; all the columns of a route are `NA` in a draw that fails
#'   for that route) and
#'   `failures` (data frame of counts by `route` and `stage`,
#'   with the `kept` draws).
#'
#' @examples
#' vars <- "y1"
#' key <- approxCTVAR:::.FitCTVARKey(vars = vars, intervals = 1)
#' approxCTVAR:::.FitCTVARDraws(
#'   thetas = cbind(b = c(0.5, 0.6), p = c(1, -1)),
#'   Map = function(x) {
#'     approxCTVAR:::.FitCTVARMap(
#'       theta = x,
#'       beta = matrix(data = "b"),
#'       psi = matrix(data = "p"),
#'       delta_t = 1,
#'       intervals = 1,
#'       key = key
#'     )
#'   },
#'   key = key
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARDraws <- function(thetas,
                           Map,
                           key) {
  routes <- c("exact", "approximate")
  stages <- c(
    "psi",
    "real_log",
    "singular",
    "diffusion",
    "other",
    "stability"
  )
  n <- nrow(x = thetas)
  draws <- matrix(
    data = NA_real_,
    nrow = n,
    ncol = nrow(x = key),
    dimnames = list(NULL, key$name)
  )
  stage <- matrix(
    data = NA_character_,
    nrow = n,
    ncol = length(x = routes),
    dimnames = list(NULL, routes)
  )
  for (i in seq_len(length.out = n)) {
    result <- Map(x = thetas[i, ])
    draws[i, ] <- result$est
    for (route in routes) {
      stage[i, route] <- result$admissibility[[route]]$stage
      if (!is.na(x = stage[i, route])) {
        draws[i, key$route == route] <- NA_real_
      }
    }
  }
  failures <- do.call(
    what = rbind,
    args = lapply(
      X = routes,
      FUN = function(route) {
        data.frame(
          route = route,
          stage = c(stages, "kept"),
          count = c(
            vapply(
              X = stages,
              FUN = function(x) {
                sum(stage[, route] == x, na.rm = TRUE)
              },
              FUN.VALUE = numeric(length = 1)
            ),
            sum(is.na(x = stage[, route]))
          ),
          stringsAsFactors = FALSE
        )
      }
    )
  )
  rownames(x = failures) <- NULL
  list(
    draws = draws,
    failures = failures
  )
}
