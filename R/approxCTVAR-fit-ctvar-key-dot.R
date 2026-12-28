#' Describe the Quantities of FitCTVAR
#'
#' Builds the data frame that names and describes each transformed
#' quantity, in the order of the vector of estimates.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param vars Character vector of variable names.
#' @param intercept Logical.
#'   If `TRUE`, include `iota`, `alpha` at each interval, and `mean`.
#' @param structural Logical.
#'   If `TRUE`, include `beta_0_star`, `beta_star`, and `psi_star`
#'   at each interval for the approximate route.
#' @param p Positive integer. Order of the model.
#'   If greater than one, only the approximate route is included and
#'   `drift`, `beta`, and `beta_star` are numbered.
#' @inheritParams FitCTVAR
#'
#' @return A data frame with the columns
#'   `name`, `route`, `quantity`, `interval`, `row`, and `col`
#'   (`NA` for the vectors `iota`, `alpha`, and `mean`).
#'
#' @examples
#' approxCTVAR:::.FitCTVARKey(vars = c("x", "y"), intervals = 1)
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARKey <- function(vars,
                         intervals,
                         intercept = FALSE,
                         structural = FALSE,
                         p = 1L) {
  q <- length(x = vars)
  full <- which(
    x = matrix(data = TRUE, nrow = q, ncol = q),
    arr.ind = TRUE
  )
  lower <- which(
    x = lower.tri(
      x = matrix(data = 0, nrow = q, ncol = q),
      diag = TRUE
    ),
    arr.ind = TRUE
  )
  vector <- if (intercept) {
    cbind(row = seq_len(length.out = q), col = NA_integer_)
  } else {
    lower[0, , drop = FALSE]
  }
  none <- lower[0, , drop = FALSE]
  Block <- function(quantity,
                    index,
                    interval) {
    n <- nrow(x = index)
    data.frame(
      quantity = rep(x = quantity, times = n),
      interval = rep(x = interval, times = n),
      row = vars[index[, 1]],
      col = vars[index[, 2]],
      stringsAsFactors = FALSE
    )
  }
  Lags <- function(quantity,
                   index,
                   interval,
                   lags) {
    lapply(
      X = lags,
      FUN = function(j) {
        Block(
          quantity = if (p == 1L) {
            quantity
          } else {
            paste0(quantity, "_", j)
          },
          index = index,
          interval = interval
        )
      }
    )
  }
  lags <- seq_len(length.out = p)
  Route <- function(route) {
    form_full <- none
    form_lower <- none
    if (structural && route == "approximate") {
      form_full <- full
      form_lower <- lower
    }
    At <- function(h) {
      c(
        Lags(quantity = "beta", index = full, interval = h, lags = lags),
        list(
          Block(quantity = "psi", index = lower, interval = h),
          Block(quantity = "alpha", index = vector, interval = h),
          Block(quantity = "beta_0_star", index = form_full, interval = h)
        ),
        Lags(
          quantity = "beta_star",
          index = form_full,
          interval = h,
          lags = lags
        ),
        list(
          Block(quantity = "psi_star", index = form_lower, interval = h)
        )
      )
    }
    blocks <- c(
      Lags(
        quantity = "drift",
        index = full,
        interval = NA_real_,
        lags = lags - 1L
      ),
      list(
        Block(quantity = "diffusion", index = lower, interval = NA_real_),
        Block(quantity = "iota", index = vector, interval = NA_real_)
      ),
      unlist(
        x = lapply(
          X = intervals,
          FUN = At
        ),
        recursive = FALSE
      ),
      list(
        Block(quantity = "stationary", index = lower, interval = NA_real_),
        Block(quantity = "mean", index = vector, interval = NA_real_)
      )
    )
    cbind(
      data.frame(route = route, stringsAsFactors = FALSE),
      do.call(what = rbind, args = blocks)
    )
  }
  routes <- if (p == 1L) {
    c("exact", "approximate")
  } else {
    "approximate"
  }
  key <- do.call(
    what = rbind,
    args = lapply(
      X = routes,
      FUN = Route
    )
  )
  key$name <- paste0(
    key$route,
    ":",
    key$quantity,
    ifelse(
      test = is.na(x = key$interval),
      yes = "",
      no = paste0("(", as.character(x = key$interval), ")")
    ),
    "[",
    key$row,
    ifelse(
      test = is.na(x = key$col),
      yes = "",
      no = paste0(",", key$col)
    ),
    "]"
  )
  rownames(x = key) <- NULL
  key[, c("name", "route", "quantity", "interval", "row", "col")]
}
