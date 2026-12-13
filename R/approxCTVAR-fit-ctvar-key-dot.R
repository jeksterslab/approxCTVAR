#' Describe the Quantities of FitCTVAR
#'
#' Builds the data frame that names and describes each transformed
#' quantity, in the order of the vector of estimates.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param vars Character vector of variable names.
#' @inheritParams FitCTVAR
#'
#' @return A data frame with the columns
#'   `name`, `route`, `quantity`, `interval`, `row`, and `col`.
#'
#' @examples
#' approxCTVAR:::.FitCTVARKey(vars = c("x", "y"), intervals = 1)
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARKey <- function(vars,
                         intervals) {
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
  Block <- function(quantity,
                    index,
                    interval) {
    data.frame(
      quantity = quantity,
      interval = interval,
      row = vars[index[, 1]],
      col = vars[index[, 2]],
      stringsAsFactors = FALSE
    )
  }
  blocks <- c(
    list(
      Block(quantity = "drift", index = full, interval = NA_real_),
      Block(quantity = "diffusion", index = lower, interval = NA_real_)
    ),
    unlist(
      x = lapply(
        X = intervals,
        FUN = function(h) {
          list(
            Block(quantity = "beta", index = full, interval = h),
            Block(quantity = "psi", index = lower, interval = h)
          )
        }
      ),
      recursive = FALSE
    ),
    list(
      Block(quantity = "stationary", index = lower, interval = NA_real_)
    )
  )
  one <- do.call(what = rbind, args = blocks)
  key <- do.call(
    what = rbind,
    args = lapply(
      X = c("exact", "approximate"),
      FUN = function(route) {
        cbind(
          data.frame(route = route, stringsAsFactors = FALSE),
          one
        )
      }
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
    ",",
    key$col,
    "]"
  )
  rownames(x = key) <- NULL
  key[, c("name", "route", "quantity", "interval", "row", "col")]
}
