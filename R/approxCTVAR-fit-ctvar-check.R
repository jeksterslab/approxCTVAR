#' Check the Arguments of FitCTVAR
#'
#' Stops with a message when an argument of [FitCTVAR()] is invalid.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param est Named numeric vector of estimates.
#' @param vcov Numeric matrix. Sampling covariance matrix of `est`.
#' @inheritParams FitCTVAR
#'
#' @return Returns `NULL` invisibly; called for its side effect.
#'
#' @examples
#' approxCTVAR:::.CheckFitCTVAR(
#'   est = c(b = 0.5, p = 1),
#'   vcov = diag(x = 0.01, nrow = 2),
#'   beta = matrix(data = "b"),
#'   psi = matrix(data = "p"),
#'   delta_t = 1,
#'   intervals = 1,
#'   method = "delta",
#'   R = 10L,
#'   boot = NULL
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.CheckFitCTVAR <- function(est,
                           vcov,
                           beta,
                           psi,
                           delta_t,
                           intervals,
                           method,
                           R,
                           boot) {
  stopifnot(
    "`coef()` must give a numeric vector." = is.numeric(x = est),
    "`coef()` must give a named vector." = !is.null(x = names(x = est)),
    "`vcov()` must give a numeric matrix." = is.numeric(x = vcov),
    "`vcov()` must match `coef()`." = identical(
      x = dim(x = vcov),
      y = rep(x = length(x = est), times = 2)
    ),
    "`beta` must be a character matrix." = is.matrix(x = beta) &&
      (is.character(x = beta) || all(is.na(x = beta))),
    "`beta` must be square." = nrow(x = beta) == ncol(x = beta),
    "`beta` must have at least one row." = nrow(x = beta) > 0L,
    "`psi` must be a character matrix." = is.matrix(x = psi) &&
      (is.character(x = psi) || all(is.na(x = psi))),
    "`psi` must have the dimensions of `beta`." = identical(
      x = dim(x = psi),
      y = dim(x = beta)
    ),
    "`delta_t` must be numeric." = is.numeric(x = delta_t),
    "`delta_t` must have length 1." = length(x = delta_t) == 1L,
    "`delta_t` must be finite." = is.finite(x = delta_t),
    "`delta_t` must be positive." = delta_t > 0,
    "`intervals` must be numeric." = is.numeric(x = intervals),
    "`intervals` must not be empty." = length(x = intervals) > 0L,
    "`intervals` must be finite." = all(is.finite(x = intervals)),
    "`intervals` must be positive." = all(intervals > 0)
  )
  lower <- lower.tri(x = psi, diag = TRUE)
  needed <- unique(
    x = c(
      beta[!is.na(x = beta)],
      psi[lower & !is.na(x = psi)]
    )
  )
  missing <- setdiff(x = needed, y = names(x = est))
  if (length(x = missing) > 0L) {
    stop(
      "Not in `names(coef(object))`: ",
      paste(missing, collapse = ", "),
      "."
    )
  }
  stopifnot(
    "Every diagonal element of `psi` must be a parameter." =
      !any(is.na(x = diag(x = psi))),
    "`vcov()` must have the names of `coef()`." = all(
      needed %in% rownames(x = vcov)
    ) && all(needed %in% colnames(x = vcov)),
    "The estimates must be finite." = all(is.finite(x = est[needed])),
    "The sampling covariance matrix must be finite." = all(
      is.finite(x = vcov[needed, needed])
    )
  )
  if (method == "mc") {
    stopifnot(
      "`R` must be numeric." = is.numeric(x = R),
      "`R` must have length 1." = length(x = R) == 1L,
      "`R` must be finite." = is.finite(x = R),
      "`R` must be at least 2." = R >= 2,
      "`R` must be a whole number." = R == round(x = R)
    )
  }
  if (method == "boot") {
    stopifnot(
      "`boot` must be a numeric matrix." =
        is.matrix(x = boot) && is.numeric(x = boot),
      "`boot` must have at least two rows." = nrow(x = boot) >= 2L,
      "`boot` must have a column for each parameter." = all(
        needed %in% colnames(x = boot)
      )
    )
  }
  invisible(x = NULL)
}
