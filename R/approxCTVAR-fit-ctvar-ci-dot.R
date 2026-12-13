#' Estimates, Standard Errors, and Confidence Intervals of FitCTVAR
#'
#' Computes the table of estimates, standard errors,
#' and confidence intervals of an object of class `fitctvar`:
#' normal-theory intervals for the delta method,
#' percentile intervals for the Monte Carlo and bootstrap methods.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object Object of class `fitctvar`.
#' @param alpha Numeric vector.
#'   Significance level \eqn{\alpha} of each interval.
#'
#' @return A data frame with the columns of `object$key`,
#'   `est`, `se`, `R` (the number of draws kept),
#'   and one column per interval bound.
#'
#' @examples
#' # See FitCTVAR().
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARCI <- function(object,
                        alpha = 0.05) {
  stopifnot(
    "`alpha` must be in (0, 1)." = is.numeric(x = alpha) &&
      all(alpha > 0 & alpha < 1)
  )
  probs <- sort(x = unique(x = c(alpha / 2, 1 - alpha / 2)))
  est <- object$est
  se <- sqrt(x = diag(x = object$vcov))
  if (object$args$method == "delta") {
    r <- rep(x = NA_real_, times = length(x = est))
    bounds <- outer(
      X = se,
      Y = stats::qnorm(p = probs)
    ) + est
  } else {
    r <- colSums(x = !is.na(x = object$draws))
    bounds <- t(
      x = apply(
        X = object$draws,
        MARGIN = 2,
        FUN = function(x) {
          if (all(is.na(x = x))) {
            rep(x = NA_real_, times = length(x = probs))
          } else {
            stats::quantile(
              x = x,
              probs = probs,
              na.rm = TRUE,
              names = FALSE
            )
          }
        }
      )
    )
  }
  colnames(x = bounds) <- paste0(signif(x = probs * 100, digits = 4), "%")
  out <- cbind(
    object$key,
    data.frame(
      est = unname(obj = est),
      se = unname(obj = se),
      R = unname(obj = r)
    ),
    as.data.frame(x = bounds, optional = TRUE)
  )
  rownames(x = out) <- NULL
  out
}
