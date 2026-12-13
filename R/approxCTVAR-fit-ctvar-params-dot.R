#' Read the Estimates and Their Sampling Covariance Matrix
#'
#' Reads the parameter estimates and their sampling covariance matrix
#' from a fitted model with `coef()` and `vcov()` methods,
#' or from a list with the elements `coef` and `vcov`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object A fitted model, or a list with `coef` and `vcov`.
#'
#' @return A list with the elements `est`
#'   (named numeric vector) and `vcov` (numeric matrix).
#'
#' @examples
#' approxCTVAR:::.FitCTVARParams(
#'   object = list(
#'     coef = c(a = 1),
#'     vcov = matrix(data = 1, dimnames = list("a", "a"))
#'   )
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARParams <- function(object) {
  if (
    is.list(x = object) &&
      !is.object(x = object) &&
      all(c("coef", "vcov") %in% names(x = object))
  ) {
    est <- object$coef
    vcov <- object$vcov
  } else {
    est <- stats::coef(object = object)
    vcov <- stats::vcov(object = object)
  }
  vcov <- as.matrix(x = vcov)
  if (is.null(x = dimnames(x = vcov)) && !is.null(x = names(x = est))) {
    dimnames(x = vcov) <- list(names(x = est), names(x = est))
  }
  list(
    est = est,
    vcov = vcov
  )
}
