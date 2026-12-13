#' Print Method for an Object of Class `fitctvar`
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param x Object of class `fitctvar`.
#' @param alpha Numeric vector.
#'   Significance level \eqn{\alpha} of each confidence interval.
#' @param digits Integer indicating the number of decimal places to display.
#' @param ... additional arguments.
#'
#' @return Prints the estimates, standard errors,
#'   and confidence intervals of the transformed quantities,
#'   and returns `x` invisibly.
#'
#' @examples
#' vars <- c("x", "y")
#' beta <- matrix(
#'   data = c("beta_1_1", "beta_2_1", "beta_1_2", "beta_2_2"),
#'   nrow = 2,
#'   dimnames = list(vars, vars)
#' )
#' psi <- matrix(
#'   data = c("psi_1_1", "psi_2_1", NA, "psi_2_2"),
#'   nrow = 2,
#'   dimnames = list(vars, vars)
#' )
#' est <- c(
#'   beta_1_1 = 0.6, beta_2_1 = 0.2, beta_1_2 = 0.1, beta_2_2 = 0.5,
#'   psi_1_1 = 0.3, psi_2_1 = 0.05, psi_2_2 = 0.4
#' )
#' vcov_est <- diag(x = 0.001, nrow = 7)
#' dimnames(vcov_est) <- list(names(est), names(est))
#' out <- FitCTVAR(
#'   object = list(coef = est, vcov = vcov_est),
#'   beta = beta,
#'   psi = psi
#' )
#' print(out)
#'
#' @keywords methods
#' @export
print.fitctvar <- function(x,
                           alpha = 0.05,
                           digits = 4,
                           ...) {
  cat("Call:\n")
  base::print(x = x$call)
  cat(
    "\nMethod: ",
    x$args$method,
    "; delta_t = ",
    x$args$delta_t,
    "\n",
    sep = ""
  )
  if (!is.null(x = x$failures)) {
    cat("\nDraws by route and stage:\n")
    base::print(x = x$failures, row.names = FALSE)
  }
  cat("\n")
  out <- .FitCTVARCI(object = x, alpha = alpha)
  numbers <- vapply(
    X = out,
    FUN = is.numeric,
    FUN.VALUE = logical(length = 1)
  )
  numbers["interval"] <- FALSE
  numbers["R"] <- FALSE
  out[numbers] <- lapply(
    X = out[numbers],
    FUN = round,
    digits = digits
  )
  if (x$args$method == "delta") {
    out$R <- NULL
  }
  base::print(x = out[, names(x = out) != "name"], row.names = FALSE)
  invisible(x = x)
}

#' Summary Method for an Object of Class `fitctvar`
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object Object of class `fitctvar`.
#' @param alpha Numeric vector.
#'   Significance level \eqn{\alpha} of each confidence interval.
#' @param ... additional arguments.
#'
#' @return Returns a data frame with one row per transformed quantity:
#'   `name`, `route`, `quantity`, `interval`, `row`, `col`,
#'   `est`, `se`, `R` (the number of draws kept, `NA` for the delta
#'   method), and one column per interval bound.
#'   Filter `quantity == "beta"` for \eqn{\boldsymbol{\beta}(h)}
#'   across the intervals \eqn{h}.
#'
#' @inherit print.fitctvar examples
#'
#' @keywords methods
#' @export
summary.fitctvar <- function(object,
                             alpha = 0.05,
                             ...) {
  .FitCTVARCI(object = object, alpha = alpha)
}

#' Estimates Method for an Object of Class `fitctvar`
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object Object of class `fitctvar`.
#' @param ... additional arguments.
#'
#' @return Returns a named vector of the transformed quantities.
#'
#' @inherit print.fitctvar examples
#'
#' @keywords methods
#' @export
coef.fitctvar <- function(object,
                          ...) {
  object$est
}

#' Sampling Covariance Matrix Method for an Object of Class `fitctvar`
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object Object of class `fitctvar`.
#' @param ... additional arguments.
#'
#' @return Returns the sampling covariance matrix
#'   of the transformed quantities.
#'
#' @inherit print.fitctvar examples
#'
#' @keywords methods
#' @export
vcov.fitctvar <- function(object,
                          ...) {
  object$vcov
}

#' Confidence Intervals Method for an Object of Class `fitctvar`
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object Object of class `fitctvar`.
#' @param parm A specification of which quantities are to be given
#'   confidence intervals, either a vector of numbers or a vector of names.
#'   If missing, all quantities are considered.
#' @param level The confidence level required.
#' @param ... additional arguments.
#'
#' @return Returns a matrix of confidence intervals.
#'
#' @inherit print.fitctvar examples
#'
#' @keywords methods
#' @export
confint.fitctvar <- function(object,
                             parm = NULL,
                             level = 0.95,
                             ...) {
  if (is.null(x = parm)) {
    parm <- object$key$name
  }
  ci <- .FitCTVARCI(object = object, alpha = 1 - level[1])
  out <- as.matrix(x = ci[, c(ncol(x = ci) - 1, ncol(x = ci))])
  rownames(x = out) <- ci$name
  out[parm, , drop = FALSE]
}
