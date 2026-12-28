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
#' @param route Character string.
#'   `"both"` (default), `"exact"`, `"approximate"`,
#'   or `"difference"` (approximate minus exact).
#' @param ... additional arguments.
#'
#' @details
#' With `route = "difference"` each row is the difference
#' between the approximate and the exact value of a quantity,
#' the discretization error of the finite-difference approximation
#' (Chow et al., 2023) at the estimates.
#' The two values come from the same estimates,
#' so the standard error uses their covariance (delta method)
#' or the difference in each draw (Monte Carlo and bootstrap methods),
#' and it is not found from the two separate standard errors.
#' The difference is zero for
#' \eqn{\boldsymbol{\beta}(h)}, \eqn{\boldsymbol{\Psi}(h)}, and
#' \eqn{\boldsymbol{\alpha}(h)} at \eqn{h = \Delta t},
#' where both routes return the estimates
#' (differences at the level of rounding error are set to zero).
#' It is available for first-order models.
#'
#' @return Returns a data frame with one row per transformed quantity:
#'   `name`, `route`, `quantity`, `interval`, `row`, `col`,
#'   `est`, `se`, `R` (the number of draws kept, `NA` for the delta
#'   method), and one column per interval bound.
#'   Filter `quantity == "beta"` for \eqn{\boldsymbol{\beta}(h)}
#'   across the intervals \eqn{h}.
#'
#' @references
#'   Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
#'   Continuous-time dynamic models: Connections to structural equation models
#'   and other discrete-time models.
#'   In R. H. Hoyle (Ed.),
#'   _Handbook of structural equation modeling_ (2nd ed.). The Guilford Press.
#'
#' @examples
#' est <- c(beta = 0.6, psi = 0.3)
#' vcov_est <- diag(x = 0.001, nrow = 2)
#' dimnames(vcov_est) <- list(names(est), names(est))
#' out <- FitCTVAR(
#'   object = list(coef = est, vcov = vcov_est),
#'   beta = matrix(data = "beta"),
#'   psi = matrix(data = "psi"),
#'   intervals = c(0.5, 1, 2)
#' )
#' summary(out)
#' # approximate minus exact
#' summary(out, route = "difference")
#'
#' @keywords methods
#' @export
summary.fitctvar <- function(object,
                             alpha = 0.05,
                             route = c(
                               "both",
                               "exact",
                               "approximate",
                               "difference"
                             ),
                             ...) {
  .FitCTVARCI(
    object = .FitCTVARSelect(object = object, route = route),
    alpha = alpha
  )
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
#' @param route Character string.
#'   `"both"` (default), `"exact"`, `"approximate"`,
#'   or `"difference"` (approximate minus exact);
#'   see [summary.fitctvar()].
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
                             route = c(
                               "both",
                               "exact",
                               "approximate",
                               "difference"
                             ),
                             ...) {
  object <- .FitCTVARSelect(object = object, route = route)
  if (is.null(x = parm)) {
    parm <- object$key$name
  }
  ci <- .FitCTVARCI(object = object, alpha = 1 - level[1])
  out <- as.matrix(x = ci[, c(ncol(x = ci) - 1, ncol(x = ci))])
  rownames(x = out) <- ci$name
  out[parm, , drop = FALSE]
}

#' Plot Method for an Object of Class `fitctvar`
#'
#' Plots a quantity that depends on the interval,
#' for example \eqn{\boldsymbol{\beta}(h)}, against the interval,
#' with a confidence band, one panel per element.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param x Object of class `fitctvar`
#'   with at least two values in `intervals`.
#' @param quantity Character string.
#'   Quantity to plot: `"beta"`, `"psi"`, or `"alpha"`,
#'   or any other value of `quantity` in `summary(x)`
#'   that has an interval (`"beta_1"`, `"beta_2"`, and so on
#'   for a higher-order model).
#'   With `NULL` (default), the matrix of the first lag.
#' @param route Character string.
#'   `"both"` (default) draws every route in the object,
#'   `"exact"` or `"approximate"` draws one,
#'   and `"difference"` draws approximate minus exact.
#' @param alpha Number in \eqn{(0, 1)}.
#'   Significance level \eqn{\alpha} of the confidence band.
#' @param ... additional arguments.
#'
#' @details
#' The band joins the pointwise confidence intervals of [summary.fitctvar()];
#' it is not a simultaneous band.
#' How the lagged coefficients change with the interval is discussed by
#' Kuiper and Ryan (2018) and Ryan and Hamaker (2022).
#' A fine grid in `intervals` gives a smooth curve.
#' The panels of a matrix are laid out as the matrix
#' (row: outcome; column: predictor).
#'
#' @return Draws the plot and returns, invisibly, the data frame drawn:
#'   `route`, `quantity`, `interval`, `row`, `col`,
#'   `est`, `lower`, and `upper`.
#'
#' @references
#'   Kuiper, R. M., & Ryan, O. (2018).
#'   Drawing conclusions from cross-lagged relationships:
#'   Re-considering the role of the time-interval.
#'   _Structural Equation Modeling: A Multidisciplinary Journal_,
#'   _25_(5), 809--823.
#'   \doi{10.1080/10705511.2018.1431046}
#'
#'   Ryan, O., & Hamaker, E. L. (2022).
#'   Time to intervene:
#'   A continuous-time approach to network analysis and centrality.
#'   _Psychometrika_, _87_(1), 214--252.
#'   \doi{10.1007/s11336-021-09767-0}
#'
#' @examples
#' vars <- c("x", "y")
#' beta <- matrix(
#'   data = c("beta_1_1", "beta_2_1", "beta_1_2", "beta_2_2"),
#'   nrow = 2,
#'   dimnames = list(vars, vars)
#' )
#' psi <- matrix(data = c("psi_1_1", NA, NA, "psi_2_2"), nrow = 2)
#' est <- c(
#'   beta_1_1 = 0.6, beta_2_1 = 0.2, beta_1_2 = 0.1, beta_2_2 = 0.5,
#'   psi_1_1 = 0.3, psi_2_2 = 0.4
#' )
#' vcov_est <- diag(x = 0.001, nrow = 6)
#' dimnames(vcov_est) <- list(names(est), names(est))
#' out <- FitCTVAR(
#'   object = list(coef = est, vcov = vcov_est),
#'   beta = beta,
#'   psi = psi,
#'   intervals = seq(from = 0.25, to = 4, by = 0.25)
#' )
#' plot(out)
#' plot(out, route = "difference")
#'
#' @keywords methods
#' @export
plot.fitctvar <- function(x,
                          quantity = NULL,
                          route = c(
                            "both",
                            "exact",
                            "approximate",
                            "difference"
                          ),
                          alpha = 0.05,
                          ...) {
  route <- match.arg(arg = route)
  stopifnot(
    "`alpha` must have length 1." = length(x = alpha) == 1L
  )
  tab <- summary(
    object = x,
    alpha = alpha,
    route = route
  )
  tab <- tab[!is.na(x = tab$interval), ]
  if (is.null(x = quantity)) {
    quantity <- tab$quantity[1]
  }
  stopifnot(
    "`quantity` must be a character string." = is.character(x = quantity) &&
      length(x = quantity) == 1L,
    "`quantity` must be a quantity that depends on the interval." =
      quantity %in% tab$quantity,
    "`intervals` must have at least two values to plot." =
      length(x = unique(x = tab$interval)) > 1L
  )
  tab <- tab[tab$quantity == quantity, ]
  names(x = tab)[ncol(x = tab) - 1:0] <- c("lower", "upper")
  tab <- tab[order(tab$interval), ]
  # one panel per element, in the order of the summary
  element <- ifelse(
    test = is.na(x = tab$col),
    yes = tab$row,
    no = paste0(tab$row, " on ", tab$col)
  )
  if (grepl(pattern = "^psi", x = quantity)) {
    element <- paste0(tab$row, ", ", tab$col)
  }
  elements <- unique(x = element)
  q <- length(x = unique(x = tab$row))
  layout <- if (length(x = elements) == q^2) {
    c(q, q)
  } else {
    grDevices::n2mfrow(nr.plots = length(x = elements))
  }
  op <- graphics::par(
    mfcol = layout,
    mar = c(4, 4, 2, 1) + 0.1
  )
  on.exit(expr = graphics::par(op))
  ylab <- if (route == "difference") {
    paste(quantity, "(approximate - exact)")
  } else {
    quantity
  }
  for (i in seq_along(along.with = elements)) {
    .FitCTVARPanel(
      data = tab[element == elements[i], ],
      main = elements[i],
      ylab = ylab,
      legend = i == 1L && length(x = unique(x = tab$route)) > 1L
    )
  }
  out <- tab[, c(
    "route",
    "quantity",
    "interval",
    "row",
    "col",
    "est",
    "lower",
    "upper"
  )]
  rownames(x = out) <- NULL
  invisible(x = out)
}
