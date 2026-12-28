#' Draw One Panel of the Plot of a `fitctvar` Object
#'
#' Draws the estimates of one element against the interval,
#' with the confidence band, one line per route.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param data Data frame for one element, with the columns
#'   `route`, `interval`, `est`, `lower`, and `upper`.
#' @param main Character string. Title of the panel.
#' @param ylab Character string. Label of the vertical axis.
#' @param legend Logical. If `TRUE`, add the legend of the routes.
#'
#' @return Returns `NULL` invisibly; called for its side effect.
#'
#' @examples
#' approxCTVAR:::.FitCTVARPanel(
#'   data = data.frame(
#'     route = "exact",
#'     interval = c(1, 2),
#'     est = c(0.5, 0.25),
#'     lower = c(0.4, 0.15),
#'     upper = c(0.6, 0.35)
#'   ),
#'   main = "x on x",
#'   ylab = "beta",
#'   legend = TRUE
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARPanel <- function(data,
                           main,
                           ylab,
                           legend) {
  # colors and line types follow the route, whichever routes are drawn
  color <- c(
    exact = "#2a78d6",
    approximate = "#eb6834",
    difference = "#52514e"
  )
  type <- c(exact = 1, approximate = 2, difference = 1)
  ink <- "#52514e"
  values <- c(data$est, data$lower, data$upper, 0)
  graphics::plot.default(
    x = range(data$interval),
    y = range(values, finite = TRUE),
    type = "n",
    main = main,
    xlab = "Interval",
    ylab = ylab,
    bty = "n",
    las = 1,
    col.axis = ink
  )
  graphics::abline(h = 0, col = "#c9c8c4")
  routes <- unique(x = data$route)
  for (route in routes) {
    one <- data[data$route == route & is.finite(x = data$lower), ]
    graphics::polygon(
      x = c(one$interval, rev(x = one$interval)),
      y = c(one$lower, rev(x = one$upper)),
      col = grDevices::adjustcolor(col = color[[route]], alpha.f = 0.18),
      border = NA
    )
  }
  for (route in routes) {
    one <- data[data$route == route, ]
    graphics::lines(
      x = one$interval,
      y = one$est,
      col = color[[route]],
      lty = type[[route]],
      lwd = 2
    )
  }
  if (legend) {
    graphics::legend(
      x = "topright",
      legend = routes,
      col = color[routes],
      lty = type[routes],
      lwd = 2,
      bty = "n"
    )
  }
  invisible(x = NULL)
}
