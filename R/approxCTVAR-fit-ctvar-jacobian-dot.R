#' Numerical Jacobian of the Transformations
#'
#' Computes the Jacobian of the transformed quantities
#' with respect to the parameters with [numDeriv::jacobian()].
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param theta Named numeric vector of parameters.
#' @param Map Function of one argument, `x`,
#'   that returns the output of [.FitCTVARMap()] at `x`.
#'
#' @return Numeric matrix with one row per transformed quantity
#'   and one column per parameter.
#'
#' @examples
#' approxCTVAR:::.FitCTVARJacobian(
#'   theta = c(a = 1),
#'   Map = function(x) {
#'     list(est = c(f = x[["a"]]^2))
#'   }
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARJacobian <- function(theta,
                              Map) {
  theta_names <- names(x = theta)
  out <- numDeriv::jacobian(
    func = function(x) {
      names(x = x) <- theta_names
      Map(x = x)$est
    },
    x = unname(obj = theta)
  )
  colnames(x = out) <- theta_names
  out
}
