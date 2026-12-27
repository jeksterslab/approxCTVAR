#' Variable Names for FitCTVAR
#'
#' Takes the variable names from the dimnames of `beta`
#' (the first lag for a list),
#' or uses `y1`, `y2`, and so on.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inheritParams FitCTVAR
#'
#' @return Character vector of length \eqn{q}.
#'
#' @examples
#' approxCTVAR:::.FitCTVARVars(beta = matrix(data = "b"))
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARVars <- function(beta) {
  if (is.list(x = beta)) {
    beta <- beta[[1]]
  }
  vars <- rownames(x = beta)
  if (is.null(x = vars)) {
    vars <- colnames(x = beta)
  }
  if (is.null(x = vars)) {
    vars <- paste0("y", seq_len(length.out = nrow(x = beta)))
  }
  vars
}
