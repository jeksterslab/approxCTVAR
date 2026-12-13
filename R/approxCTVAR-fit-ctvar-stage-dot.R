#' Classify a Conversion Failure by Stage
#'
#' Maps the error message of a conversion to a failure stage.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param message Character string. The error message.
#'
#' @return Character string: `"real_log"`, `"singular"`,
#'   `"diffusion"`, or `"other"`.
#'
#' @examples
#' approxCTVAR:::.FitCTVARStage(
#'   message = "Matrix logarithm of beta has a non-negligible imaginary part."
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARStage <- function(message) {
  if (grepl(pattern = "logarithm|imaginary", x = message)) {
    "real_log"
  } else if (grepl(pattern = "singular|inverse", x = message)) {
    "singular"
  } else if (grepl(pattern = "semidefinite|recoverable", x = message)) {
    "diffusion"
  } else {
    "other"
  }
}
