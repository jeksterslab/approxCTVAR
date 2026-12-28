#' Reduced Form of the Fitted Parameters
#'
#' Factors the innovation covariance matrix and,
#' for a structural model, converts the parameters
#' to the reduced form with [SVAR2VAR()].
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param mats List from [.FitCTVARMatrices()].
#'
#' @return A list with the elements
#'   `alpha` (`NULL` without an intercept), `beta`, `psi_l`,
#'   `stage` (`NA`, `"psi"`, or `"singular"`), and `message`.
#'
#' @examples
#' approxCTVAR:::.FitCTVARReduce(
#'   mats = list(
#'     beta = list(matrix(data = 0.5)),
#'     psi = matrix(data = 1),
#'     alpha = NULL,
#'     beta_0 = NULL
#'   )
#' )
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty internal
#' @noRd
.FitCTVARReduce <- function(mats) {
  psi_l <- tryCatch(
    expr = t(x = chol(x = mats$psi)),
    error = function(e) {
      NULL
    }
  )
  out <- list(
    alpha = mats$alpha,
    beta = mats$beta,
    psi_l = psi_l,
    stage = NA_character_,
    message = NA_character_
  )
  if (is.null(x = psi_l)) {
    out$stage <- "psi"
    out$message <- "psi is not positive definite."
  } else if (!is.null(x = mats$beta_0)) {
    alpha <- mats$alpha
    if (is.null(x = alpha)) {
      alpha <- rep(x = 0, times = nrow(x = mats$psi))
    }
    reduced <- tryCatch(
      expr = .SVAR2VAR(
        alpha_star = alpha,
        beta_0_star = mats$beta_0,
        beta_star = mats$beta,
        psi_star_l = psi_l
      ),
      error = function(e) {
        conditionMessage(c = e)
      }
    )
    if (is.character(x = reduced)) {
      out$stage <- .FitCTVARStage(message = reduced)
      out$message <- reduced
    } else {
      if (!is.null(x = mats$alpha)) {
        out$alpha <- reduced$alpha
      }
      out$beta <- reduced$beta
      out$psi_l <- reduced$psi_l
    }
  }
  out
}
