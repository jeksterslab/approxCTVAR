#' Convert VAR Parameters to SVAR Parameters
#'
#' This function converts vector autoregressive (VAR) parameters
#' to structural vector autoregressive (SVAR) parameters
#' using the VAR to SVAR transformation
#' in Table 1, block D, of Chow et al. (2023).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param alpha Numeric vector of length \eqn{q}.
#'   VAR intercept vector.
#' @param psi_l Numeric \eqn{q \times q} matrix.
#'   Lower triangular factor of the VAR innovation covariance matrix:
#'   `psi_l %*% t(psi_l)`. For a positive-definite covariance matrix `psi`,
#'   use `t(chol(psi))`. Zero and positive-semidefinite covariances
#'   are allowed.
#' @param beta List of length \eqn{p}.
#'   Numeric \eqn{q \times q} VAR lag matrices
#'   \eqn{\boldsymbol{\beta}_{1}, \ldots, \boldsymbol{\beta}_{p}}
#'   in lag order. The final lag matrix must be nonsingular.
#' @param delta_t Positive finite numeric scalar.
#'   Sampling interval \eqn{\Delta t} in the time units of the model.
#'
#' @details
#' This algebraic reparameterization uses the normalization required by
#' [SVAR2CTVAR()]. It requires a nonsingular final VAR lag matrix.
#' All inputs must contain finite values and have compatible dimensions.
#'
#' Let \eqn{p} be the VAR order and let
#' \eqn{\boldsymbol{\beta}_{p}} be the final VAR lag matrix.
#' The VAR to SVAR transformation uses
#' \deqn{
#'   \boldsymbol{M} = \boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast}
#'     = \left( -1 \right)^{p + 1}
#'       \Delta t^{-p}
#'       \boldsymbol{\beta}_{p}^{-1}
#' }
#' where \eqn{\boldsymbol{\beta}_{0}^{\ast}} is the contemporaneous
#' SVAR matrix.
#'
#' The SVAR lag matrices are
#' \deqn{
#'   \boldsymbol{\beta}_{j}^{\ast}
#'   = \boldsymbol{M} \boldsymbol{\beta}_{j},
#'   \quad j = 1, \ldots, p .
#' }
#'
#' The SVAR innovation covariance matrix is
#' \deqn{
#'   \boldsymbol{\Psi}^{\ast}
#'   = \boldsymbol{M} \boldsymbol{\Psi} \boldsymbol{M}^{\prime} .
#' }
#'
#' The SVAR intercept is
#' \deqn{
#'   \boldsymbol{\alpha}^{\ast} = \boldsymbol{M} \boldsymbol{\alpha} .
#' }
#'
#' @return Returns a list of SVAR
#'   model parameters:
#'   - `alpha_star`: Numeric vector.
#'     Vector of constant values for the structural dynamic model
#'     \eqn{\boldsymbol{\alpha}^{\ast}}.
#'   - `beta_0_star`: Numeric matrix.
#'     Contemporaneous SVAR matrix
#'     \eqn{\boldsymbol{\beta}_{0}^{\ast}}.
#'   - `beta_star`: List.
#'     A list of numeric matrices containing the SVAR lag matrices
#'     \eqn{\boldsymbol{\beta}_{1}^{\ast}, \ldots,
#'     \boldsymbol{\beta}_{p}^{\ast}}.
#'   - `psi_star_l`: Numeric matrix.
#'     Lower triangular factor
#'     of the structural innovation covariance matrix
#'     \eqn{\boldsymbol{\Psi}^{\ast}}.
#'
#' @references
#'   Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
#'   Continuous-time dynamic models: Connections to structural equation models
#'   and other discrete-time models.
#'   In R. H. Hoyle (Ed.),
#'   _Handbook of structural equation modeling_ (2nd ed.). The Guilford Press.
#'
#' @examples
#' # Example 1: VAR(1) to SVAR(1)
#' alpha <- c(0.31, 0.23)
#' beta <- list(
#'   matrix(
#'     data = c(
#'       0.91, 0.05,
#'       0.05, 0.91
#'     ),
#'     nrow = 2
#'   )
#' )
#' psi <- matrix(
#'   data = c(
#'     2.54, 0.19,
#'     0.19, 2.97
#'   ),
#'   nrow = 2
#' )
#' psi_l <- t(x = chol(x = psi))
#' VAR2SVAR(
#'   alpha = alpha,
#'   beta = beta,
#'   psi_l = psi_l,
#'   delta_t = 1.0
#' )
#'
#' # Example 2: VAR(2) to SVAR(2)
#' alpha <- c(0.31, 0.23)
#' beta <- list(
#'   matrix(
#'     data = c(
#'       0.50, 0.10,
#'       0.05, 0.40
#'     ),
#'     nrow = 2
#'   ),
#'   matrix(
#'     data = c(
#'       -0.20, 0.05,
#'       0.03, -0.15
#'     ),
#'     nrow = 2
#'   )
#' )
#' psi <- matrix(
#'   data = c(
#'     2.54, 0.19,
#'     0.19, 2.97
#'   ),
#'   nrow = 2
#' )
#' psi_l <- t(x = chol(x = psi))
#' VAR2SVAR(
#'   alpha = alpha,
#'   beta = beta,
#'   psi_l = psi_l,
#'   delta_t = 1.0
#' )
#'
#' @seealso [SVAR2VAR()], [VAR2CTVAR()]
#' @family Parameter Transformation Functions
#' @keywords approxCTVAR transformation var svar
#' @export
VAR2SVAR <- function(alpha,
                     beta,
                     psi_l,
                     delta_t = 1.0) {
  tol <- sqrt(x = .Machine$double.eps)
  if (is.matrix(x = alpha)) {
    dim(x = alpha) <- NULL
  }
  stopifnot(
    "`alpha` must be a vector." = is.null(x = dim(x = alpha)),
    "`alpha` must be numeric." = is.numeric(x = alpha),
    "`alpha` must contain only finite values." = all(is.finite(x = alpha)),
    "`beta` must be a list." = is.list(x = beta),
    "`beta` must have positive length." = length(x = beta) > 0L,
    "`beta` must be a list of matrices." = all(
      vapply(
        X = beta,
        FUN = is.matrix,
        FUN.VALUE = logical(length = 1)
      )
    ),
    "`beta` must be a list of numeric matrices." = all(
      vapply(
        X = beta,
        FUN = is.numeric,
        FUN.VALUE = logical(length = 1)
      )
    ),
    "`beta` must contain only finite values." = all(
      vapply(
        X = beta,
        FUN = function(x) {
          all(is.finite(x = x))
        },
        FUN.VALUE = logical(length = 1)
      )
    ),
    "`psi_l` must be a matrix." = is.matrix(x = psi_l),
    "`psi_l` must be numeric." = is.numeric(x = psi_l),
    "`psi_l` must contain only finite values." = all(is.finite(x = psi_l)),
    "`delta_t` must be numeric." = is.numeric(x = delta_t),
    "`delta_t` must have length 1." = length(x = delta_t) == 1L,
    "`delta_t` must be finite." = is.finite(x = delta_t),
    "`delta_t` must be positive." = delta_t > 0.0
  )
  q <- nrow(x = beta[[1]])
  stopifnot(
    "`beta[[1]]` must have positive dimensions." = q > 0L,
    "`beta[[1]]` must be square." = nrow(x = beta[[1]]) == ncol(x = beta[[1]]),
    "`alpha` must have length equal to the number of VAR variables." =
      length(x = alpha) == q,
    "All matrices in `beta` must have the same square dimensions." = all(
      vapply(
        X = beta,
        FUN = function(x) {
          identical(
            x = dim(x = x),
            y = c(q, q)
          )
        },
        FUN.VALUE = logical(length = 1)
      )
    )
  )
  stopifnot(
    "`psi_l` must have dimensions compatible with `alpha` and `beta`." =
      identical(
        x = dim(x = psi_l),
        y = c(q, q)
      ),
    "`psi_l` must be lower triangular." = all(
      abs(x = psi_l[upper.tri(x = psi_l)]) <= tol
    ),
    "`psi_l` must have non-negative diagonal values." = all(
      diag(x = psi_l) >= -tol
    )
  )
  beta_p <- beta[[length(x = beta)]]
  stopifnot(
    "`beta[[length(beta)]]` must be nonsingular." =
      qr(
        x = beta_p,
        tol = tol
      )$rank == q
  )
  .VAR2SVAR(
    alpha = alpha,
    beta = beta,
    psi_l = psi_l,
    delta_t = delta_t
  )
}
