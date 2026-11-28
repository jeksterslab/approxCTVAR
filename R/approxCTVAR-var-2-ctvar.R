#' Convert VAR Parameters to CTVAR Parameters
#'
#' This function converts vector autoregressive (VAR) parameters
#' to continuous-time vector autoregressive (CTVAR) parameters
#' using the VAR to SVAR transformation in Table 1, block D,
#' and the SVAR to CTVAR transformation in Table 1, block C,
#' of Chow et al. (2023).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param alpha Numeric vector of length \eqn{q}.
#'   VAR intercept vector.
#' @param beta List of length \eqn{p}.
#'   Numeric \eqn{q \times q} VAR lag matrices, in lag order.
#' @param psi_l Numeric \eqn{q \times q} matrix.
#'   Lower triangular factor of the VAR innovation covariance matrix.
#' @param delta_t Positive finite numeric scalar.
#'   Sampling interval \eqn{\Delta t}.
#'
#' @details
#' The coefficient mapping uses a backward finite-difference approximation.
#' For an exact first-order state space conversion,
#' see [simStateSpace::SSM2LinSDE()].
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
#' The SVAR to CTVAR transformation solves for the CTVAR derivative
#' coefficient matrices
#' \eqn{\boldsymbol{S}_{0}, \ldots, \boldsymbol{S}_{p - 1}} using
#' \deqn{
#'   \boldsymbol{\beta}_{0}^{\ast}
#'   = \boldsymbol{I} + \sum_{m = 0}^{p}
#'     \boldsymbol{S}_{m} \Delta t^{-m}
#' }
#' and
#' \deqn{
#'   \boldsymbol{\beta}_{j}^{\ast}
#'   = \left( -1 \right)^{j}
#'     \sum_{m = j}^{p}
#'     {m \choose j}
#'     \boldsymbol{S}_{m} \Delta t^{-m},
#'   \quad j = 1, \ldots, p,
#' }
#' where \eqn{\boldsymbol{S}_{p} = -\boldsymbol{I}}.
#'
#' The returned `phi` is a list containing the CTVAR derivative
#' coefficient matrices. `phi[[1]]` is
#' \eqn{\boldsymbol{S}_{0}}, `phi[[2]]` is \eqn{\boldsymbol{S}_{1}}, and
#' `phi[[p]]` is \eqn{\boldsymbol{S}_{p - 1}}. The implied matrix
#' \eqn{\boldsymbol{S}_{p} = -\boldsymbol{I}} is not returned.
#'
#' For a first-order CTVAR model, `phi[[1]]` is
#' \eqn{\boldsymbol{S}_{0}}, the continuous-time drift matrix.
#'
#' Table 1C recovers interval covariance \eqn{\Psi(\Delta t)}, returned
#' as `psi_l`. The continuous-time diffusion factor `sigma_l` is recovered
#' by inverting Equation (5) for the derivative companion drift, with noise
#' entering the highest derivative. This extra inversion extends Table 1C.
#' Inputs with no unique positive-semidefinite diffusion are rejected.
#'
#' `sigma_l` is continuous-time diffusion; `psi_l` is interval noise.
#'
#' @return Returns a list of CTVAR model parameters:
#'   - `iota`: Numeric vector.
#'     Constant term for the CTVAR dynamic model.
#'   - `phi`: List.
#'     A list of numeric matrices containing the CTVAR derivative
#'     coefficient matrices \eqn{\boldsymbol{S}_{0}, \ldots,
#'     \boldsymbol{S}_{p - 1}}.
#'   - `psi_l`: Numeric matrix.
#'     Lower triangular factor of the interval innovation covariance
#'     \eqn{\boldsymbol{\Psi}(\Delta t)}.
#'   - `sigma_l`: Numeric matrix.
#'     Lower triangular factor of the continuous-time diffusion covariance
#'     entering the highest derivative.
#'
#' @references
#'   Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
#'   Continuous-time dynamic models: Connections to structural equation models
#'   and other discrete-time models.
#'   In R. H. Hoyle (Ed.),
#'   _Handbook of structural equation modeling_ (2nd ed.). The Guilford Press.
#'
#' @examples
#' # Example 1: VAR(1) to CTVAR(1)
#' alpha <- c(0.20, -0.10)
#'
#' beta <- list(
#'   matrix(
#'     data = c(
#'       0.90, 0.05,
#'       0.05, 0.90
#'     ),
#'     nrow = 2
#'   )
#' )
#'
#' psi <- matrix(
#'   data = c(
#'     1.00, 0.20,
#'     0.20, 0.80
#'   ),
#'   nrow = 2
#' )
#'
#' psi_l <- t(x = chol(x = psi))
#'
#' VAR2CTVAR(
#'   alpha = alpha,
#'   beta = beta,
#'   psi_l = psi_l,
#'   delta_t = 1.0
#' )
#'
#' # For a first-order CTVAR, phi[[1]] is S_0,
#' # the continuous-time drift matrix.
#'
#' # Example 2: VAR(2) to CTVAR(2)
#' alpha <- c(0.10, 0.05)
#'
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
#'
#' psi <- matrix(
#'   data = c(
#'     0.70, 0.10,
#'     0.10, 0.60
#'   ),
#'   nrow = 2
#' )
#'
#' psi_l <- t(x = chol(x = psi))
#'
#' VAR2CTVAR(
#'   alpha = alpha,
#'   beta = beta,
#'   psi_l = psi_l,
#'   delta_t = 1.0
#' )
#'
#' # For a CTVAR(2), phi is a list with S_0 and S_1.
#'
#' # Example 3: VAR(2) with zero intercept and zero innovation covariance
#' alpha <- c(0.00, 0.00)
#'
#' beta <- list(
#'   matrix(
#'     data = c(
#'       0.40, 0.05,
#'       0.02, 0.30
#'     ),
#'     nrow = 2
#'   ),
#'   matrix(
#'     data = c(
#'       -0.25, 0.04,
#'       0.01, -0.20
#'     ),
#'     nrow = 2
#'   )
#' )
#'
#' psi_l <- matrix(
#'   data = 0.0,
#'   nrow = 2,
#'   ncol = 2
#' )
#'
#' VAR2CTVAR(
#'   alpha = alpha,
#'   beta = beta,
#'   psi_l = psi_l,
#'   delta_t = 1.0
#' )
#'
#' @seealso [VAR2SVAR()], [SVAR2CTVAR()], [CTVAR2VAR()],
#'   [simStateSpace::SSM2LinSDE()]
#' @family Parameter Transformation Functions
#' @keywords approxCTVAR transformation var ctvar
#' @export
VAR2CTVAR <- function(alpha,
                      beta,
                      psi_l,
                      delta_t = 1) {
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
  .VAR2CTVAR(
    alpha = alpha,
    beta = beta,
    psi_l = psi_l,
    delta_t = delta_t
  )
}
