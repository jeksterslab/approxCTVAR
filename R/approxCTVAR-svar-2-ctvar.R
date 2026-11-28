#' Convert SVAR Parameters to CTVAR Parameters
#'
#' This function converts structural vector autoregressive (SVAR)
#' parameters to continuous-time vector autoregressive (CTVAR)
#' parameters using the SVAR to CTVAR transformation
#' in Table 1, block C, of Chow et al. (2023).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param delta_t Positive finite numeric scalar.
#'   Sampling interval \eqn{\Delta t}.
#' @param alpha_star Numeric vector of length \eqn{q}.
#'   SVAR intercept vector
#'   \eqn{\boldsymbol{\alpha}^{\ast}}.
#' @param beta_0_star Numeric \eqn{q \times q} matrix.
#'   Contemporaneous SVAR matrix
#'   \eqn{\boldsymbol{\beta}_{0}^{\ast}}.
#' @param beta_star List of length \eqn{p}.
#'   Numeric \eqn{q \times q} SVAR lag matrices, in lag order,
#'   \eqn{\boldsymbol{\beta}_{1}^{\ast}, \ldots,
#'   \boldsymbol{\beta}_{p}^{\ast}}.
#' @param psi_star_l Numeric \eqn{q \times q} matrix.
#'   Lower triangular factor of the SVAR innovation covariance matrix:
#'   `psi_star_l %*% t(psi_star_l)`. For a positive-definite covariance
#'   matrix `psi_star`, use `t(chol(psi_star))`.
#'   Zero and positive-semidefinite covariances are allowed.
#'
#' @details
#' The coefficient mapping uses a backward finite-difference approximation.
#' For an exact first-order state space conversion,
#' see [simStateSpace::SSM2LinSDE()].
#'
#' Let \eqn{p} be the highest derivative order of the CTVAR model
#' and the corresponding SVAR order. The SVAR to CTVAR transformation
#' solves for the CTVAR derivative coefficient matrices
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
#' The final SVAR lag matrix must equal
#' \eqn{(-1)^{p + 1} \Delta t^{-p} \boldsymbol{I}}, and
#' \eqn{\boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast}} must be nonsingular.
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
#' # Example 1: SVAR(1) to CTVAR(1)
#' alpha_star <- c(0.32, 0.23)
#' beta_0_star <- matrix(
#'   data = c(
#'     -0.10, 0.05,
#'     0.05, -0.10
#'   ),
#'   nrow = 2,
#'   ncol = 2
#' )
#' beta_star <- list(
#'   matrix(
#'     data = c(
#'       1.0, 0.0,
#'       0.0, 1.0
#'     ),
#'     nrow = 2,
#'     ncol = 2
#'   )
#' )
#' psi_star <- matrix(
#'   data = c(
#'     3.06, -0.08,
#'     -0.08, 3.58
#'   ),
#'   nrow = 2,
#'   ncol = 2
#' )
#' psi_star_l <- t(x = chol(x = psi_star))
#' SVAR2CTVAR(
#'   alpha_star = alpha_star,
#'   beta_0_star = beta_0_star,
#'   beta_star = beta_star,
#'   psi_star_l = psi_star_l,
#'   delta_t = 1.0
#' )
#'
#' # For a first-order CTVAR, phi[[1]] is S_0,
#' # the continuous-time drift matrix.
#'
#' # Example 2: SVAR(2) to CTVAR(2)
#' alpha <- c(0.10, 0.05)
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
#'     0.70, 0.10,
#'     0.10, 0.60
#'   ),
#'   nrow = 2
#' )
#' psi_l <- t(x = chol(x = psi))
#'
#' svar <- VAR2SVAR(
#'   alpha = alpha,
#'   beta = beta,
#'   psi_l = psi_l,
#'   delta_t = 1.0
#' )
#' SVAR2CTVAR(
#'   alpha_star = svar$alpha_star,
#'   beta_0_star = svar$beta_0_star,
#'   beta_star = svar$beta_star,
#'   psi_star_l = svar$psi_star_l,
#'   delta_t = 1.0
#' )
#'
#' @seealso [VAR2CTVAR()], [CTVAR2SVAR()], [simStateSpace::SSM2LinSDE()]
#' @family Parameter Transformation Functions
#' @keywords approxCTVAR transformation svar ctvar
#' @export
SVAR2CTVAR <- function(alpha_star,
                       beta_0_star,
                       beta_star,
                       psi_star_l,
                       delta_t = 1) {
  tol <- sqrt(x = .Machine$double.eps)
  if (is.matrix(x = alpha_star)) {
    dim(x = alpha_star) <- NULL
  }
  stopifnot(
    "`alpha_star` must be a vector." = is.null(x = dim(x = alpha_star)),
    "`alpha_star` must be numeric." = is.numeric(x = alpha_star),
    "`alpha_star` must contain only finite values." = all(
      is.finite(x = alpha_star)
    ),
    "`beta_0_star` must be a matrix." = is.matrix(x = beta_0_star),
    "`beta_0_star` must be numeric." = is.numeric(x = beta_0_star),
    "`beta_0_star` must contain only finite values." = all(
      is.finite(x = beta_0_star)
    ),
    "`beta_star` must be a list." = is.list(x = beta_star),
    "`beta_star` must have positive length." = length(x = beta_star) > 0L,
    "`beta_star` must be a list of matrices." = all(
      vapply(
        X = beta_star,
        FUN = is.matrix,
        FUN.VALUE = logical(length = 1)
      )
    ),
    "`beta_star` must be a list of numeric matrices." = all(
      vapply(
        X = beta_star,
        FUN = is.numeric,
        FUN.VALUE = logical(length = 1)
      )
    ),
    "`beta_star` must contain only finite values." = all(
      vapply(
        X = beta_star,
        FUN = function(x) {
          all(is.finite(x = x))
        },
        FUN.VALUE = logical(length = 1)
      )
    ),
    "`psi_star_l` must be a matrix." = is.matrix(x = psi_star_l),
    "`psi_star_l` must be numeric." = is.numeric(x = psi_star_l),
    "`psi_star_l` must contain only finite values." = all(
      is.finite(x = psi_star_l)
    ),
    "`delta_t` must be numeric." = is.numeric(x = delta_t),
    "`delta_t` must have length 1." = length(x = delta_t) == 1L,
    "`delta_t` must be finite." = is.finite(x = delta_t),
    "`delta_t` must be positive." = delta_t > 0.0
  )
  q <- nrow(x = beta_0_star)
  stopifnot(
    "`beta_0_star` must have positive dimensions." = q > 0L,
    "`beta_0_star` must be square." = nrow(x = beta_0_star) ==
      ncol(x = beta_0_star),
    "`alpha_star` must have length equal to the number of SVAR variables." =
      length(x = alpha_star) == q,
    "All matrices in `beta_star` must have the same square dimensions." = all(
      vapply(
        X = beta_star,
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
    "`psi_star_l` must have dimensions compatible with inputs." =
      identical(
        x = dim(x = psi_star_l),
        y = c(q, q)
      ),
    "`psi_star_l` must be lower triangular." = all(
      abs(x = psi_star_l[upper.tri(x = psi_star_l)]) <= tol
    ),
    "`psi_star_l` must have non-negative diagonal values." = all(
      diag(x = psi_star_l) >= -tol
    )
  )
  m <- diag(x = q) - beta_0_star
  stopifnot(
    "`diag(q) - beta_0_star` must be nonsingular." =
      qr(
        x = m,
        tol = tol
      )$rank == q
  )
  derivative_order <- length(x = beta_star)
  sign <- if ((derivative_order + 1L) %% 2L == 0L) {
    1.0
  } else {
    -1.0
  }
  beta_p_star <- beta_star[[derivative_order]]
  beta_p_star_target <- sign *
    delta_t^(-1.0 * derivative_order) *
    diag(x = q)
  stopifnot(
    "`beta_star[[length(beta_star)]]` must equal the implied matrix." =
      isTRUE(
        x = all.equal(
          target = beta_p_star_target,
          current = beta_p_star,
          tolerance = tol
        )
      )
  )
  .SVAR2CTVAR(
    alpha_star = alpha_star,
    beta_0_star = beta_0_star,
    beta_star = beta_star,
    psi_star_l = psi_star_l,
    delta_t = delta_t
  )
}
