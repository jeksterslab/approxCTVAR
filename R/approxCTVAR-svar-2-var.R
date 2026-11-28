#' Convert SVAR Parameters to VAR Parameters
#'
#' This function converts structural vector autoregressive (SVAR)
#' parameters to vector autoregressive (VAR) parameters.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param alpha_star Numeric vector of length \eqn{q}.
#'   SVAR intercept vector.
#' @param beta_0_star Numeric \eqn{q \times q} matrix.
#'   Contemporaneous SVAR matrix.
#' @param beta_star List of length \eqn{p}.
#'   Numeric \eqn{q \times q} SVAR lag matrices, in lag order.
#' @param psi_star_l Numeric \eqn{q \times q} matrix.
#'   Lower triangular factor of the SVAR innovation covariance matrix.
#'
#' @details
#' The SVAR model is written as
#' \deqn{
#'   \boldsymbol{y}_{t}
#'   =
#'   \boldsymbol{\alpha}^{\ast}
#'   +
#'   \boldsymbol{\beta}_{0}^{\ast} \boldsymbol{y}_{t}
#'   +
#'   \sum_{j = 1}^{p}
#'   \boldsymbol{\beta}_{j}^{\ast} \boldsymbol{y}_{t - j}
#'   +
#'   \boldsymbol{\gamma}_{t}^{\ast}.
#' }
#'
#' Let
#' \deqn{
#'   \boldsymbol{M}
#'   =
#'   \boldsymbol{I}
#'   -
#'   \boldsymbol{\beta}_{0}^{\ast}.
#' }
#'
#' The corresponding reduced-form VAR parameters are
#' \deqn{
#'   \boldsymbol{\alpha}
#'   =
#'   \boldsymbol{M}^{-1}
#'   \boldsymbol{\alpha}^{\ast},
#' }
#' \deqn{
#'   \boldsymbol{\beta}_{j}
#'   =
#'   \boldsymbol{M}^{-1}
#'   \boldsymbol{\beta}_{j}^{\ast},
#'   \quad j = 1, \ldots, p,
#' }
#' and
#' \deqn{
#'   \boldsymbol{\Psi}
#'   =
#'   \boldsymbol{M}^{-1}
#'   \boldsymbol{\Psi}^{\ast}
#'   \boldsymbol{M}^{-\prime}.
#' }
#'
#' This transformation requires
#' \eqn{\boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast}} to be
#' nonsingular.
#'
#' @return Returns a list of VAR model parameters:
#'   - `alpha`: Numeric vector.
#'     VAR intercept vector.
#'   - `beta`: List.
#'     A list of numeric matrices containing the VAR lag matrices.
#'   - `psi_l`: Numeric matrix.
#'     Lower triangular factor of the VAR
#'     innovation covariance matrix.
#'
#' @references
#'   Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
#'   Continuous-time dynamic models: Connections to structural equation models
#'   and other discrete-time models.
#'   In R. H. Hoyle (Ed.),
#'   _Handbook of structural equation modeling_ (2nd ed.). The Guilford Press.
#'
#' @examples
#' # Example 1: SVAR(1) to VAR(1)
#' alpha_star <- c(0.31, 0.23)
#'
#' beta_0_star <- matrix(
#'   data = c(
#'     -0.10, 0.05,
#'     0.05, -0.10
#'   ),
#'   nrow = 2
#' )
#'
#' beta_star <- list(
#'   diag(x = 2)
#' )
#'
#' psi_star <- matrix(
#'   data = c(
#'     3.06, -0.08,
#'     -0.08, 3.58
#'   ),
#'   nrow = 2
#' )
#'
#' psi_star_l <- t(x = chol(x = psi_star))
#'
#' out <- SVAR2VAR(
#'   alpha_star = alpha_star,
#'   beta_0_star = beta_0_star,
#'   beta_star = beta_star,
#'   psi_star_l = psi_star_l
#' )
#'
#' out$alpha
#' out$beta
#' out$psi_l
#'
#' # Example 2: VAR(2) to SVAR(2), then back to VAR(2)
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
#' svar <- VAR2SVAR(
#'   alpha = alpha,
#'   beta = beta,
#'   psi_l = psi_l,
#'   delta_t = 1.0
#' )
#'
#' out <- SVAR2VAR(
#'   alpha_star = svar$alpha_star,
#'   beta_0_star = svar$beta_0_star,
#'   beta_star = svar$beta_star,
#'   psi_star_l = svar$psi_star_l
#' )
#'
#' out$alpha
#' out$beta
#' out$psi_l
#'
#' # Example 3: SVAR(2) with zero intercept and zero innovation covariance
#' alpha_star <- c(0.00, 0.00)
#'
#' beta_0_star <- matrix(
#'   data = c(
#'     -3.00, 0.00,
#'     0.00, -4.00
#'   ),
#'   nrow = 2
#' )
#'
#' beta_star <- list(
#'   matrix(
#'     data = c(
#'       2.00, 0.05,
#'       0.02, 2.00
#'     ),
#'     nrow = 2
#'   ),
#'   -diag(x = 2)
#' )
#'
#' psi_star_l <- matrix(
#'   data = 0.0,
#'   nrow = 2,
#'   ncol = 2
#' )
#'
#' out <- SVAR2VAR(
#'   alpha_star = alpha_star,
#'   beta_0_star = beta_0_star,
#'   beta_star = beta_star,
#'   psi_star_l = psi_star_l
#' )
#'
#' out$alpha
#' out$beta
#' out$psi_l
#'
#' @seealso [VAR2SVAR()], [SVAR2CTVAR()]
#' @family Parameter Transformation Functions
#' @keywords approxCTVAR transformation svar var
#' @export
SVAR2VAR <- function(alpha_star,
                     beta_0_star,
                     beta_star,
                     psi_star_l) {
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
    )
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
  .SVAR2VAR(
    alpha_star = alpha_star,
    beta_0_star = beta_0_star,
    beta_star = beta_star,
    psi_star_l = psi_star_l
  )
}
