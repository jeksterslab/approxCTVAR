#' Convert CTVAR Parameters to SVAR Parameters
#'
#' This function converts continuous-time vector autoregressive (CTVAR)
#' parameters to structural vector autoregressive (SVAR) parameters
#' using a backward finite-difference approximation based on the
#' CTVAR to SVAR transformation in Table 1, block B,
#' of Chow et al. (2023).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param delta_t Positive finite numeric scalar.
#'   Sampling interval \eqn{\Delta t}.
#' @param iota Numeric vector of length \eqn{q}.
#'   Constant term entering the highest derivative of the CTVAR model.
#' @param phi List of length \eqn{p}.
#'   Numeric \eqn{q \times q} matrices containing the CTVAR derivative
#'   coefficient matrices \eqn{\boldsymbol{S}_{0}, \ldots,
#'   \boldsymbol{S}_{p - 1}}, in increasing derivative order.
#' @param sigma_l Numeric \eqn{q \times q} matrix.
#'   Lower triangular factor of the continuous-time diffusion covariance:
#'   `sigma_l %*% t(sigma_l)`. Noise enters the highest derivative.
#'   For a positive-definite covariance matrix `sigma`, use `t(chol(sigma))`.
#'   Zero and positive-semidefinite covariances are allowed.
#'
#' @details
#' All inputs must contain finite values and have compatible dimensions.
#'
#' Let \eqn{p} be the highest derivative order of the CTVAR model
#' and the corresponding SVAR order. The CTVAR coefficient matrices
#' are stored in `phi` as \eqn{\boldsymbol{S}_{0}, \ldots,
#' \boldsymbol{S}_{p - 1}}. The implied highest-order coefficient matrix
#' is
#' \deqn{
#'   \boldsymbol{S}_{p} = -\boldsymbol{I} .
#' }
#'
#' Following Table 1, block B, of Chow et al. (2023), the
#' contemporaneous SVAR matrix is
#' \deqn{
#'   \boldsymbol{\beta}_{0}^{\ast}
#'   = \boldsymbol{I} + \sum_{m = 0}^{p}
#'     \boldsymbol{S}_{m} \Delta t^{-m} .
#' }
#'
#' The SVAR lag matrices are
#' \deqn{
#'   \boldsymbol{\beta}_{j}^{\ast}
#'   = \left( -1 \right)^{j}
#'     \sum_{m = j}^{p}
#'     {m \choose j}
#'     \boldsymbol{S}_{m} \Delta t^{-m},
#'   \quad j = 1, \ldots, p .
#' }
#'
#' The SVAR intercept is
#' \deqn{
#'   \boldsymbol{\alpha}^{\ast} = \boldsymbol{\iota} .
#' }
#'
#' The SVAR innovation covariance matrix is
#' \deqn{
#'   \boldsymbol{\Psi}^{\ast}
#'   = \left( \boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast} \right)
#'     \boldsymbol{\Psi}(\Delta t)
#'     \left( \boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast} \right)^{\prime} .
#' }
#'
#' Here \eqn{\Psi(\Delta t)} is accumulated diffusion covariance from
#' Equation (5), projected onto the observed variables for higher orders.
#' Coefficients use a backward finite difference, not exact discretization.
#' The intercept follows that difference equation: \eqn{\alpha^*=\iota}.
#' See [simStateSpace::CTVAR2SSM()] for exact sampling of the derivative state.
#'
#' @return Returns a list of structural vector autoregressive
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
#'   _Handbook of structural equation modeling_ (2nd ed.).
#'   The Guilford Press.
#'
#' @examples
#' # Example 1: CTVAR(1) to SVAR(1)
#' iota <- c(0.32, 0.23)
#' phi <- list(
#'   matrix(
#'     data = c(
#'       -0.10, 0.05,
#'       0.05, -0.10
#'     ),
#'     nrow = 2
#'   )
#' )
#' sigma <- matrix(
#'   data = c(
#'     2.79, 0.06,
#'     0.06, 3.27
#'   ),
#'   nrow = 2
#' )
#' sigma_l <- t(x = chol(x = sigma))
#' CTVAR2SVAR(
#'   iota = iota,
#'   phi = phi,
#'   sigma_l = sigma_l,
#'   delta_t = 1.0
#' )
#'
#' # Example 2: CTVAR(2) to SVAR(2)
#' iota <- c(0.32, 0.23)
#' phi <- list(
#'   matrix(
#'     data = c(
#'       -0.10, 0.05,
#'       0.05, -0.10
#'     ),
#'     nrow = 2
#'   ),
#'   matrix(
#'     data = c(
#'       -0.30, 0.02,
#'       0.02, -0.30
#'     ),
#'     nrow = 2
#'   )
#' )
#' sigma <- matrix(
#'   data = c(
#'     2.79, 0.06,
#'     0.06, 3.27
#'   ),
#'   nrow = 2
#' )
#' sigma_l <- t(x = chol(x = sigma))
#' CTVAR2SVAR(
#'   iota = iota,
#'   phi = phi,
#'   sigma_l = sigma_l,
#'   delta_t = 1.0
#' )
#'
#' @seealso [SVAR2CTVAR()], [CTVAR2VAR()], [simStateSpace::CTVAR2SSM()]
#' @family Parameter Transformation Functions
#' @keywords approxCTVAR transformation ctvar svar
#' @export
CTVAR2SVAR <- function(iota,
                       phi,
                       sigma_l,
                       delta_t = 1) {
  .CheckCTVAR(
    iota = iota,
    phi = phi,
    sigma_l = sigma_l,
    delta_t = delta_t
  )
  .CTVAR2SVAR(
    iota = c(iota),
    phi = phi,
    sigma_l = sigma_l,
    delta_t = delta_t
  )
}
