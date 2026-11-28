#' Convert CTVAR Parameters to VAR Parameters
#'
#' This function converts continuous-time vector autoregressive (CTVAR)
#' parameters to reduced-form vector autoregressive (VAR) parameters
#' using a backward finite-difference approximation.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inheritParams CTVAR2SVAR
#'
#' @details
#' The transformation combines [CTVAR2SVAR()] (Table 1, block B, of
#' Chow et al., 2023) with [SVAR2VAR()] (Equation 17).
#' Coefficients and intercept follow the finite-difference approximation;
#' the innovation covariance follows Equation (22).
#'
#' With the CTVAR coefficient matrices
#' \eqn{\boldsymbol{S}_{0}, \ldots, \boldsymbol{S}_{p - 1}} in `phi`
#' and \eqn{\boldsymbol{S}_{p} = -\boldsymbol{I}},
#' let
#' \deqn{
#'   \boldsymbol{M}
#'   = \boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast}
#'   = \Delta t^{-p} \boldsymbol{I}
#'     - \sum_{m = 0}^{p - 1} \boldsymbol{S}_{m} \Delta t^{-m} .
#' }
#'
#' The VAR(\eqn{p}) model
#' \deqn{
#'   \boldsymbol{y}_{t}
#'   = \boldsymbol{\alpha}
#'   + \sum_{j = 1}^{p} \boldsymbol{\beta}_{j} \boldsymbol{y}_{t - j}
#'   + \boldsymbol{\varepsilon}_{t},
#'   \quad
#'   \boldsymbol{\varepsilon}_{t}
#'   \sim \mathcal{N} \left( \boldsymbol{0}, \boldsymbol{\Psi} \right)
#' }
#' has the intercept
#' \deqn{
#'   \boldsymbol{\alpha} = \boldsymbol{M}^{-1} \boldsymbol{\iota},
#' }
#' the lag matrices
#' \deqn{
#'   \boldsymbol{\beta}_{j}
#'   = \left( -1 \right)^{j}
#'     \boldsymbol{M}^{-1}
#'     \sum_{m = j}^{p}
#'     {m \choose j}
#'     \boldsymbol{S}_{m} \Delta t^{-m},
#'   \quad j = 1, \ldots, p,
#' }
#' and the innovation covariance matrix
#' \deqn{
#'   \boldsymbol{\Psi} = \boldsymbol{\Psi}(\Delta t),
#' }
#' the accumulated diffusion covariance over \eqn{\Delta t}
#' (Equation 5), projected onto the observed variables for higher orders
#' and computed exactly with [simStateSpace::LinSDECovDeltaT()].
#' The matrix \eqn{\boldsymbol{M}} must be nonsingular.
#'
#' For exact sampling of the derivative state,
#' use [simStateSpace::CTVAR2SSM()].
#' For orders above one, this generally requires a state space representation.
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
#'   _Handbook of structural equation modeling_ (2nd ed.).
#'   The Guilford Press.
#'
#' @examples
#' # Example 1: CTVAR(1) to VAR(1)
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
#' CTVAR2VAR(
#'   iota = iota,
#'   phi = phi,
#'   sigma_l = sigma_l,
#'   delta_t = 1.0
#' )
#'
#' # Example 2: CTVAR(2) to VAR(2)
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
#' CTVAR2VAR(
#'   iota = iota,
#'   phi = phi,
#'   sigma_l = sigma_l,
#'   delta_t = 1.0
#' )
#'
#' @seealso [CTVAR2SVAR()], [SVAR2VAR()], [VAR2CTVAR()],
#'   [simStateSpace::CTVAR2SSM()]
#' @family Parameter Transformation Functions
#' @keywords approxCTVAR transformation ctvar var
#' @export
CTVAR2VAR <- function(iota,
                      phi,
                      sigma_l,
                      delta_t = 1) {
  .CheckCTVAR(
    iota = iota,
    phi = phi,
    sigma_l = sigma_l,
    delta_t = delta_t
  )
  .CTVAR2VAR(
    iota = c(iota),
    phi = phi,
    sigma_l = sigma_l,
    delta_t = delta_t
  )
}
