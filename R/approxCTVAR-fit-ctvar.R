#' Continuous-Time Parameters and Their Uncertainty from a Fitted VAR(1)
#'
#' This function converts the transition matrix
#' \eqn{\boldsymbol{\beta}} and the innovation covariance matrix
#' \eqn{\boldsymbol{\Psi}} of a fitted first-order vector autoregressive
#' model, observed at the interval \eqn{\Delta t}, to continuous-time
#' parameters, by an exact and an approximate route, and quantifies the
#' uncertainty of every transformed quantity with the delta method,
#' a Monte Carlo method, or bootstrap estimates.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param object A fitted model with `coef()` and `vcov()` methods,
#'   for example a fitted `dynr` model (`dynrCook`) or a fitted
#'   `OpenMx` model (`MxModel`),
#'   or a list with the elements `coef`
#'   (named numeric vector of estimates)
#'   and `vcov` (their sampling covariance matrix, with matching names).
#' @param beta Character \eqn{q \times q} matrix.
#'   Parameter names of \eqn{\boldsymbol{\beta}}
#'   (row: outcome; column: predictor), as in `names(coef(object))`.
#'   `NA` fixes an element at zero.
#'   The dimnames, if any, name the variables.
#' @param psi Character \eqn{q \times q} matrix.
#'   Parameter names of \eqn{\boldsymbol{\Psi}};
#'   only the lower triangle, diagonal included, is read.
#'   `NA` fixes an element at zero.
#' @param delta_t Positive finite numeric scalar.
#'   Sampling interval \eqn{\Delta t} of the fitted model.
#' @param intervals Numeric vector of positive intervals \eqn{h}
#'   at which \eqn{\boldsymbol{\beta}(h)} and
#'   \eqn{\boldsymbol{\Psi}(h)} are computed.
#' @param method Character string.
#'   `"delta"` (delta method),
#'   `"mc"` (Monte Carlo method),
#'   or `"boot"` (bootstrap estimates given in `boot`).
#' @param R Positive integer.
#'   Number of Monte Carlo draws (`method = "mc"`).
#' @param boot Numeric matrix of bootstrap estimates
#'   (`method = "boot"`), one row per replicate,
#'   with columns named as `coef(object)`.
#' @param seed Optional integer.
#'   Random seed for `method = "mc"`.
#'
#' @details
#' Both routes take \eqn{\boldsymbol{\beta}} and
#' \eqn{\boldsymbol{\Psi}} at the interval \eqn{\Delta t}.
#'
#' The exact route ([simStateSpace::SSM2LinSDE()]) gives the drift
#' \eqn{
#'   \boldsymbol{\Phi} = \log \left( \boldsymbol{\beta} \right) / \Delta t
#' }
#' and the diffusion \eqn{\boldsymbol{\Sigma}} from the exact integral,
#' and \eqn{
#'   \boldsymbol{\beta} \left( h \right)
#'   = \exp \left( \boldsymbol{\Phi} h \right)
#' } ([simStateSpace::LinSDE2SSM()]).
#'
#' The approximate route of Chow et al. (2023) ([VAR2CTVAR()]) gives
#' \eqn{
#'   \boldsymbol{\Phi}
#'   = \left( \boldsymbol{I} - \boldsymbol{\beta}^{-1} \right) / \Delta t
#' }
#' (backward finite difference),
#' and \eqn{
#'   \boldsymbol{\beta} \left( h \right)
#'   = \left( \boldsymbol{I} - h \boldsymbol{\Phi} \right)^{-1}
#' } ([CTVAR2VAR()]).
#'
#' For each route the function returns
#' the drift (`drift`, all elements),
#' the diffusion (`diffusion`, lower triangle),
#' \eqn{\boldsymbol{\beta}(h)} (`beta`) and
#' \eqn{\boldsymbol{\Psi}(h)} (`psi`, lower triangle)
#' at each interval in `intervals`,
#' and the stationary covariance matrix
#' (`stationary`, lower triangle),
#' the solution of
#' \eqn{
#'   \boldsymbol{\Phi} \boldsymbol{P}
#'   + \boldsymbol{P} \boldsymbol{\Phi}^{\prime}
#'   + \boldsymbol{\Sigma} = \boldsymbol{0}
#' }.
#'
#' The parameter estimates and their sampling covariance matrix are read
#' with `coef()` and `vcov()`, so the parameters must be on the
#' covariance scale there (as in `dynr` and `OpenMx`).
#'
#' Uncertainty:
#' - `"delta"`: the sampling covariance matrix is
#'   \eqn{\boldsymbol{J} \boldsymbol{V} \boldsymbol{J}^{\prime}},
#'   where \eqn{\boldsymbol{V}} is the sampling covariance matrix of the
#'   elements of \eqn{\boldsymbol{\beta}} and \eqn{\boldsymbol{\Psi}}
#'   and \eqn{\boldsymbol{J}} is the numerical Jacobian
#'   ([numDeriv::jacobian()]) of the full map;
#'   intervals are normal-theory intervals.
#' - `"mc"`: `R` draws from the multivariate normal distribution
#'   of the estimates, each transformed;
#'   percentile intervals.
#' - `"boot"`: the bootstrap estimates in `boot`, each transformed;
#'   percentile intervals.
#'
#' A draw fails, for one route, at the first stage that fails:
#' `psi` (\eqn{\boldsymbol{\Psi}} is not positive definite),
#' `real_log` (no real matrix logarithm of \eqn{\boldsymbol{\beta}}),
#' `singular` (\eqn{\boldsymbol{\beta}} is singular),
#' `diffusion` (no positive semidefinite diffusion),
#' `other` (any other error),
#' or `stability` (the drift has an eigenvalue with a nonnegative real part,
#' so the stationary covariance does not exist).
#' A failed draw is dropped from the summaries of that route;
#' the counts are in `failures`.
#'
#' @return Returns an object of class `fitctvar`,
#' a list with the elements:
#' \describe{
#'   \item{call}{Function call.}
#'   \item{args}{List of the arguments.}
#'   \item{fun}{Function name.}
#'   \item{theta}{Estimates of the elements of
#'     \eqn{\boldsymbol{\beta}} and \eqn{\boldsymbol{\Psi}}.}
#'   \item{vcov_theta}{Their sampling covariance matrix.}
#'   \item{key}{Data frame describing each transformed quantity:
#'     `name`, `route`, `quantity`, `interval`, `row`, `col`.}
#'   \item{est}{Named vector of the transformed quantities.}
#'   \item{vcov}{Their sampling covariance matrix.}
#'   \item{jacobian}{Jacobian matrix (`"delta"`), or `NULL`.}
#'   \item{draws}{Matrix of the transformed draws (`"mc"`, `"boot"`),
#'     with `NA` rows for the failed draws of each route, or `NULL`.}
#'   \item{failures}{Data frame of failure counts
#'     by `route` and `stage` (draws), or `NULL`.}
#'   \item{admissibility}{List, per route, at the estimates:
#'     `stage` (`NA` when admissible), `message`,
#'     `eigen_drift`, `stable`, and `eigen_diffusion`.}
#' }
#'
#' @references
#'   Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
#'   Continuous-time dynamic models: Connections to structural equation models
#'   and other discrete-time models.
#'   In R. H. Hoyle (Ed.),
#'   _Handbook of structural equation modeling_ (2nd ed.). The Guilford Press.
#'
#' @examples
#' # Estimates of a daily VAR(1) with two variables
#' # and their sampling covariance matrix,
#' # as coef() and vcov() of a fitted model give them.
#' vars <- c("x", "y")
#' beta <- matrix(
#'   data = c("beta_1_1", "beta_2_1", "beta_1_2", "beta_2_2"),
#'   nrow = 2,
#'   dimnames = list(vars, vars)
#' )
#' psi <- matrix(
#'   data = c("psi_1_1", "psi_2_1", NA, "psi_2_2"),
#'   nrow = 2,
#'   dimnames = list(vars, vars)
#' )
#' est <- c(
#'   beta_1_1 = 0.6, beta_2_1 = 0.2, beta_1_2 = 0.1, beta_2_2 = 0.5,
#'   psi_1_1 = 0.3, psi_2_1 = 0.05, psi_2_2 = 0.4
#' )
#' vcov_est <- diag(x = 0.001, nrow = 7)
#' dimnames(vcov_est) <- list(names(est), names(est))
#' fit <- list(coef = est, vcov = vcov_est)
#'
#' out <- FitCTVAR(
#'   object = fit,
#'   beta = beta,
#'   psi = psi,
#'   delta_t = 1,
#'   intervals = c(0.5, 1, 2)
#' )
#' print(out)
#' head(summary(out))
#' confint(out, parm = "exact:drift[x,x]")
#'
#' \donttest{
#' # Monte Carlo method
#' out_mc <- FitCTVAR(
#'   object = fit,
#'   beta = beta,
#'   psi = psi,
#'   delta_t = 1,
#'   intervals = c(0.5, 1, 2),
#'   method = "mc",
#'   R = 1000L,
#'   seed = 42
#' )
#' out_mc$failures
#' }
#'
#' @family Uncertainty Functions
#' @keywords approxCTVAR uncertainty var ctvar
#' @export
FitCTVAR <- function(object,
                     beta,
                     psi,
                     delta_t = 1,
                     intervals = delta_t,
                     method = c("delta", "mc", "boot"),
                     R = 5000L,
                     boot = NULL,
                     seed = NULL) {
  method <- match.arg(arg = method)
  params <- .FitCTVARParams(object = object)
  .CheckFitCTVAR(
    est = params$est,
    vcov = params$vcov,
    beta = beta,
    psi = psi,
    delta_t = delta_t,
    intervals = intervals,
    method = method,
    R = R,
    boot = boot
  )
  vars <- .FitCTVARVars(beta = beta)
  lower <- lower.tri(x = psi, diag = TRUE)
  theta_names <- unique(
    x = c(
      beta[!is.na(x = beta)],
      psi[lower & !is.na(x = psi)]
    )
  )
  theta <- params$est[theta_names]
  vcov_theta <- params$vcov[theta_names, theta_names, drop = FALSE]
  key <- .FitCTVARKey(
    vars = vars,
    intervals = intervals
  )
  Map <- function(x) {
    .FitCTVARMap(
      theta = x,
      beta = beta,
      psi = psi,
      delta_t = delta_t,
      intervals = intervals,
      key = key
    )
  }
  point <- Map(x = theta)
  for (route in names(x = point$admissibility)) {
    if (!is.na(x = point$admissibility[[route]]$stage)) {
      warning(
        "The ",
        route,
        " route is not admissible at the estimates (",
        point$admissibility[[route]]$stage,
        "): ",
        point$admissibility[[route]]$message
      )
    }
  }
  jacobian <- NULL
  draws <- NULL
  failures <- NULL
  if (method == "delta") {
    jacobian <- .FitCTVARJacobian(
      theta = theta,
      Map = Map
    )
    vcov_est <- jacobian %*% vcov_theta %*% t(x = jacobian)
  } else {
    if (method == "mc") {
      if (!is.null(x = seed)) {
        set.seed(seed = seed)
      }
      thetas <- .MVNDraws(
        n = R,
        mu = theta,
        sigma = vcov_theta
      )
    } else {
      thetas <- boot[, theta_names, drop = FALSE]
    }
    sims <- .FitCTVARDraws(
      thetas = thetas,
      Map = Map,
      key = key
    )
    draws <- sims$draws
    failures <- sims$failures
    vcov_est <- stats::cov(
      x = draws,
      use = "pairwise.complete.obs"
    )
  }
  dimnames(x = vcov_est) <- list(key$name, key$name)
  out <- list(
    call = match.call(),
    args = list(
      beta = beta,
      psi = psi,
      delta_t = delta_t,
      intervals = intervals,
      method = method,
      R = R,
      seed = seed
    ),
    fun = "FitCTVAR",
    theta = theta,
    vcov_theta = vcov_theta,
    key = key,
    est = point$est,
    vcov = vcov_est,
    jacobian = jacobian,
    draws = draws,
    failures = failures,
    admissibility = point$admissibility
  )
  class(x = out) <- c(
    "fitctvar",
    class(x = out)
  )
  out
}
