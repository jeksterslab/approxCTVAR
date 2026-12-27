#' Continuous-Time Parameters and Their Uncertainty from a Fitted VAR(1)
#'
#' This function converts the transition matrix
#' \eqn{\boldsymbol{\beta}} and the innovation covariance matrix
#' \eqn{\boldsymbol{\Psi}} of a fitted first-order vector autoregressive
#' model, and optionally its intercept \eqn{\boldsymbol{\alpha}},
#' contemporaneous coefficients, and higher lags,
#' observed at the interval \eqn{\Delta t}, to continuous-time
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
#'   For a model of order \eqn{p}, a list of \eqn{p} such matrices,
#'   lag 1 to lag \eqn{p}; the dimnames of the first name the variables.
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
#' @param alpha Character vector of length \eqn{q}, or `NULL`.
#'   Parameter names of the intercept \eqn{\boldsymbol{\alpha}},
#'   in the order of the rows of `beta`.
#'   `NA` fixes an element at zero.
#'   With `NULL` (default) the intercept is not read,
#'   and `iota`, `alpha`, and `mean` are not returned.
#' @param beta_0 Character \eqn{q \times q} matrix, or `NULL`.
#'   Parameter names of the contemporaneous coefficients
#'   \eqn{\boldsymbol{\beta}_{0}^{\ast}} of a structural model
#'   (row: outcome; column: predictor).
#'   `NA` fixes an element at zero.
#'   When given, `beta`, `psi`, and `alpha` name the structural parameters
#'   \eqn{\boldsymbol{\beta}_{1}^{\ast}},
#'   \eqn{\boldsymbol{\Psi}^{\ast}}, and
#'   \eqn{\boldsymbol{\alpha}^{\ast}}.
#'   With `NULL` (default) the model is in reduced form.
#' @param jacobian Character string.
#'   How the Jacobian of `method = "delta"` is computed:
#'   `"numerical"` (default) or `"analytic"`.
#'   The analytic Jacobian is for first-order models;
#'   with a higher order the numerical one is used, with a message.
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
#' With `alpha`, the function also returns
#' the continuous-time intercept \eqn{\boldsymbol{\iota}} (`iota`),
#' the intercept at each interval, \eqn{\boldsymbol{\alpha}(h)} (`alpha`),
#' and the mean of the stationary process (`mean`),
#' \eqn{
#'   \boldsymbol{\mu}
#'   = - \boldsymbol{\Phi}^{-1} \boldsymbol{\iota}
#' }.
#' The exact route solves
#' \eqn{
#'   \boldsymbol{\alpha} \left( h \right)
#'   = \int_{0}^{h} \exp \left( \boldsymbol{\Phi} s \right)
#'   \boldsymbol{\iota} \, \mathrm{d} s
#' }
#' at \eqn{h = \Delta t} for \eqn{\boldsymbol{\iota}}
#' (Oud & Jansen, 2000; Voelkle et al., 2012).
#' The approximate route uses
#' \eqn{
#'   \boldsymbol{\alpha} \left( h \right)
#'   = h \left( \boldsymbol{I} - h \boldsymbol{\Phi} \right)^{-1}
#'   \boldsymbol{\iota}
#' }
#' (Chow et al., 2023).
#' The mean does not depend on the interval, and both routes give
#' \eqn{
#'   \boldsymbol{\mu}
#'   = \left( \boldsymbol{I} - \boldsymbol{\beta} \right)^{-1}
#'   \boldsymbol{\alpha}
#' }.
#'
#' With `beta_0`, the fitted model is the structural model
#' \eqn{
#'   \boldsymbol{y}_{t}
#'   = \boldsymbol{\alpha}^{\ast}
#'   + \boldsymbol{\beta}_{0}^{\ast} \boldsymbol{y}_{t}
#'   + \boldsymbol{\beta}_{1}^{\ast} \boldsymbol{y}_{t - \Delta t}
#'   + \boldsymbol{\epsilon}_{t}^{\ast}
#' }
#' (Luetkepohl, 2005).
#' Both routes start from its reduced form ([SVAR2VAR()]),
#' and the uncertainty of \eqn{\boldsymbol{\beta}_{0}^{\ast}} is included.
#' The approximate route also returns the structural form at each interval
#' ([CTVAR2SVAR()]): `beta_0_star`, `beta_star`,
#' and `psi_star` (lower triangle).
#' This is the normalization of Chow et al. (2023), in which
#' \eqn{
#'   \boldsymbol{\beta}_{p}^{\ast} \left( h \right)
#'   = \left( - 1 \right)^{p + 1} h^{-p} \boldsymbol{I}
#' }
#' (a constant, so its standard errors are zero);
#' it is not the identification of the fitted structural model,
#' and at \eqn{h = \Delta t} it does not return the fitted coefficients.
#'
#' With a list of \eqn{p > 1} matrices in `beta`,
#' the continuous-time model is the \eqn{p}-th order model
#' \eqn{
#'   \boldsymbol{y}^{(p)} \left( t \right)
#'   = \boldsymbol{\iota}
#'   + \sum_{m = 0}^{p - 1} \boldsymbol{\Phi}_{m}
#'   \boldsymbol{y}^{(m)} \left( t \right)
#'   + \textrm{noise}
#' },
#' where \eqn{\boldsymbol{y}^{(m)}} is the \eqn{m}-th derivative
#' (Chow et al., 2023).
#' Only the approximate route is available:
#' the logarithm of the companion matrix of a VAR(\eqn{p}) is not,
#' in general, the companion matrix of a \eqn{p}-th order derivative model,
#' so `admissibility` reports the stage `not_available` for the exact route.
#' The quantities are numbered:
#' `drift_m` for \eqn{\boldsymbol{\Phi}_{m}}, \eqn{m = 0, \dots, p - 1},
#' and `beta_l` (with `beta_0`, also `beta_star_l`)
#' for lag \eqn{l = 1, \dots, p}.
#' The stationary covariance matrix and the mean are those of
#' \eqn{\boldsymbol{y}}, from the model for \eqn{\boldsymbol{y}}
#' and its derivatives, and stability refers to that model.
#' The conversion inverts the matrix of the last lag,
#' so its standard errors can be large when that matrix is near singular.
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
#'   and \eqn{\boldsymbol{J}} is the Jacobian of the full map;
#'   intervals are normal-theory intervals (Oehlert, 1992).
#' - `"mc"`: `R` draws from the multivariate normal distribution
#'   of the estimates, each transformed;
#'   percentile intervals
#'   (MacKinnon et al., 2004; Pesigan & Cheung, 2024).
#' - `"boot"`: the bootstrap estimates in `boot`, each transformed;
#'   percentile intervals (Efron & Tibshirani, 1993).
#'
#' The Jacobian is found by numerical differentiation
#' ([numDeriv::jacobian()]; `jacobian = "numerical"`)
#' or by the chain rule (`jacobian = "analytic"`).
#' The chain rule needs the Frechet derivatives of the matrix exponential
#' and logarithm.
#' That of the exponential in the direction \eqn{\boldsymbol{E}}
#' is a block of the exponential of a block triangular matrix
#' (Mathias, 1996; Najfeld & Havel, 1995),
#' \eqn{
#'   \exp
#'   \left(
#'   \begin{array}{cc}
#'   \boldsymbol{A} & \boldsymbol{0} \\
#'   \boldsymbol{E} & \boldsymbol{A}
#'   \end{array}
#'   \right)
#'   =
#'   \left(
#'   \begin{array}{cc}
#'   \exp \left( \boldsymbol{A} \right) & \boldsymbol{0} \\
#'   L \left( \boldsymbol{A}, \boldsymbol{E} \right) &
#'   \exp \left( \boldsymbol{A} \right)
#'   \end{array}
#'   \right)
#' },
#' and that of the logarithm is its inverse (Higham, 2008).
#' Al-Mohy and Higham (2009) and Al-Mohy et al. (2013)
#' give other algorithms for the two derivatives.
#' The two choices agree up to the error of the numerical derivative.
#'
#' A draw fails, for one route, at the first stage that fails:
#' `psi` (\eqn{\boldsymbol{\Psi}} is not positive definite),
#' `real_log` (no real matrix logarithm of \eqn{\boldsymbol{\beta}}),
#' `singular` (\eqn{\boldsymbol{\beta}} or
#' \eqn{\boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast}} is singular),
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
#'     \eqn{\boldsymbol{\beta}} and \eqn{\boldsymbol{\Psi}},
#'     and of \eqn{\boldsymbol{\alpha}}
#'     and \eqn{\boldsymbol{\beta}_{0}^{\ast}} when they are given.}
#'   \item{vcov_theta}{Their sampling covariance matrix.}
#'   \item{key}{Data frame describing each transformed quantity:
#'     `name`, `route`, `quantity`, `interval`, `row`, `col`
#'     (`NA` for the vectors `iota`, `alpha`, and `mean`).}
#'   \item{est}{Named vector of the transformed quantities.}
#'   \item{vcov}{Their sampling covariance matrix.}
#'   \item{jacobian}{Jacobian matrix (`"delta"`), or `NULL`.}
#'   \item{draws}{Matrix of the transformed draws (`"mc"`, `"boot"`),
#'     with `NA` rows for the failed draws of each route, or `NULL`.}
#'   \item{failures}{Data frame of failure counts
#'     by `route` and `stage` (draws), or `NULL`.}
#'   \item{admissibility}{List, per route, at the estimates:
#'     `stage` (`NA` when admissible), `message`,
#'     `eigen_drift`, `stable`, and `eigen_diffusion`.
#'     The exact route has the stage `not_available`
#'     when the order is greater than one.}
#' }
#'
#' @references
#'   Al-Mohy, A. H., & Higham, N. J. (2009).
#'   Computing the Frechet derivative of the matrix exponential,
#'   with an application to condition number estimation.
#'   _SIAM Journal on Matrix Analysis and Applications_, _30_(4), 1639--1657.
#'   \doi{10.1137/080716426}
#'
#'   Al-Mohy, A. H., Higham, N. J., & Relton, S. D. (2013).
#'   Computing the Frechet derivative of the matrix logarithm
#'   and estimating the condition number.
#'   _SIAM Journal on Scientific Computing_, _35_(4), C394--C410.
#'   \doi{10.1137/120885991}
#'
#'   Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
#'   Continuous-time dynamic models: Connections to structural equation models
#'   and other discrete-time models.
#'   In R. H. Hoyle (Ed.),
#'   _Handbook of structural equation modeling_ (2nd ed.). The Guilford Press.
#'
#'   Efron, B., & Tibshirani, R. J. (1993).
#'   _An introduction to the bootstrap_. Chapman & Hall.
#'   \doi{10.1201/9780429246593}
#'
#'   Higham, N. J. (2008).
#'   _Functions of matrices: Theory and computation_.
#'   Society for Industrial and Applied Mathematics.
#'   \doi{10.1137/1.9780898717778}
#'
#'   Luetkepohl, H. (2005).
#'   _New introduction to multiple time series analysis_. Springer.
#'   \doi{10.1007/978-3-540-27752-1}
#'
#'   MacKinnon, D. P., Lockwood, C. M., & Williams, J. (2004).
#'   Confidence limits for the indirect effect:
#'   Distribution of the product and resampling methods.
#'   _Multivariate Behavioral Research_, _39_(1), 99--128.
#'   \doi{10.1207/s15327906mbr3901_4}
#'
#'   Mathias, R. (1996).
#'   A chain rule for matrix functions and applications.
#'   _SIAM Journal on Matrix Analysis and Applications_, _17_(3), 610--620.
#'   \doi{10.1137/S0895479895283409}
#'
#'   Najfeld, I., & Havel, T. F. (1995).
#'   Derivatives of the matrix exponential and their computation.
#'   _Advances in Applied Mathematics_, _16_(3), 321--375.
#'   \doi{10.1006/aama.1995.1017}
#'
#'   Oehlert, G. W. (1992).
#'   A note on the delta method.
#'   _The American Statistician_, _46_(1), 27--29.
#'   \doi{10.1080/00031305.1992.10475842}
#'
#'   Oud, J. H. L., & Jansen, R. A. R. G. (2000).
#'   Continuous time state space modeling of panel data by means of SEM.
#'   _Psychometrika_, _65_(2), 199--215.
#'   \doi{10.1007/bf02294374}
#'
#'   Pesigan, I. J. A., & Cheung, S. F. (2024).
#'   Monte Carlo confidence intervals for the indirect effect
#'   with missing data.
#'   _Behavior Research Methods_, _56_(3), 1678--1696.
#'   \doi{10.3758/s13428-023-02114-4}
#'
#'   Voelkle, M. C., Oud, J. H. L., Davidov, E., & Schmidt, P. (2012).
#'   An SEM approach to continuous time modeling of panel data:
#'   Relating authoritarianism and anomia.
#'   _Psychological Methods_, _17_(2), 176--192.
#'   \doi{10.1037/a0027543}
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
#' # Analytic instead of numerical derivatives
#' out_analytic <- FitCTVAR(
#'   object = fit,
#'   beta = beta,
#'   psi = psi,
#'   delta_t = 1,
#'   intervals = c(0.5, 1, 2),
#'   jacobian = "analytic"
#' )
#' all.equal(vcov(out), vcov(out_analytic), tolerance = 1e-6)
#'
#' # Intercepts and means
#' est_alpha <- c(est, alpha_1 = 0.5, alpha_2 = 0.2)
#' vcov_alpha <- diag(x = 0.001, nrow = 9)
#' dimnames(vcov_alpha) <- list(names(est_alpha), names(est_alpha))
#' out_alpha <- FitCTVAR(
#'   object = list(coef = est_alpha, vcov = vcov_alpha),
#'   beta = beta,
#'   psi = psi,
#'   alpha = c("alpha_1", "alpha_2"),
#'   delta_t = 1,
#'   intervals = c(0.5, 1, 2)
#' )
#' subset(summary(out_alpha), quantity %in% c("iota", "alpha", "mean"))
#'
#' # Structural model: x predicts y at the same occasion
#' est_svar <- c(est, beta_0_2_1 = 0.3)
#' vcov_svar <- diag(x = 0.001, nrow = 8)
#' dimnames(vcov_svar) <- list(names(est_svar), names(est_svar))
#' out_svar <- FitCTVAR(
#'   object = list(coef = est_svar, vcov = vcov_svar),
#'   beta = beta,
#'   psi = psi,
#'   delta_t = 1,
#'   beta_0 = matrix(data = c(NA, "beta_0_2_1", NA, NA), nrow = 2)
#' )
#' subset(summary(out_svar), quantity == "drift")
#'
#' # Second-order model: one matrix of names per lag
#' est_p2 <- c(b_1 = 1.4, b_2 = -0.5, p_1 = 0.1)
#' vcov_p2 <- diag(x = 0.0001, nrow = 3)
#' dimnames(vcov_p2) <- list(names(est_p2), names(est_p2))
#' out_p2 <- FitCTVAR(
#'   object = list(coef = est_p2, vcov = vcov_p2),
#'   beta = list(matrix(data = "b_1"), matrix(data = "b_2")),
#'   psi = matrix(data = "p_1"),
#'   delta_t = 1,
#'   intervals = c(0.5, 1)
#' )
#' summary(out_p2)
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
                     seed = NULL,
                     alpha = NULL,
                     beta_0 = NULL,
                     jacobian = c("numerical", "analytic")) {
  method <- match.arg(arg = method)
  derivative <- match.arg(arg = jacobian)
  params <- .FitCTVARParams(object = object)
  .CheckFitCTVAR(
    est = params$est,
    vcov = params$vcov,
    beta = beta,
    psi = psi,
    alpha = alpha,
    beta_0 = beta_0,
    delta_t = delta_t,
    intervals = intervals,
    method = method,
    R = R,
    boot = boot
  )
  vars <- .FitCTVARVars(beta = beta)
  if (!is.list(x = beta)) {
    beta <- list(beta)
  }
  lower <- lower.tri(x = psi, diag = TRUE)
  theta_names <- unique(
    x = c(
      stats::na.omit(object = unlist(x = beta)),
      psi[lower & !is.na(x = psi)],
      alpha[!is.na(x = alpha)],
      beta_0[!is.na(x = beta_0)]
    )
  )
  theta <- params$est[theta_names]
  vcov_theta <- params$vcov[theta_names, theta_names, drop = FALSE]
  key <- .FitCTVARKey(
    vars = vars,
    intervals = intervals,
    intercept = !is.null(x = alpha),
    structural = !is.null(x = beta_0),
    p = length(x = beta)
  )
  Map <- function(x) {
    .FitCTVARMap(
      theta = x,
      beta = beta,
      psi = psi,
      alpha = alpha,
      beta_0 = beta_0,
      delta_t = delta_t,
      intervals = intervals,
      key = key
    )
  }
  point <- Map(x = theta)
  for (route in unique(x = key$route)) {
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
  if (
    method == "delta" && derivative == "analytic" && length(x = beta) > 1L
  ) {
    message(
      "The analytic Jacobian is for first-order models; ",
      "the numerical Jacobian is used."
    )
    derivative <- "numerical"
  }
  if (method == "delta") {
    if (derivative == "analytic") {
      jacobian <- .FitCTVARJacobianAnalytic(
        theta = theta,
        beta = beta,
        psi = psi,
        alpha = alpha,
        beta_0 = beta_0,
        delta_t = delta_t,
        intervals = intervals,
        key = key,
        admissibility = point$admissibility
      )
    } else {
      jacobian <- .FitCTVARJacobian(
        theta = theta,
        Map = Map
      )
    }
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
      beta = if (length(x = beta) == 1L) {
        beta[[1]]
      } else {
        beta
      },
      psi = psi,
      delta_t = delta_t,
      intervals = intervals,
      method = method,
      R = R,
      seed = seed,
      alpha = alpha,
      beta_0 = beta_0,
      jacobian = derivative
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
