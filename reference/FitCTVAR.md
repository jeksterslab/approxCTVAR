# Continuous-Time Parameters and Their Uncertainty from a Fitted VAR(1)

This function converts the transition matrix \\(\boldsymbol{\beta}\\)
and the innovation covariance matrix \\(\boldsymbol{\Psi}\\) of a fitted
first-order vector autoregressive model, and optionally its intercept
\\(\boldsymbol{\alpha}\\), contemporaneous coefficients, and higher
lags, observed at the interval \\(\Delta t\\), to continuous-time
parameters, by an exact and an approximate route, and quantifies the
uncertainty of every transformed quantity with the delta method, a Monte
Carlo method, or bootstrap estimates.

## Usage

``` r
FitCTVAR(
  object,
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
  jacobian = c("numerical", "analytic")
)
```

## Arguments

- object:

  A fitted model with \`coef()\` and \`vcov()\` methods, for example a
  fitted \`dynr\` model (\`dynrCook\`) or a fitted \`OpenMx\` model
  (\`MxModel\`), or a list with the elements \`coef\` (named numeric
  vector of estimates) and \`vcov\` (their sampling covariance matrix,
  with matching names).

- beta:

  Character \\(q \times q\\) matrix. Parameter names of
  \\(\boldsymbol{\beta}\\) (row: outcome; column: predictor), as in
  \`names(coef(object))\`. \`NA\` fixes an element at zero. The
  dimnames, if any, name the variables. For a model of order \\(p\\), a
  list of \\(p\\) such matrices, lag 1 to lag \\(p\\); the dimnames of
  the first name the variables.

- psi:

  Character \\(q \times q\\) matrix. Parameter names of
  \\(\boldsymbol{\Psi}\\); only the lower triangle, diagonal included,
  is read. \`NA\` fixes an element at zero.

- delta_t:

  Positive finite numeric scalar. Sampling interval \\(\Delta t\\) of
  the fitted model.

- intervals:

  Numeric vector of positive intervals \\(h\\) at which
  \\(\boldsymbol{\beta}(h)\\) and \\(\boldsymbol{\Psi}(h)\\) are
  computed.

- method:

  Character string. \`"delta"\` (delta method), \`"mc"\` (Monte Carlo
  method), or \`"boot"\` (bootstrap estimates given in \`boot\`).

- R:

  Positive integer. Number of Monte Carlo draws (\`method = "mc"\`).

- boot:

  Numeric matrix of bootstrap estimates (\`method = "boot"\`), one row
  per replicate, with columns named as \`coef(object)\`.

- seed:

  Optional integer. Random seed for \`method = "mc"\`.

- alpha:

  Character vector of length \\(q\\), or \`NULL\`. Parameter names of
  the intercept \\(\boldsymbol{\alpha}\\), in the order of the rows of
  \`beta\`. \`NA\` fixes an element at zero. With \`NULL\` (default) the
  intercept is not read, and \`iota\`, \`alpha\`, and \`mean\` are not
  returned.

- beta_0:

  Character \\(q \times q\\) matrix, or \`NULL\`. Parameter names of the
  contemporaneous coefficients \\(\boldsymbol{\beta}\_{0}^{\ast}\\) of a
  structural model (row: outcome; column: predictor). \`NA\` fixes an
  element at zero. When given, \`beta\`, \`psi\`, and \`alpha\` name the
  structural parameters \\(\boldsymbol{\beta}\_{1}^{\ast}\\),
  \\(\boldsymbol{\Psi}^{\ast}\\), and \\(\boldsymbol{\alpha}^{\ast}\\).
  With \`NULL\` (default) the model is in reduced form.

- jacobian:

  Character string. How the Jacobian of \`method = "delta"\` is
  computed: \`"numerical"\` (default) or \`"analytic"\`. The analytic
  Jacobian is for first-order models; with a higher order the numerical
  one is used, with a message.

## Value

Returns an object of class \`fitctvar\`, a list with the elements:

- call:

  Function call.

- args:

  List of the arguments.

- fun:

  Function name.

- theta:

  Estimates of the elements of \\(\boldsymbol{\beta}\\) and
  \\(\boldsymbol{\Psi}\\), and of \\(\boldsymbol{\alpha}\\) and
  \\(\boldsymbol{\beta}\_{0}^{\ast}\\) when they are given.

- vcov_theta:

  Their sampling covariance matrix.

- key:

  Data frame describing each transformed quantity: \`name\`, \`route\`,
  \`quantity\`, \`interval\`, \`row\`, \`col\` (\`NA\` for the vectors
  \`iota\`, \`alpha\`, and \`mean\`).

- est:

  Named vector of the transformed quantities.

- vcov:

  Their sampling covariance matrix.

- jacobian:

  Jacobian matrix (\`"delta"\`), or \`NULL\`.

- draws:

  Matrix of the transformed draws (\`"mc"\`, \`"boot"\`), with \`NA\`
  rows for the failed draws of each route, or \`NULL\`.

- failures:

  Data frame of failure counts by \`route\` and \`stage\` (draws), or
  \`NULL\`.

- admissibility:

  List, per route, at the estimates: \`stage\` (\`NA\` when admissible),
  \`message\`, \`eigen_drift\`, \`stable\`, and \`eigen_diffusion\`. The
  exact route has the stage \`not_available\` when the order is greater
  than one.

## Details

Both routes take \\(\boldsymbol{\beta}\\) and \\(\boldsymbol{\Psi}\\) at
the interval \\(\Delta t\\).

The exact route (\[simStateSpace::SSM2LinSDE()\]) gives the drift \\(
\boldsymbol{\Phi} = \log \left( \boldsymbol{\beta} \right) / \Delta t
\\) and the diffusion \\(\boldsymbol{\Sigma}\\) from the exact integral,
and \\( \boldsymbol{\beta} \left( h \right) = \exp \left(
\boldsymbol{\Phi} h \right) \\) (\[simStateSpace::LinSDE2SSM()\]).

The approximate route of Chow et al. (2023) (\[VAR2CTVAR()\]) gives \\(
\boldsymbol{\Phi} = \left( \boldsymbol{I} - \boldsymbol{\beta}^{-1}
\right) / \Delta t \\) (backward finite difference), and \\(
\boldsymbol{\beta} \left( h \right) = \left( \boldsymbol{I} - h
\boldsymbol{\Phi} \right)^{-1} \\) (\[CTVAR2VAR()\]).

For each route the function returns the drift (\`drift\`, all elements),
the diffusion (\`diffusion\`, lower triangle),
\\(\boldsymbol{\beta}(h)\\) (\`beta\`) and \\(\boldsymbol{\Psi}(h)\\)
(\`psi\`, lower triangle) at each interval in \`intervals\`, and the
stationary covariance matrix (\`stationary\`, lower triangle), the
solution of \\( \boldsymbol{\Phi} \boldsymbol{P} + \boldsymbol{P}
\boldsymbol{\Phi}^{\prime} + \boldsymbol{\Sigma} = \boldsymbol{0} \\).

With \`alpha\`, the function also returns the continuous-time intercept
\\(\boldsymbol{\iota}\\) (\`iota\`), the intercept at each interval,
\\(\boldsymbol{\alpha}(h)\\) (\`alpha\`), and the mean of the stationary
process (\`mean\`), \\( \boldsymbol{\mu} = - \boldsymbol{\Phi}^{-1}
\boldsymbol{\iota} \\). The exact route solves \\( \boldsymbol{\alpha}
\left( h \right) = \int\_{0}^{h} \exp \left( \boldsymbol{\Phi} s \right)
\boldsymbol{\iota} \\, \mathrm{d} s \\) at \\(h = \Delta t\\) for
\\(\boldsymbol{\iota}\\) (Oud & Jansen, 2000; Voelkle et al., 2012). The
approximate route uses \\( \boldsymbol{\alpha} \left( h \right) = h
\left( \boldsymbol{I} - h \boldsymbol{\Phi} \right)^{-1}
\boldsymbol{\iota} \\) (Chow et al., 2023). The mean does not depend on
the interval, and both routes give \\( \boldsymbol{\mu} = \left(
\boldsymbol{I} - \boldsymbol{\beta} \right)^{-1} \boldsymbol{\alpha}
\\).

With \`beta_0\`, the fitted model is the structural model \\(
\boldsymbol{y}\_{t} = \boldsymbol{\alpha}^{\ast} +
\boldsymbol{\beta}\_{0}^{\ast} \boldsymbol{y}\_{t} +
\boldsymbol{\beta}\_{1}^{\ast} \boldsymbol{y}\_{t - \Delta t} +
\boldsymbol{\epsilon}\_{t}^{\ast} \\) (Luetkepohl, 2005). Both routes
start from its reduced form (\[SVAR2VAR()\]), and the uncertainty of
\\(\boldsymbol{\beta}\_{0}^{\ast}\\) is included. The approximate route
also returns the structural form at each interval (\[CTVAR2SVAR()\]):
\`beta_0_star\`, \`beta_star\`, and \`psi_star\` (lower triangle). This
is the normalization of Chow et al. (2023), in which \\(
\boldsymbol{\beta}\_{p}^{\ast} \left( h \right) = \left( - 1
\right)^{p + 1} h^{-p} \boldsymbol{I} \\) (a constant, so its standard
errors are zero); it is not the identification of the fitted structural
model, and at \\(h = \Delta t\\) it does not return the fitted
coefficients.

With a list of \\(p \> 1\\) matrices in \`beta\`, the continuous-time
model is the \\(p\\)-th order model \\( \boldsymbol{y}^{(p)} \left( t
\right) = \boldsymbol{\iota} + \sum\_{m = 0}^{p - 1}
\boldsymbol{\Phi}\_{m} \boldsymbol{y}^{(m)} \left( t \right) +
\textrm{noise} \\), where \\(\boldsymbol{y}^{(m)}\\) is the \\(m\\)-th
derivative (Chow et al., 2023). Only the approximate route is available:
the logarithm of the companion matrix of a VAR(\\(p\\)) is not, in
general, the companion matrix of a \\(p\\)-th order derivative model, so
\`admissibility\` reports the stage \`not_available\` for the exact
route. The quantities are numbered: \`drift_m\` for
\\(\boldsymbol{\Phi}\_{m}\\), \\(m = 0, \dots, p - 1\\), and \`beta_l\`
(with \`beta_0\`, also \`beta_star_l\`) for lag \\(l = 1, \dots, p\\).
The stationary covariance matrix and the mean are those of
\\(\boldsymbol{y}\\), from the model for \\(\boldsymbol{y}\\) and its
derivatives, and stability refers to that model. The conversion inverts
the matrix of the last lag, so its standard errors can be large when
that matrix is near singular.

The parameter estimates and their sampling covariance matrix are read
with \`coef()\` and \`vcov()\`, so the parameters must be on the
covariance scale there (as in \`dynr\` and \`OpenMx\`).

Uncertainty: - \`"delta"\`: the sampling covariance matrix is
\\(\boldsymbol{J} \boldsymbol{V} \boldsymbol{J}^{\prime}\\), where
\\(\boldsymbol{V}\\) is the sampling covariance matrix of the elements
of \\(\boldsymbol{\beta}\\) and \\(\boldsymbol{\Psi}\\) and
\\(\boldsymbol{J}\\) is the Jacobian of the full map; intervals are
normal-theory intervals (Oehlert, 1992). - \`"mc"\`: \`R\` draws from
the multivariate normal distribution of the estimates, each transformed;
percentile intervals (MacKinnon et al., 2004; Pesigan & Cheung, 2024). -
\`"boot"\`: the bootstrap estimates in \`boot\`, each transformed;
percentile intervals (Efron & Tibshirani, 1993).

The Jacobian is found by numerical differentiation
(\[numDeriv::jacobian()\]; \`jacobian = "numerical"\`) or by the chain
rule (\`jacobian = "analytic"\`). The chain rule needs the Frechet
derivatives of the matrix exponential and logarithm. That of the
exponential in the direction \\(\boldsymbol{E}\\) is a block of the
exponential of a block triangular matrix (Mathias, 1996; Najfeld &
Havel, 1995), \\( \exp \left( \begin{array}{cc} \boldsymbol{A} &
\boldsymbol{0} \\\\ \boldsymbol{E} & \boldsymbol{A} \end{array} \right)
= \left( \begin{array}{cc} \exp \left( \boldsymbol{A} \right) &
\boldsymbol{0} \\\\ L \left( \boldsymbol{A}, \boldsymbol{E} \right) &
\exp \left( \boldsymbol{A} \right) \end{array} \right) \\), and that of
the logarithm is its inverse (Higham, 2008). Al-Mohy and Higham (2009)
and Al-Mohy et al. (2013) give other algorithms for the two derivatives.
The two choices agree up to the error of the numerical derivative.

A draw fails, for one route, at the first stage that fails: \`psi\`
(\\(\boldsymbol{\Psi}\\) is not positive definite), \`real_log\` (no
real matrix logarithm of \\(\boldsymbol{\beta}\\)), \`singular\`
(\\(\boldsymbol{\beta}\\) or \\(\boldsymbol{I} -
\boldsymbol{\beta}\_{0}^{\ast}\\) is singular), \`diffusion\` (no
positive semidefinite diffusion), \`other\` (any other error), or
\`stability\` (the drift has an eigenvalue with a nonnegative real part,
so the stationary covariance does not exist). A failed draw is dropped
from the summaries of that route; the counts are in \`failures\`.

## References

Al-Mohy, A. H., & Higham, N. J. (2009). Computing the Frechet derivative
of the matrix exponential, with an application to condition number
estimation. \_SIAM Journal on Matrix Analysis and Applications\_,
\_30\_(4), 1639–1657.
[doi:10.1137/080716426](https://doi.org/10.1137/080716426)

Al-Mohy, A. H., Higham, N. J., & Relton, S. D. (2013). Computing the
Frechet derivative of the matrix logarithm and estimating the condition
number. \_SIAM Journal on Scientific Computing\_, \_35\_(4), C394–C410.
[doi:10.1137/120885991](https://doi.org/10.1137/120885991)

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), \_Handbook
of structural equation modeling\_ (2nd ed.). The Guilford Press.

Efron, B., & Tibshirani, R. J. (1993). \_An introduction to the
bootstrap\_. Chapman & Hall.
[doi:10.1201/9780429246593](https://doi.org/10.1201/9780429246593)

Higham, N. J. (2008). \_Functions of matrices: Theory and computation\_.
Society for Industrial and Applied Mathematics.
[doi:10.1137/1.9780898717778](https://doi.org/10.1137/1.9780898717778)

Luetkepohl, H. (2005). \_New introduction to multiple time series
analysis\_. Springer.
[doi:10.1007/978-3-540-27752-1](https://doi.org/10.1007/978-3-540-27752-1)

MacKinnon, D. P., Lockwood, C. M., & Williams, J. (2004). Confidence
limits for the indirect effect: Distribution of the product and
resampling methods. \_Multivariate Behavioral Research\_, \_39\_(1),
99–128.
[doi:10.1207/s15327906mbr3901_4](https://doi.org/10.1207/s15327906mbr3901_4)

Mathias, R. (1996). A chain rule for matrix functions and applications.
\_SIAM Journal on Matrix Analysis and Applications\_, \_17\_(3),
610–620.
[doi:10.1137/S0895479895283409](https://doi.org/10.1137/S0895479895283409)

Najfeld, I., & Havel, T. F. (1995). Derivatives of the matrix
exponential and their computation. \_Advances in Applied Mathematics\_,
\_16\_(3), 321–375.
[doi:10.1006/aama.1995.1017](https://doi.org/10.1006/aama.1995.1017)

Oehlert, G. W. (1992). A note on the delta method. \_The American
Statistician\_, \_46\_(1), 27–29.
[doi:10.1080/00031305.1992.10475842](https://doi.org/10.1080/00031305.1992.10475842)

Oud, J. H. L., & Jansen, R. A. R. G. (2000). Continuous time state space
modeling of panel data by means of SEM. \_Psychometrika\_, \_65\_(2),
199–215. [doi:10.1007/bf02294374](https://doi.org/10.1007/bf02294374)

Pesigan, I. J. A., & Cheung, S. F. (2024). Monte Carlo confidence
intervals for the indirect effect with missing data. \_Behavior Research
Methods\_, \_56\_(3), 1678–1696.
[doi:10.3758/s13428-023-02114-4](https://doi.org/10.3758/s13428-023-02114-4)

Voelkle, M. C., Oud, J. H. L., Davidov, E., & Schmidt, P. (2012). An SEM
approach to continuous time modeling of panel data: Relating
authoritarianism and anomia. \_Psychological Methods\_, \_17\_(2),
176–192. [doi:10.1037/a0027543](https://doi.org/10.1037/a0027543)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Estimates of a daily VAR(1) with two variables
# and their sampling covariance matrix,
# as coef() and vcov() of a fitted model give them.
vars <- c("x", "y")
beta <- matrix(
  data = c("beta_1_1", "beta_2_1", "beta_1_2", "beta_2_2"),
  nrow = 2,
  dimnames = list(vars, vars)
)
psi <- matrix(
  data = c("psi_1_1", "psi_2_1", NA, "psi_2_2"),
  nrow = 2,
  dimnames = list(vars, vars)
)
est <- c(
  beta_1_1 = 0.6, beta_2_1 = 0.2, beta_1_2 = 0.1, beta_2_2 = 0.5,
  psi_1_1 = 0.3, psi_2_1 = 0.05, psi_2_2 = 0.4
)
vcov_est <- diag(x = 0.001, nrow = 7)
dimnames(vcov_est) <- list(names(est), names(est))
fit <- list(coef = est, vcov = vcov_est)

out <- FitCTVAR(
  object = fit,
  beta = beta,
  psi = psi,
  delta_t = 1,
  intervals = c(0.5, 1, 2)
)
print(out)
#> Call:
#> FitCTVAR(object = fit, beta = beta, psi = psi, delta_t = 1, intervals = c(0.5, 
#>     1, 2))
#> 
#> Method: delta; delta_t = 1
#> 
#>        route   quantity interval row col     est     se    2.5%   97.5%
#>        exact      drift       NA   x   x -0.5432 0.0564 -0.6537 -0.4328
#>        exact      drift       NA   y   x  0.3731 0.0625  0.2505  0.4956
#>        exact      drift       NA   x   y  0.1865 0.0609  0.0672  0.3059
#>        exact      drift       NA   y   y -0.7298 0.0677 -0.8625 -0.5970
#>        exact  diffusion       NA   x   x  0.4841 0.0573  0.3719  0.5964
#>        exact  diffusion       NA   y   x -0.0406 0.0612 -0.1606  0.0794
#>        exact  diffusion       NA   y   y  0.7436 0.0736  0.5994  0.8879
#>        exact       beta      0.5   x   x  0.7686 0.0209  0.7277  0.8095
#>        exact       beta      0.5   y   x  0.1361 0.0219  0.0932  0.1791
#>        exact       beta      0.5   x   y  0.0681 0.0218  0.0254  0.1107
#>        exact       beta      0.5   y   y  0.7005 0.0229  0.6556  0.7454
#>        exact        psi      0.5   x   x  0.1871 0.0204  0.1472  0.2270
#>        exact        psi      0.5   y   x  0.0115 0.0209 -0.0295  0.0525
#>        exact        psi      0.5   y   y  0.2645 0.0222  0.2210  0.3080
#>        exact       beta      1.0   x   x  0.6000 0.0316  0.5380  0.6620
#>        exact       beta      1.0   y   x  0.2000 0.0316  0.1380  0.2620
#>        exact       beta      1.0   x   y  0.1000 0.0316  0.0380  0.1620
#>        exact       beta      1.0   y   y  0.5000 0.0316  0.4380  0.5620
#>        exact        psi      1.0   x   x  0.3000 0.0316  0.2380  0.3620
#>        exact        psi      1.0   y   x  0.0500 0.0316 -0.0120  0.1120
#>        exact        psi      1.0   y   y  0.4000 0.0316  0.3380  0.4620
#>        exact       beta      2.0   x   x  0.3800 0.0386  0.3043  0.4557
#>        exact       beta      2.0   y   x  0.2200 0.0359  0.1496  0.2904
#>        exact       beta      2.0   x   y  0.1100 0.0351  0.0413  0.1787
#>        exact       beta      2.0   y   y  0.2700 0.0324  0.2065  0.3335
#>        exact        psi      2.0   x   x  0.4180 0.0450  0.3299  0.5061
#>        exact        psi      2.0   y   x  0.1220 0.0430  0.0377  0.2063
#>        exact        psi      2.0   y   y  0.5220 0.0425  0.4386  0.6054
#>        exact stationary       NA   x   x  0.5178 0.0674  0.3857  0.6499
#>        exact stationary       NA   y   x  0.2103 0.0606  0.0915  0.3291
#>        exact stationary       NA   y   y  0.6170 0.0612  0.4971  0.7369
#>  approximate      drift       NA   x   x -0.7857 0.1108 -1.0028 -0.5686
#>  approximate      drift       NA   y   x  0.7143 0.1374  0.4450  0.9835
#>  approximate      drift       NA   x   y  0.3571 0.1251  0.1119  0.6023
#>  approximate      drift       NA   y   y -1.1429 0.1552 -1.4470 -0.8387
#>  approximate  diffusion       NA   x   x  0.5835 0.0814  0.4240  0.7430
#>  approximate  diffusion       NA   y   x -0.1608 0.0935 -0.3440  0.0225
#>  approximate  diffusion       NA   y   y  0.9893 0.1333  0.7280  1.2506
#>  approximate       beta      0.5   x   x  0.7395 0.0254  0.6897  0.7893
#>  approximate       beta      0.5   y   x  0.1681 0.0272  0.1147  0.2215
#>  approximate       beta      0.5   x   y  0.0840 0.0269  0.0313  0.1368
#>  approximate       beta      0.5   y   y  0.6555 0.0289  0.5989  0.7120
#>  approximate        psi      0.5   x   x  0.1997 0.0225  0.1556  0.2439
#>  approximate        psi      0.5   y   x  0.0000 0.0233 -0.0457  0.0457
#>  approximate        psi      0.5   y   y  0.2909 0.0262  0.2396  0.3421
#>  approximate       beta      1.0   x   x  0.6000 0.0316  0.5380  0.6620
#>  approximate       beta      1.0   y   x  0.2000 0.0316  0.1380  0.2620
#>  approximate       beta      1.0   x   y  0.1000 0.0316  0.0380  0.1620
#>  approximate       beta      1.0   y   y  0.5000 0.0316  0.4380  0.5620
#>  approximate        psi      1.0   x   x  0.3000 0.0316  0.2380  0.3620
#>  approximate        psi      1.0   y   x  0.0500 0.0316 -0.0120  0.1120
#>  approximate        psi      1.0   y   y  0.4000 0.0316  0.3380  0.4620
#>  approximate       beta      2.0   x   x  0.4423 0.0333  0.3771  0.5075
#>  approximate       beta      2.0   y   x  0.1923 0.0313  0.1310  0.2536
#>  approximate       beta      2.0   x   y  0.0962 0.0308  0.0357  0.1566
#>  approximate       beta      2.0   y   y  0.3462 0.0290  0.2893  0.4030
#>  approximate        psi      2.0   x   x  0.3930 0.0430  0.3088  0.4772
#>  approximate        psi      2.0   y   x  0.1258 0.0406  0.0462  0.2055
#>  approximate        psi      2.0   y   y  0.4885 0.0403  0.4095  0.5674
#>  approximate stationary       NA   x   x  0.4566 0.0615  0.3360  0.5772
#>  approximate stationary       NA   y   x  0.1876 0.0550  0.0798  0.2955
#>  approximate stationary       NA   y   y  0.5501 0.0556  0.4412  0.6590
head(summary(out))
#>                   name route  quantity interval row col         est         se
#> 1     exact:drift[x,x] exact     drift       NA   x   x -0.54321354 0.05635668
#> 2     exact:drift[y,x] exact     drift       NA   y   x  0.37307719 0.06252504
#> 3     exact:drift[x,y] exact     drift       NA   x   y  0.18653860 0.06091046
#> 4     exact:drift[y,y] exact     drift       NA   y   y -0.72975214 0.06772729
#> 5 exact:diffusion[x,x] exact diffusion       NA   x   x  0.48412162 0.05726245
#> 6 exact:diffusion[y,x] exact diffusion       NA   y   x -0.04060769 0.06121934
#>    R        2.5%       97.5%
#> 1 NA -0.65367061 -0.43275647
#> 2 NA  0.25053036  0.49562402
#> 3 NA  0.06715628  0.30592091
#> 4 NA -0.86249519 -0.59700908
#> 5 NA  0.37188928  0.59635397
#> 6 NA -0.16059539  0.07938001
confint(out, parm = "exact:drift[x,x]")
#>                        2.5%      97.5%
#> exact:drift[x,x] -0.6536706 -0.4327565

# Analytic instead of numerical derivatives
out_analytic <- FitCTVAR(
  object = fit,
  beta = beta,
  psi = psi,
  delta_t = 1,
  intervals = c(0.5, 1, 2),
  jacobian = "analytic"
)
all.equal(vcov(out), vcov(out_analytic), tolerance = 1e-6)
#> [1] TRUE

# Intercepts and means
est_alpha <- c(est, alpha_1 = 0.5, alpha_2 = 0.2)
vcov_alpha <- diag(x = 0.001, nrow = 9)
dimnames(vcov_alpha) <- list(names(est_alpha), names(est_alpha))
out_alpha <- FitCTVAR(
  object = list(coef = est_alpha, vcov = vcov_alpha),
  beta = beta,
  psi = psi,
  alpha = c("alpha_1", "alpha_2"),
  delta_t = 1,
  intervals = c(0.5, 1, 2)
)
subset(summary(out_alpha), quantity %in% c("iota", "alpha", "mean"))
#>                         name       route quantity interval row  col        est
#> 8              exact:iota[x]       exact     iota       NA   x <NA> 0.62828171
#> 9              exact:iota[y]       exact     iota       NA   y <NA> 0.17013635
#> 17       exact:alpha(0.5)[x]       exact    alpha      0.5   x <NA> 0.27904404
#> 18       exact:alpha(0.5)[y]       exact    alpha      0.5   y <NA> 0.09527181
#> 26         exact:alpha(1)[x]       exact    alpha      1.0   x <NA> 0.50000000
#> 27         exact:alpha(1)[y]       exact    alpha      1.0   y <NA> 0.20000000
#> 35         exact:alpha(2)[x]       exact    alpha      2.0   x <NA> 0.82000000
#> 36         exact:alpha(2)[y]       exact    alpha      2.0   y <NA> 0.40000000
#> 40             exact:mean[x]       exact     mean       NA   x <NA> 1.50000000
#> 41             exact:mean[y]       exact     mean       NA   y <NA> 1.00000000
#> 49       approximate:iota[x] approximate     iota       NA   x <NA> 0.82142857
#> 50       approximate:iota[y] approximate     iota       NA   y <NA> 0.07142857
#> 58 approximate:alpha(0.5)[x] approximate    alpha      0.5   x <NA> 0.30672269
#> 59 approximate:alpha(0.5)[y] approximate    alpha      0.5   y <NA> 0.09243697
#> 67   approximate:alpha(1)[x] approximate    alpha      1.0   x <NA> 0.50000000
#> 68   approximate:alpha(1)[y] approximate    alpha      1.0   y <NA> 0.20000000
#> 76   approximate:alpha(2)[x] approximate    alpha      2.0   x <NA> 0.74038462
#> 77   approximate:alpha(2)[y] approximate    alpha      2.0   y <NA> 0.36538462
#> 81       approximate:mean[x] approximate     mean       NA   x <NA> 1.50000000
#> 82       approximate:mean[y] approximate     mean       NA   y <NA> 1.00000000
#>            se  R        2.5%     97.5%
#> 8  0.04432173 NA  0.54141273 0.7151507
#> 9  0.04884103 NA  0.07440969 0.2658630
#> 17 0.01826331 NA  0.24324860 0.3148395
#> 18 0.01906962 NA  0.05789605 0.1326476
#> 26 0.03162278 NA  0.43802050 0.5619795
#> 27 0.03162278 NA  0.13802050 0.2619795
#> 35 0.05347897 NA  0.71518315 0.9248169
#> 36 0.05079370 NA  0.30044618 0.4995538
#> 40 0.18467522 NA  1.13804321 1.8619568
#> 41 0.16197089 NA  0.68254290 1.3174571
#> 49 0.07463860 NA  0.67513960 0.9677175
#> 50 0.09257779 NA -0.11002057 0.2528777
#> 58 0.02097446 NA  0.26561350 0.3478319
#> 59 0.02249693 NA  0.04834380 0.1365302
#> 67 0.03162278 NA  0.43802050 0.5619795
#> 68 0.03162278 NA  0.13802050 0.2619795
#> 76 0.04945287 NA  0.64345876 0.8373105
#> 77 0.04652135 NA  0.27420445 0.4565648
#> 81 0.18467522 NA  1.13804321 1.8619568
#> 82 0.16197089 NA  0.68254290 1.3174571

# Structural model: x predicts y at the same occasion
est_svar <- c(est, beta_0_2_1 = 0.3)
vcov_svar <- diag(x = 0.001, nrow = 8)
dimnames(vcov_svar) <- list(names(est_svar), names(est_svar))
out_svar <- FitCTVAR(
  object = list(coef = est_svar, vcov = vcov_svar),
  beta = beta,
  psi = psi,
  delta_t = 1,
  beta_0 = matrix(data = c(NA, "beta_0_2_1", NA, NA), nrow = 2)
)
subset(summary(out_svar), quantity == "drift")
#>                      name       route quantity interval row col        est
#> 1        exact:drift[x,x]       exact    drift       NA   x   x -0.5717935
#> 2        exact:drift[y,x]       exact    drift       NA   y   x  0.7023419
#> 3        exact:drift[x,y]       exact    drift       NA   x   y  0.1848268
#> 4        exact:drift[y,y]       exact    drift       NA   y   y -0.7011722
#> 18 approximate:drift[x,x] approximate    drift       NA   x   x -0.8928571
#> 19 approximate:drift[y,x] approximate    drift       NA   y   x  1.3571429
#> 20 approximate:drift[x,y] approximate    drift       NA   x   y  0.3571429
#> 21 approximate:drift[y,y] approximate    drift       NA   y   y -1.1428571
#>            se  R        2.5%      97.5%
#> 1  0.05942446 NA -0.68826325 -0.4553237
#> 2  0.07365112 NA  0.55798833  0.8466954
#> 3  0.05980165 NA  0.06761772  0.3020359
#> 4  0.06556461 NA -0.82967649 -0.5726680
#> 18 0.13460229 NA -1.15667278 -0.6290415
#> 19 0.17963604 NA  1.00506269  1.7092230
#> 20 0.12510408 NA  0.11194337  0.6023423
#> 21 0.15517251 NA -1.44698968 -0.8387246

# Second-order model: one matrix of names per lag
est_p2 <- c(b_1 = 1.4, b_2 = -0.5, p_1 = 0.1)
vcov_p2 <- diag(x = 0.0001, nrow = 3)
dimnames(vcov_p2) <- list(names(est_p2), names(est_p2))
out_p2 <- FitCTVAR(
  object = list(coef = est_p2, vcov = vcov_p2),
  beta = list(matrix(data = "b_1"), matrix(data = "b_2")),
  psi = matrix(data = "p_1"),
  delta_t = 1,
  intervals = c(0.5, 1)
)
summary(out_p2)
#>                              name       route   quantity interval row col
#> 1      approximate:drift_0[y1,y1] approximate    drift_0       NA  y1  y1
#> 2      approximate:drift_1[y1,y1] approximate    drift_1       NA  y1  y1
#> 3    approximate:diffusion[y1,y1] approximate  diffusion       NA  y1  y1
#> 4  approximate:beta_1(0.5)[y1,y1] approximate     beta_1      0.5  y1  y1
#> 5  approximate:beta_2(0.5)[y1,y1] approximate     beta_2      0.5  y1  y1
#> 6     approximate:psi(0.5)[y1,y1] approximate        psi      0.5  y1  y1
#> 7    approximate:beta_1(1)[y1,y1] approximate     beta_1      1.0  y1  y1
#> 8    approximate:beta_2(1)[y1,y1] approximate     beta_2      1.0  y1  y1
#> 9       approximate:psi(1)[y1,y1] approximate        psi      1.0  y1  y1
#> 10  approximate:stationary[y1,y1] approximate stationary       NA  y1  y1
#>            est          se  R        2.5%       97.5%
#> 1  -0.20000000 0.025612497 NA -0.25019957 -0.14980043
#> 2  -0.80000000 0.059464275 NA -0.91654784 -0.68345216
#> 3   0.54385856 0.057489888 NA  0.43118045  0.65653666
#> 4   1.65517241 0.008172576 NA  1.63915446  1.67119037
#> 5  -0.68965517 0.011660072 NA -0.71250849 -0.66680185
#> 6   0.01680658 0.001698619 NA  0.01347735  0.02013581
#> 7   1.40000000 0.010000000 NA  1.38040036  1.41959964
#> 8  -0.50000000 0.010000000 NA -0.51959964 -0.48040036
#> 9   0.10000000 0.010000000 NA  0.08040036  0.11959964
#> 10  1.69955799 0.233836358 NA  1.24124715  2.15786883

# \donttest{
# Monte Carlo method
out_mc <- FitCTVAR(
  object = fit,
  beta = beta,
  psi = psi,
  delta_t = 1,
  intervals = c(0.5, 1, 2),
  method = "mc",
  R = 1000L,
  seed = 42
)
out_mc$failures
#>          route     stage count
#> 1        exact       psi     0
#> 2        exact  real_log     0
#> 3        exact  singular     0
#> 4        exact diffusion     0
#> 5        exact     other     0
#> 6        exact stability     0
#> 7        exact      kept  1000
#> 8  approximate       psi     0
#> 9  approximate  real_log     0
#> 10 approximate  singular     0
#> 11 approximate diffusion     0
#> 12 approximate     other     0
#> 13 approximate stability     0
#> 14 approximate      kept  1000
# }
```
