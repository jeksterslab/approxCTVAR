# Continuous-Time Parameters and Their Uncertainty from a Fitted VAR(1)

This function converts the transition matrix \\(\boldsymbol{\beta}\\)
and the innovation covariance matrix \\(\boldsymbol{\Psi}\\) of a fitted
first-order vector autoregressive model, observed at the interval
\\(\Delta t\\), to continuous-time parameters, by an exact and an
approximate route, and quantifies the uncertainty of every transformed
quantity with the delta method, a Monte Carlo method, or bootstrap
estimates.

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
  seed = NULL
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
  dimnames, if any, name the variables.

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
  \\(\boldsymbol{\Psi}\\).

- vcov_theta:

  Their sampling covariance matrix.

- key:

  Data frame describing each transformed quantity: \`name\`, \`route\`,
  \`quantity\`, \`interval\`, \`row\`, \`col\`.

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
  \`message\`, \`eigen_drift\`, \`stable\`, and \`eigen_diffusion\`.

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

The parameter estimates and their sampling covariance matrix are read
with \`coef()\` and \`vcov()\`, so the parameters must be on the
covariance scale there (as in \`dynr\` and \`OpenMx\`).

Uncertainty: - \`"delta"\`: the sampling covariance matrix is
\\(\boldsymbol{J} \boldsymbol{V} \boldsymbol{J}^{\prime}\\), where
\\(\boldsymbol{V}\\) is the sampling covariance matrix of the elements
of \\(\boldsymbol{\beta}\\) and \\(\boldsymbol{\Psi}\\) and
\\(\boldsymbol{J}\\) is the numerical Jacobian
(\[numDeriv::jacobian()\]) of the full map; intervals are normal-theory
intervals. - \`"mc"\`: \`R\` draws from the multivariate normal
distribution of the estimates, each transformed; percentile intervals. -
\`"boot"\`: the bootstrap estimates in \`boot\`, each transformed;
percentile intervals.

A draw fails, for one route, at the first stage that fails: \`psi\`
(\\(\boldsymbol{\Psi}\\) is not positive definite), \`real_log\` (no
real matrix logarithm of \\(\boldsymbol{\beta}\\)), \`singular\`
(\\(\boldsymbol{\beta}\\) is singular), \`diffusion\` (no positive
semidefinite diffusion), \`other\` (any other error), or \`stability\`
(the drift has an eigenvalue with a nonnegative real part, so the
stationary covariance does not exist). A failed draw is dropped from the
summaries of that route; the counts are in \`failures\`.

## References

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), \_Handbook
of structural equation modeling\_ (2nd ed.). The Guilford Press.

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
