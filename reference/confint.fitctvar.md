# Confidence Intervals Method for an Object of Class \`fitctvar\`

Confidence Intervals Method for an Object of Class \`fitctvar\`

## Usage

``` r
# S3 method for class 'fitctvar'
confint(
  object,
  parm = NULL,
  level = 0.95,
  route = c("both", "exact", "approximate", "difference"),
  ...
)
```

## Arguments

- object:

  Object of class \`fitctvar\`.

- parm:

  A specification of which quantities are to be given confidence
  intervals, either a vector of numbers or a vector of names. If
  missing, all quantities are considered.

- level:

  The confidence level required.

- route:

  Character string. \`"both"\` (default), \`"exact"\`,
  \`"approximate"\`, or \`"difference"\` (approximate minus exact); see
  \[summary.fitctvar()\].

- ...:

  additional arguments.

## Value

Returns a matrix of confidence intervals.

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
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
out <- FitCTVAR(
  object = list(coef = est, vcov = vcov_est),
  beta = beta,
  psi = psi
)
print(out)
#> Call:
#> FitCTVAR(object = list(coef = est, vcov = vcov_est), beta = beta, 
#>     psi = psi)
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
#>        exact       beta        1   x   x  0.6000 0.0316  0.5380  0.6620
#>        exact       beta        1   y   x  0.2000 0.0316  0.1380  0.2620
#>        exact       beta        1   x   y  0.1000 0.0316  0.0380  0.1620
#>        exact       beta        1   y   y  0.5000 0.0316  0.4380  0.5620
#>        exact        psi        1   x   x  0.3000 0.0316  0.2380  0.3620
#>        exact        psi        1   y   x  0.0500 0.0316 -0.0120  0.1120
#>        exact        psi        1   y   y  0.4000 0.0316  0.3380  0.4620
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
#>  approximate       beta        1   x   x  0.6000 0.0316  0.5380  0.6620
#>  approximate       beta        1   y   x  0.2000 0.0316  0.1380  0.2620
#>  approximate       beta        1   x   y  0.1000 0.0316  0.0380  0.1620
#>  approximate       beta        1   y   y  0.5000 0.0316  0.4380  0.5620
#>  approximate        psi        1   x   x  0.3000 0.0316  0.2380  0.3620
#>  approximate        psi        1   y   x  0.0500 0.0316 -0.0120  0.1120
#>  approximate        psi        1   y   y  0.4000 0.0316  0.3380  0.4620
#>  approximate stationary       NA   x   x  0.4566 0.0615  0.3360  0.5772
#>  approximate stationary       NA   y   x  0.1876 0.0550  0.0798  0.2955
#>  approximate stationary       NA   y   y  0.5501 0.0556  0.4412  0.6590
```
