# Convert CTVAR Parameters to SVAR Parameters

This function converts continuous-time vector autoregressive (CTVAR)
parameters to structural vector autoregressive (SVAR) parameters using a
backward finite-difference approximation based on the CTVAR to SVAR
transformation in Table 1, block B, of Chow et al. (2023).

## Usage

``` r
CTVAR2SVAR(iota, phi, sigma_l, delta_t = 1)
```

## Arguments

- iota:

  Numeric vector of length \\(q\\). Constant term entering the highest
  derivative of the CTVAR model.

- phi:

  List of length \\(p\\). Numeric \\(q \times q\\) matrices containing
  the CTVAR derivative coefficient matrices \\(\boldsymbol{S}\_{0},
  \ldots, \boldsymbol{S}\_{p - 1}\\), in increasing derivative order.

- sigma_l:

  Numeric \\(q \times q\\) matrix. Lower triangular factor of the
  continuous-time diffusion covariance: \`sigma_l For a
  positive-definite covariance matrix \`sigma\`, use \`t(chol(sigma))\`.
  Zero and positive-semidefinite covariances are allowed.

- delta_t:

  Positive finite numeric scalar. Sampling interval \\(\Delta t\\).

## Value

Returns a list of structural vector autoregressive model parameters: -
\`alpha_star\`: Numeric vector. Vector of constant values for the
structural dynamic model \\(\boldsymbol{\alpha}^{\ast}\\). -
\`beta_0_star\`: Numeric matrix. Contemporaneous SVAR matrix
\\(\boldsymbol{\beta}\_{0}^{\ast}\\). - \`beta_star\`: List. A list of
numeric matrices containing the SVAR lag matrices
\\(\boldsymbol{\beta}\_{1}^{\ast}, \ldots,
\boldsymbol{\beta}\_{p}^{\ast}\\). - \`psi_star_l\`: Numeric matrix.
Lower triangular factor of the structural innovation covariance matrix
\\(\boldsymbol{\Psi}^{\ast}\\).

## Details

All inputs must contain finite values and have compatible dimensions.

Let \\(p\\) be the highest derivative order of the CTVAR model and the
corresponding SVAR order. The CTVAR coefficient matrices are stored in
\`phi\` as \\(\boldsymbol{S}\_{0}, \ldots, \boldsymbol{S}\_{p - 1}\\).
The implied highest-order coefficient matrix is \$\$ \boldsymbol{S}\_{p}
= -\boldsymbol{I} . \$\$

Following Table 1, block B, of Chow et al. (2023), the contemporaneous
SVAR matrix is \$\$ \boldsymbol{\beta}\_{0}^{\ast} = \boldsymbol{I} +
\sum\_{m = 0}^{p} \boldsymbol{S}\_{m} \Delta t^{-m} . \$\$

The SVAR lag matrices are \$\$ \boldsymbol{\beta}\_{j}^{\ast} = \left(
-1 \right)^{j} \sum\_{m = j}^{p} {m \choose j} \boldsymbol{S}\_{m}
\Delta t^{-m}, \quad j = 1, \ldots, p . \$\$

The SVAR intercept is \$\$ \boldsymbol{\alpha}^{\ast} =
\boldsymbol{\iota} . \$\$

The SVAR innovation covariance matrix is \$\$ \boldsymbol{\Psi}^{\ast} =
\left( \boldsymbol{I} - \boldsymbol{\beta}\_{0}^{\ast} \right)
\boldsymbol{\Psi}(\Delta t) \left( \boldsymbol{I} -
\boldsymbol{\beta}\_{0}^{\ast} \right)^{\prime} . \$\$

Here \\(\Psi(\Delta t)\\) is accumulated diffusion covariance from
Equation (5), projected onto the observed variables for higher orders.
Coefficients use a backward finite difference, not exact discretization.
The intercept follows that difference equation: \\(\alpha^\*=\iota\\).
See \[simStateSpace::CTVAR2SSM()\] for exact sampling of the derivative
state.

## References

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), \_Handbook
of structural equation modeling\_ (2nd ed.). The Guilford Press.

## See also

\[SVAR2CTVAR()\], \[CTVAR2VAR()\], \[simStateSpace::CTVAR2SSM()\]

Other Parameter Transformation Functions:
[`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md),
[`SVAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2CTVAR.md),
[`SVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md),
[`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md),
[`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Example 1: CTVAR(1) to SVAR(1)
iota <- c(0.32, 0.23)
phi <- list(
  matrix(
    data = c(
      -0.10, 0.05,
      0.05, -0.10
    ),
    nrow = 2
  )
)
sigma <- matrix(
  data = c(
    2.79, 0.06,
    0.06, 3.27
  ),
  nrow = 2
)
sigma_l <- t(x = chol(x = sigma))
CTVAR2SVAR(
  iota = iota,
  phi = phi,
  sigma_l = sigma_l,
  delta_t = 1.0
)
#> $alpha_star
#> [1] 0.32 0.23
#> 
#> $beta_0_star
#>       [,1]  [,2]
#> [1,] -0.10  0.05
#> [2,]  0.05 -0.10
#> 
#> $beta_star
#> $beta_star[[1]]
#>      [,1] [,2]
#> [1,]    1    0
#> [2,]    0    1
#> 
#> 
#> $psi_star_l
#>             [,1]     [,2]
#> [1,]  1.74785746 0.000000
#> [2,] -0.04333156 1.891678
#> 

# Example 2: CTVAR(2) to SVAR(2)
iota <- c(0.32, 0.23)
phi <- list(
  matrix(
    data = c(
      -0.10, 0.05,
      0.05, -0.10
    ),
    nrow = 2
  ),
  matrix(
    data = c(
      -0.30, 0.02,
      0.02, -0.30
    ),
    nrow = 2
  )
)
sigma <- matrix(
  data = c(
    2.79, 0.06,
    0.06, 3.27
  ),
  nrow = 2
)
sigma_l <- t(x = chol(x = sigma))
CTVAR2SVAR(
  iota = iota,
  phi = phi,
  sigma_l = sigma_l,
  delta_t = 1.0
)
#> $alpha_star
#> [1] 0.32 0.23
#> 
#> $beta_0_star
#>       [,1]  [,2]
#> [1,] -0.40  0.07
#> [2,]  0.07 -0.40
#> 
#> $beta_star
#> $beta_star[[1]]
#>       [,1]  [,2]
#> [1,]  2.30 -0.02
#> [2,] -0.02  2.30
#> 
#> $beta_star[[2]]
#>      [,1] [,2]
#> [1,]   -1    0
#> [2,]    0   -1
#> 
#> 
#> $psi_star_l
#>            [,1]     [,2]
#> [1,]  1.1978365 0.000000
#> [2,] -0.0732454 1.294571
#> 
```
