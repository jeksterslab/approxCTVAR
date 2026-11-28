# Convert VAR Parameters to SVAR Parameters

This function converts vector autoregressive (VAR) parameters to
structural vector autoregressive (SVAR) parameters using the VAR to SVAR
transformation in Table 1, block D, of Chow et al. (2023).

## Usage

``` r
VAR2SVAR(alpha, beta, psi_l, delta_t = 1)
```

## Arguments

- alpha:

  Numeric vector of length \\(q\\). VAR intercept vector.

- beta:

  List of length \\(p\\). Numeric \\(q \times q\\) VAR lag matrices
  \\(\boldsymbol{\beta}\_{1}, \ldots, \boldsymbol{\beta}\_{p}\\) in lag
  order. The final lag matrix must be nonsingular.

- psi_l:

  Numeric \\(q \times q\\) matrix. Lower triangular factor of the VAR
  innovation covariance matrix: \`psi_l use \`t(chol(psi))\`. Zero and
  positive-semidefinite covariances are allowed.

- delta_t:

  Positive finite numeric scalar. Sampling interval \\(\Delta t\\) in
  the time units of the model.

## Value

Returns a list of SVAR model parameters: - \`alpha_star\`: Numeric
vector. Vector of constant values for the structural dynamic model
\\(\boldsymbol{\alpha}^{\ast}\\). - \`beta_0_star\`: Numeric matrix.
Contemporaneous SVAR matrix \\(\boldsymbol{\beta}\_{0}^{\ast}\\). -
\`beta_star\`: List. A list of numeric matrices containing the SVAR lag
matrices \\(\boldsymbol{\beta}\_{1}^{\ast}, \ldots,
\boldsymbol{\beta}\_{p}^{\ast}\\). - \`psi_star_l\`: Numeric matrix.
Lower triangular factor of the structural innovation covariance matrix
\\(\boldsymbol{\Psi}^{\ast}\\).

## Details

This algebraic reparameterization uses the normalization required by
\[SVAR2CTVAR()\]. It requires a nonsingular final VAR lag matrix. All
inputs must contain finite values and have compatible dimensions.

Let \\(p\\) be the VAR order and let \\(\boldsymbol{\beta}\_{p}\\) be
the final VAR lag matrix. The VAR to SVAR transformation uses \$\$
\boldsymbol{M} = \boldsymbol{I} - \boldsymbol{\beta}\_{0}^{\ast} =
\left( -1 \right)^{p + 1} \Delta t^{-p} \boldsymbol{\beta}\_{p}^{-1}
\$\$ where \\(\boldsymbol{\beta}\_{0}^{\ast}\\) is the contemporaneous
SVAR matrix.

The SVAR lag matrices are \$\$ \boldsymbol{\beta}\_{j}^{\ast} =
\boldsymbol{M} \boldsymbol{\beta}\_{j}, \quad j = 1, \ldots, p . \$\$

The SVAR innovation covariance matrix is \$\$ \boldsymbol{\Psi}^{\ast} =
\boldsymbol{M} \boldsymbol{\Psi} \boldsymbol{M}^{\prime} . \$\$

The SVAR intercept is \$\$ \boldsymbol{\alpha}^{\ast} = \boldsymbol{M}
\boldsymbol{\alpha} . \$\$

## References

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), \_Handbook
of structural equation modeling\_ (2nd ed.). The Guilford Press.

## See also

\[SVAR2VAR()\], \[VAR2CTVAR()\]

Other Parameter Transformation Functions:
[`CTVAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2SVAR.md),
[`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md),
[`SVAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2CTVAR.md),
[`SVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md),
[`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Example 1: VAR(1) to SVAR(1)
alpha <- c(0.31, 0.23)
beta <- list(
  matrix(
    data = c(
      0.91, 0.05,
      0.05, 0.91
    ),
    nrow = 2
  )
)
psi <- matrix(
  data = c(
    2.54, 0.19,
    0.19, 2.97
  ),
  nrow = 2
)
psi_l <- t(x = chol(x = psi))
VAR2SVAR(
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  delta_t = 1.0
)
#> $alpha_star
#> [1] 0.3277616 0.2347384
#> 
#> $beta_0_star
#>             [,1]        [,2]
#> [1,] -0.10222868  0.06056202
#> [2,]  0.06056202 -0.10222868
#> 
#> $beta_star
#> $beta_star[[1]]
#>             [,1]         [,2]
#> [1,] 1.00000e+00 7.693028e-18
#> [2,] 1.67152e-18 1.000000e+00
#> 
#> 
#> $psi_star_l
#>             [,1]     [,2]
#> [1,]  1.75253916 0.000000
#> [2,] -0.07776184 1.893721
#> 

# Example 2: VAR(2) to SVAR(2)
alpha <- c(0.31, 0.23)
beta <- list(
  matrix(
    data = c(
      0.50, 0.10,
      0.05, 0.40
    ),
    nrow = 2
  ),
  matrix(
    data = c(
      -0.20, 0.05,
      0.03, -0.15
    ),
    nrow = 2
  )
)
psi <- matrix(
  data = c(
    2.54, 0.19,
    0.19, 2.97
  ),
  nrow = 2
)
psi_l <- t(x = chol(x = psi))
VAR2SVAR(
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  delta_t = 1.0
)
#> $alpha_star
#> [1] 1.873684 2.157895
#> 
#> $beta_0_star
#>           [,1]      [,2]
#> [1,] -4.263158 -1.052632
#> [2,] -1.754386 -6.017544
#> 
#> $beta_star
#> $beta_star[[1]]
#>          [,1]      [,2]
#> [1,] 2.736842 0.6842105
#> [2,] 1.578947 2.8947368
#> 
#> $beta_star[[2]]
#>               [,1]          [,2]
#> [1,] -1.000000e+00 -2.746341e-17
#> [2,]  8.375367e-18 -1.000000e+00
#> 
#> 
#> $psi_star_l
#>          [,1]     [,2]
#> [1,] 8.703806  0.00000
#> [2,] 6.061814 11.04586
#> 
```
