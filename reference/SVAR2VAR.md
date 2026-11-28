# Convert SVAR Parameters to VAR Parameters

This function converts structural vector autoregressive (SVAR)
parameters to vector autoregressive (VAR) parameters.

## Usage

``` r
SVAR2VAR(alpha_star, beta_0_star, beta_star, psi_star_l)
```

## Arguments

- alpha_star:

  Numeric vector of length \\(q\\). SVAR intercept vector.

- beta_0_star:

  Numeric \\(q \times q\\) matrix. Contemporaneous SVAR matrix.

- beta_star:

  List of length \\(p\\). Numeric \\(q \times q\\) SVAR lag matrices, in
  lag order.

- psi_star_l:

  Numeric \\(q \times q\\) matrix. Lower triangular factor of the SVAR
  innovation covariance matrix.

## Value

Returns a list of VAR model parameters: - \`alpha\`: Numeric vector. VAR
intercept vector. - \`beta\`: List. A list of numeric matrices
containing the VAR lag matrices. - \`psi_l\`: Numeric matrix. Lower
triangular factor of the VAR innovation covariance matrix.

## Details

The SVAR model is written as \$\$ \boldsymbol{y}\_{t} =
\boldsymbol{\alpha}^{\ast} + \boldsymbol{\beta}\_{0}^{\ast}
\boldsymbol{y}\_{t} + \sum\_{j = 1}^{p} \boldsymbol{\beta}\_{j}^{\ast}
\boldsymbol{y}\_{t - j} + \boldsymbol{\gamma}\_{t}^{\ast}. \$\$

Let \$\$ \boldsymbol{M} = \boldsymbol{I} -
\boldsymbol{\beta}\_{0}^{\ast}. \$\$

The corresponding reduced-form VAR parameters are \$\$
\boldsymbol{\alpha} = \boldsymbol{M}^{-1} \boldsymbol{\alpha}^{\ast},
\$\$ \$\$ \boldsymbol{\beta}\_{j} = \boldsymbol{M}^{-1}
\boldsymbol{\beta}\_{j}^{\ast}, \quad j = 1, \ldots, p, \$\$ and \$\$
\boldsymbol{\Psi} = \boldsymbol{M}^{-1} \boldsymbol{\Psi}^{\ast}
\boldsymbol{M}^{-\prime}. \$\$

This transformation requires \\(\boldsymbol{I} -
\boldsymbol{\beta}\_{0}^{\ast}\\) to be nonsingular.

## References

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), \_Handbook
of structural equation modeling\_ (2nd ed.). The Guilford Press.

## See also

\[VAR2SVAR()\], \[SVAR2CTVAR()\]

Other Parameter Transformation Functions:
[`CTVAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2SVAR.md),
[`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md),
[`SVAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2CTVAR.md),
[`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md),
[`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Example 1: SVAR(1) to VAR(1)
alpha_star <- c(0.31, 0.23)

beta_0_star <- matrix(
  data = c(
    -0.10, 0.05,
    0.05, -0.10
  ),
  nrow = 2
)

beta_star <- list(
  diag(x = 2)
)

psi_star <- matrix(
  data = c(
    3.06, -0.08,
    -0.08, 3.58
  ),
  nrow = 2
)

psi_star_l <- t(x = chol(x = psi_star))

out <- SVAR2VAR(
  alpha_star = alpha_star,
  beta_0_star = beta_0_star,
  beta_star = beta_star,
  psi_star_l = psi_star_l
)

out$alpha
#> [1] 0.2919255 0.2223602
out$beta
#> [[1]]
#>            [,1]       [,2]
#> [1,] 0.91097308 0.04140787
#> [2,] 0.04140787 0.91097308
#> 
out$psi_l
#>           [,1]     [,2]
#> [1,] 1.5935843 0.000000
#> [2,] 0.1154275 1.719543

# Example 2: VAR(2) to SVAR(2), then back to VAR(2)
alpha <- c(0.10, 0.05)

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
    0.70, 0.10,
    0.10, 0.60
  ),
  nrow = 2
)

psi_l <- t(x = chol(x = psi))

svar <- VAR2SVAR(
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  delta_t = 1.0
)

out <- SVAR2VAR(
  alpha_star = svar$alpha_star,
  beta_0_star = svar$beta_0_star,
  beta_star = svar$beta_star,
  psi_star_l = svar$psi_star_l
)

out$alpha
#> [1] 0.10 0.05
out$beta
#> [[1]]
#>      [,1] [,2]
#> [1,]  0.5 0.05
#> [2,]  0.1 0.40
#> 
#> [[2]]
#>       [,1]  [,2]
#> [1,] -0.20  0.03
#> [2,]  0.05 -0.15
#> 
out$psi_l
#>           [,1]      [,2]
#> [1,] 0.8366600 0.0000000
#> [2,] 0.1195229 0.7653197

# Example 3: SVAR(2) with zero intercept and zero innovation covariance
alpha_star <- c(0.00, 0.00)

beta_0_star <- matrix(
  data = c(
    -3.00, 0.00,
    0.00, -4.00
  ),
  nrow = 2
)

beta_star <- list(
  matrix(
    data = c(
      2.00, 0.05,
      0.02, 2.00
    ),
    nrow = 2
  ),
  -diag(x = 2)
)

psi_star_l <- matrix(
  data = 0.0,
  nrow = 2,
  ncol = 2
)

out <- SVAR2VAR(
  alpha_star = alpha_star,
  beta_0_star = beta_0_star,
  beta_star = beta_star,
  psi_star_l = psi_star_l
)

out$alpha
#> [1] 0 0
out$beta
#> [[1]]
#>      [,1]  [,2]
#> [1,] 0.50 0.005
#> [2,] 0.01 0.400
#> 
#> [[2]]
#>       [,1] [,2]
#> [1,] -0.25  0.0
#> [2,]  0.00 -0.2
#> 
out$psi_l
#>      [,1] [,2]
#> [1,]    0    0
#> [2,]    0    0
```
