# Convert CTVAR Parameters to VAR Parameters

This function converts continuous-time vector autoregressive (CTVAR)
parameters to reduced-form vector autoregressive (VAR) parameters using
a backward finite-difference approximation.

## Usage

``` r
CTVAR2VAR(iota, phi, sigma_l, delta_t = 1)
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

Returns a list of VAR model parameters: - \`alpha\`: Numeric vector. VAR
intercept vector. - \`beta\`: List. A list of numeric matrices
containing the VAR lag matrices. - \`psi_l\`: Numeric matrix. Lower
triangular factor of the VAR innovation covariance matrix.

## Details

The transformation combines \[CTVAR2SVAR()\] (Table 1, block B, of Chow
et al., 2023) with \[SVAR2VAR()\] (Equation 17). Coefficients and
intercept follow the finite-difference approximation; the innovation
covariance follows Equation (22).

With the CTVAR coefficient matrices \\(\boldsymbol{S}\_{0}, \ldots,
\boldsymbol{S}\_{p - 1}\\) in \`phi\` and \\(\boldsymbol{S}\_{p} =
-\boldsymbol{I}\\), let \$\$ \boldsymbol{M} = \boldsymbol{I} -
\boldsymbol{\beta}\_{0}^{\ast} = \Delta t^{-p} \boldsymbol{I} - \sum\_{m
= 0}^{p - 1} \boldsymbol{S}\_{m} \Delta t^{-m} . \$\$

The VAR(\\(p\\)) model \$\$ \boldsymbol{y}\_{t} = \boldsymbol{\alpha} +
\sum\_{j = 1}^{p} \boldsymbol{\beta}\_{j} \boldsymbol{y}\_{t - j} +
\boldsymbol{\varepsilon}\_{t}, \quad \boldsymbol{\varepsilon}\_{t} \sim
\mathcal{N} \left( \boldsymbol{0}, \boldsymbol{\Psi} \right) \$\$ has
the intercept \$\$ \boldsymbol{\alpha} = \boldsymbol{M}^{-1}
\boldsymbol{\iota}, \$\$ the lag matrices \$\$ \boldsymbol{\beta}\_{j} =
\left( -1 \right)^{j} \boldsymbol{M}^{-1} \sum\_{m = j}^{p} {m \choose
j} \boldsymbol{S}\_{m} \Delta t^{-m}, \quad j = 1, \ldots, p, \$\$ and
the innovation covariance matrix \$\$ \boldsymbol{\Psi} =
\boldsymbol{\Psi}(\Delta t), \$\$ the accumulated diffusion covariance
over \\(\Delta t\\) (Equation 5), projected onto the observed variables
for higher orders and computed exactly with
\[simStateSpace::LinSDECovDeltaT()\]. The matrix \\(\boldsymbol{M}\\)
must be nonsingular.

For exact sampling of the derivative state, use
\[simStateSpace::CTVAR2SSM()\]. For orders above one, this generally
requires a state space representation.

## References

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), \_Handbook
of structural equation modeling\_ (2nd ed.). The Guilford Press.

## See also

\[CTVAR2SVAR()\], \[SVAR2VAR()\], \[VAR2CTVAR()\],
\[simStateSpace::CTVAR2SSM()\]

Other Parameter Transformation Functions:
[`CTVAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2SVAR.md),
[`SVAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2CTVAR.md),
[`SVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md),
[`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md),
[`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Example 1: CTVAR(1) to VAR(1)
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
CTVAR2VAR(
  iota = iota,
  phi = phi,
  sigma_l = sigma_l,
  delta_t = 1.0
)
#> $alpha
#> [1] 0.3010352 0.2227743
#> 
#> $beta
#> $beta[[1]]
#>            [,1]       [,2]
#> [1,] 0.91097308 0.04140787
#> [2,] 0.04140787 0.91097308
#> 
#> 
#> $psi_l
#>           [,1]     [,2]
#> [1,] 1.5923846 0.000000
#> [2,] 0.1176299 1.719563
#> 

# Example 2: CTVAR(2) to VAR(2)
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
CTVAR2VAR(
  iota = iota,
  phi = phi,
  sigma_l = sigma_l,
  delta_t = 1.0
)
#> $alpha
#> [1] 0.2373792 0.1761547
#> 
#> $beta
#> $beta[[1]]
#>            [,1]       [,2]
#> [1,] 1.64625850 0.06802721
#> [2,] 0.06802721 1.64625850
#> 
#> $beta[[2]]
#>            [,1]       [,2]
#> [1,] -0.7160759 -0.0358038
#> [2,] -0.0358038 -0.7160759
#> 
#> 
#> $psi_l
#>            [,1]      [,2]
#> [1,] 0.85637465 0.0000000
#> [2,] 0.04062557 0.9261701
#> 
```
