# Convert VAR Parameters to CTVAR Parameters

This function converts vector autoregressive (VAR) parameters to
continuous-time vector autoregressive (CTVAR) parameters using the VAR
to SVAR transformation in Table 1, block D, and the SVAR to CTVAR
transformation in Table 1, block C, of Chow et al. (2023).

## Usage

``` r
VAR2CTVAR(alpha, beta, psi_l, delta_t = 1)
```

## Arguments

- alpha:

  Numeric vector of length \\(q\\). VAR intercept vector.

- beta:

  List of length \\(p\\). Numeric \\(q \times q\\) VAR lag matrices, in
  lag order.

- psi_l:

  Numeric \\(q \times q\\) matrix. Lower triangular factor of the VAR
  innovation covariance matrix.

- delta_t:

  Positive finite numeric scalar. Sampling interval \\(\Delta t\\).

## Value

Returns a list of CTVAR model parameters: - \`iota\`: Numeric vector.
Constant term for the CTVAR dynamic model. - \`phi\`: List. A list of
numeric matrices containing the CTVAR derivative coefficient matrices
\\(\boldsymbol{S}\_{0}, \ldots, \boldsymbol{S}\_{p - 1}\\). - \`psi_l\`:
Numeric matrix. Lower triangular factor of the interval innovation
covariance \\(\boldsymbol{\Psi}(\Delta t)\\). - \`sigma_l\`: Numeric
matrix. Lower triangular factor of the continuous-time diffusion
covariance entering the highest derivative.

## Details

The coefficient mapping uses a backward finite-difference approximation.
For an exact first-order state space conversion, see
\[simStateSpace::SSM2LinSDE()\].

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

The SVAR to CTVAR transformation solves for the CTVAR derivative
coefficient matrices \\(\boldsymbol{S}\_{0}, \ldots,
\boldsymbol{S}\_{p - 1}\\) using \$\$ \boldsymbol{\beta}\_{0}^{\ast} =
\boldsymbol{I} + \sum\_{m = 0}^{p} \boldsymbol{S}\_{m} \Delta t^{-m}
\$\$ and \$\$ \boldsymbol{\beta}\_{j}^{\ast} = \left( -1 \right)^{j}
\sum\_{m = j}^{p} {m \choose j} \boldsymbol{S}\_{m} \Delta t^{-m}, \quad
j = 1, \ldots, p, \$\$ where \\(\boldsymbol{S}\_{p} =
-\boldsymbol{I}\\).

The returned \`phi\` is a list containing the CTVAR derivative
coefficient matrices. \`phi\[\[1\]\]\` is \\(\boldsymbol{S}\_{0}\\),
\`phi\[\[2\]\]\` is \\(\boldsymbol{S}\_{1}\\), and \`phi\[\[p\]\]\` is
\\(\boldsymbol{S}\_{p - 1}\\). The implied matrix \\(\boldsymbol{S}\_{p}
= -\boldsymbol{I}\\) is not returned.

For a first-order CTVAR model, \`phi\[\[1\]\]\` is
\\(\boldsymbol{S}\_{0}\\), the continuous-time drift matrix.

Table 1C recovers interval covariance \\(\Psi(\Delta t)\\), returned as
\`psi_l\`. The continuous-time diffusion factor \`sigma_l\` is recovered
by inverting Equation (5) for the derivative companion drift, with noise
entering the highest derivative. This extra inversion extends Table 1C.
Inputs with no unique positive-semidefinite diffusion are rejected.

\`sigma_l\` is continuous-time diffusion; \`psi_l\` is interval noise.

## References

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), \_Handbook
of structural equation modeling\_ (2nd ed.). The Guilford Press.

## See also

\[VAR2SVAR()\], \[SVAR2CTVAR()\], \[CTVAR2VAR()\],
\[simStateSpace::SSM2LinSDE()\]

Other Parameter Transformation Functions:
[`CTVAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2SVAR.md),
[`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md),
[`SVAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2CTVAR.md),
[`SVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md),
[`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Example 1: VAR(1) to CTVAR(1)
alpha <- c(0.20, -0.10)

beta <- list(
  matrix(
    data = c(
      0.90, 0.05,
      0.05, 0.90
    ),
    nrow = 2
  )
)

psi <- matrix(
  data = c(
    1.00, 0.20,
    0.20, 0.80
  ),
  nrow = 2
)

psi_l <- t(x = chol(x = psi))

VAR2CTVAR(
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  delta_t = 1.0
)
#> $iota
#> [1]  0.2291022 -0.1238390
#> 
#> $phi
#> $phi[[1]]
#>            [,1]       [,2]
#> [1,] -0.1145511  0.0619195
#> [2,]  0.0619195 -0.1145511
#> 
#> 
#> $sigma_l
#>           [,1]      [,2]
#> [1,] 1.0520160 0.0000000
#> [2,] 0.1559527 0.9266241
#> 
#> $psi_l
#>      [,1]      [,2]
#> [1,]  1.0 0.0000000
#> [2,]  0.2 0.8717798
#> 

# For a first-order CTVAR, phi[[1]] is S_0,
# the continuous-time drift matrix.

# Example 2: VAR(2) to CTVAR(2)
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

VAR2CTVAR(
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  delta_t = 1.0
)
#> $iota
#> [1] 0.5789474 0.5263158
#> 
#> $phi
#> $phi[[1]]
#>            [,1]       [,2]
#> [1,] -3.5263158 -0.3684211
#> [2,] -0.1754386 -5.1228070
#> 
#> $phi[[2]]
#>            [,1]       [,2]
#> [1,] -0.7368421 -0.6842105
#> [2,] -1.5789474 -0.8947368
#> 
#> 
#> $sigma_l
#>          [,1]     [,2]
#> [1,] 2.816097 0.000000
#> [2,] 2.307176 2.461765
#> 
#> $psi_l
#>           [,1]      [,2]
#> [1,] 0.8366600 0.0000000
#> [2,] 0.1195229 0.7653197
#> 

# For a CTVAR(2), phi is a list with S_0 and S_1.

# Example 3: VAR(2) with zero intercept and zero innovation covariance
alpha <- c(0.00, 0.00)

beta <- list(
  matrix(
    data = c(
      0.40, 0.05,
      0.02, 0.30
    ),
    nrow = 2
  ),
  matrix(
    data = c(
      -0.25, 0.04,
      0.01, -0.20
    ),
    nrow = 2
  )
)

psi_l <- matrix(
  data = 0.0,
  nrow = 2,
  ncol = 2
)

VAR2CTVAR(
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  delta_t = 1.0
)
#> $iota
#> [1] 0 0
#> 
#> $phi
#> $phi[[1]]
#>            [,1]        [,2]
#> [1,] -3.4092742 -0.06048387
#> [2,] -0.2318548 -4.51209677
#> 
#> $phi[[2]]
#>            [,1]       [,2]
#> [1,]  0.3770161 -0.1411290
#> [2,] -0.5745968  0.4717742
#> 
#> 
#> $sigma_l
#>      [,1] [,2]
#> [1,]    0    0
#> [2,]    0    0
#> 
#> $psi_l
#>      [,1] [,2]
#> [1,]    0    0
#> [2,]    0    0
#> 
```
