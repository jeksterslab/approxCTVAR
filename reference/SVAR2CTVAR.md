# Convert SVAR Parameters to CTVAR Parameters

This function converts structural vector autoregressive (SVAR)
parameters to continuous-time vector autoregressive (CTVAR) parameters
using the SVAR to CTVAR transformation in Table 1, block C, of Chow et
al. (2023).

## Usage

``` r
SVAR2CTVAR(alpha_star, beta_0_star, beta_star, psi_star_l, delta_t = 1)
```

## Arguments

- alpha_star:

  Numeric vector of length \\(q\\). SVAR intercept vector
  \\(\boldsymbol{\alpha}^{\ast}\\).

- beta_0_star:

  Numeric \\(q \times q\\) matrix. Contemporaneous SVAR matrix
  \\(\boldsymbol{\beta}\_{0}^{\ast}\\).

- beta_star:

  List of length \\(p\\). Numeric \\(q \times q\\) SVAR lag matrices, in
  lag order, \\(\boldsymbol{\beta}\_{1}^{\ast}, \ldots,
  \boldsymbol{\beta}\_{p}^{\ast}\\).

- psi_star_l:

  Numeric \\(q \times q\\) matrix. Lower triangular factor of the SVAR
  innovation covariance matrix: \`psi_star_l matrix \`psi_star\`, use
  \`t(chol(psi_star))\`. Zero and positive-semidefinite covariances are
  allowed.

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

Let \\(p\\) be the highest derivative order of the CTVAR model and the
corresponding SVAR order. The SVAR to CTVAR transformation solves for
the CTVAR derivative coefficient matrices \\(\boldsymbol{S}\_{0},
\ldots, \boldsymbol{S}\_{p - 1}\\) using \$\$
\boldsymbol{\beta}\_{0}^{\ast} = \boldsymbol{I} + \sum\_{m = 0}^{p}
\boldsymbol{S}\_{m} \Delta t^{-m} \$\$ and \$\$
\boldsymbol{\beta}\_{j}^{\ast} = \left( -1 \right)^{j} \sum\_{m = j}^{p}
{m \choose j} \boldsymbol{S}\_{m} \Delta t^{-m}, \quad j = 1, \ldots, p,
\$\$ where \\(\boldsymbol{S}\_{p} = -\boldsymbol{I}\\). The final SVAR
lag matrix must equal \\((-1)^{p + 1} \Delta t^{-p} \boldsymbol{I}\\),
and \\(\boldsymbol{I} - \boldsymbol{\beta}\_{0}^{\ast}\\) must be
nonsingular.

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

\[VAR2CTVAR()\], \[CTVAR2SVAR()\], \[simStateSpace::SSM2LinSDE()\]

Other Parameter Transformation Functions:
[`CTVAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2SVAR.md),
[`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md),
[`SVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md),
[`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md),
[`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Example 1: SVAR(1) to CTVAR(1)
alpha_star <- c(0.32, 0.23)
beta_0_star <- matrix(
  data = c(
    -0.10, 0.05,
    0.05, -0.10
  ),
  nrow = 2,
  ncol = 2
)
beta_star <- list(
  matrix(
    data = c(
      1.0, 0.0,
      0.0, 1.0
    ),
    nrow = 2,
    ncol = 2
  )
)
psi_star <- matrix(
  data = c(
    3.06, -0.08,
    -0.08, 3.58
  ),
  nrow = 2,
  ncol = 2
)
psi_star_l <- t(x = chol(x = psi_star))
SVAR2CTVAR(
  alpha_star = alpha_star,
  beta_0_star = beta_0_star,
  beta_star = beta_star,
  psi_star_l = psi_star_l,
  delta_t = 1.0
)
#> $iota
#> [1] 0.32 0.23
#> 
#> $phi
#> $phi[[1]]
#>       [,1]  [,2]
#> [1,] -0.10  0.05
#> [2,]  0.05 -0.10
#> 
#> 
#> $sigma_l
#>            [,1]     [,2]
#> [1,] 1.67164543 0.000000
#> [2,] 0.03361607 1.807874
#> 
#> $psi_l
#>           [,1]     [,2]
#> [1,] 1.5935843 0.000000
#> [2,] 0.1154275 1.719543
#> 

# For a first-order CTVAR, phi[[1]] is S_0,
# the continuous-time drift matrix.

# Example 2: SVAR(2) to CTVAR(2)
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
SVAR2CTVAR(
  alpha_star = svar$alpha_star,
  beta_0_star = svar$beta_0_star,
  beta_star = svar$beta_star,
  psi_star_l = svar$psi_star_l,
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
```
