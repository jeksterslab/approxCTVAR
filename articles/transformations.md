# Transformations between Discrete-Time and Continuous-Time Models

## Model

Continuous-time and discrete-time coefficients describe change on
different scales. This vignette follows the notation and transformations
in Chow et al. (2023), especially Equations (4)–(7), (19)–(22), and
Table 1. We distinguish exact sampling from a backward finite-difference
approximation. Throughout, $`h = \Delta t > 0`$ is the sampling interval
in the time units of the continuous-time model.

Consider a first-order linear stochastic differential equation (SDE):
``` math
\begin{equation}
  \mathrm{d}\boldsymbol{\eta}(t) = \left[\boldsymbol{\iota} + \boldsymbol{\Phi}
    \boldsymbol{\eta}(t)\right] \, \mathrm{d}t +
      \boldsymbol{L}\, \mathrm{d}\boldsymbol{W}(t),
\end{equation}
```
where $`\boldsymbol{\iota}`$ is the intercept, $`\boldsymbol{\Phi}`$ the
drift, and
$`\boldsymbol{\Sigma} = \boldsymbol{L}\boldsymbol{L}^{\prime}`$ the
diffusion covariance. The exactly sampled state-space dynamic model is
``` math
\begin{equation}
  \boldsymbol{\eta}_{t} = \boldsymbol{\alpha}_{h} + \boldsymbol{\beta}_{h}
    \boldsymbol{\eta}_{t - h} + \boldsymbol{\epsilon}_{t},
  \qquad
  \boldsymbol{\epsilon}_{t}\sim \mathcal{N}\left(\boldsymbol{0}, \boldsymbol{\Psi}_{h}\right).
\end{equation}
```

The transformations apply to the dynamic model. A measurement equation,
measurement error, initial-state distribution, and sample size are
specified separately when simulating observations.

| Task | Function | Interpretation |
|:---|:---|:---|
| Linear SDE to sampled state space | `LinSDE2SSM()` | Exact interval integration |
| Sampled state space to linear SDE | `SSM2LinSDE()` | Principal-logarithm embedding, when admissible |
| Higher-order CTVAR to state space | `CTVAR2SSM()` | Exact sampling of the derivative state |
| VAR to normalized SVAR | [`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md) | Table 1D algebra |
| SVAR to VAR | [`SVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md) | Structural to reduced-form algebra |
| CTVAR to SVAR or VAR | [`CTVAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2SVAR.md), [`CTVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md) | Backward-difference coefficients |
| SVAR or VAR to CTVAR | [`SVAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2CTVAR.md), [`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md) | Inverse difference mapping plus diffusion recovery |

## Exact sampling of a linear SDE

Exact sampling uses
``` math
\begin{align}
  \boldsymbol{\beta}_{h} &= \exp\left(\boldsymbol{\Phi} h\right), \\
  \boldsymbol{\alpha}_{h} &= \int_{0}^{h}
    \exp\left(\boldsymbol{\Phi} s\right)\boldsymbol{\iota}\, \mathrm{d}s, \\
  \boldsymbol{\Psi}_{h} &= \int_{0}^{h}
    \exp\left(\boldsymbol{\Phi} s\right)\boldsymbol{\Sigma}
    \exp\left(\boldsymbol{\Phi}^{\prime} s\right)\, \mathrm{d}s.
\end{align}
```
The implementation evaluates these integrals with block matrix
exponentials. It also works when the drift is singular, including
Brownian motion with drift. \`\`Exact’’ refers to the model mapping;
numerical floating-point error remains.

### Parameters

\
`iota`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.3``, ``-``0.1``)`\
`phi`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``-``0.4``,`\
`    ``0.1``,`\
`    ``0.2``,`\
`    ``-``0.6`\
`  ``)``,`\
`  nrow ``=`` ``2`\
`)`\
`sigma`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``1.0``,`\
`    ``0.2``,`\
`    ``0.2``,`\
`    ``0.7`\
`  ``)``,`\
`  nrow ``=`` ``2`\
`)`\
`sigma_l`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(``x ``=`` `[`chol`](https://rdrr.io/r/base/chol.html)`(``x ``=`` ``sigma``)``)`\
`delta_t`` ``<-`` ``0.5`

### Transformation

\
`ssm`` ``<-`` ``simStateSpace``::`[`LinSDE2SSM`](https://jeksterslab.github.io/simStateSpace//reference/LinSDE2SSM.html)`(`\
`  iota ``=`` ``iota``,`\
`  phi ``=`` ``phi``,`\
`  sigma_l ``=`` ``sigma_l``,`\
`  delta_t ``=`` ``delta_t`\
`)`\
`ssm``$``alpha`\
`#>             [,1]`\
`#> [1,]  0.13393582`\
`#> [2,] -0.04004933`\
`ssm``$``beta`\
`#>            [,1]       [,2]`\
`#> [1,] 0.82071184 0.07797746`\
`#> [2,] 0.03898873 0.74273438`\
[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``ssm``$``psi_l``)`\
`#>           [,1]      [,2]`\
`#> [1,] 0.4209754 0.1005086`\
`#> [2,] 0.1005086 0.2673669`

Arguments ending in `_l` contain **lower covariance factors**, not
covariance matrices. Use `t(chol(sigma))` for a positive-definite
covariance, and `tcrossprod(sigma_l)` to recover it. Zero and
rank-deficient covariances are allowed when a suitable lower factor is
supplied; ordinary [`chol()`](https://rdrr.io/r/base/chol.html) itself
requires positive definiteness.

### Recovering continuous-time parameters

\
`recovered`` ``<-`` ``simStateSpace``::`[`SSM2LinSDE`](https://jeksterslab.github.io/simStateSpace//reference/SSM2LinSDE.html)`(`\
`  alpha ``=`` ``ssm``$``alpha``,`\
`  beta ``=`` ``ssm``$``beta``,`\
`  psi_l ``=`` ``ssm``$``psi_l``,`\
`  delta_t ``=`` ``delta_t`\
`)`\
`recovered``$``phi`\
`#>      [,1] [,2]`\
`#> [1,] -0.4  0.2`\
`#> [2,]  0.1 -0.6`\
[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``recovered``$``sigma_l``)`\
`#>      [,1] [,2]`\
`#> [1,]  1.0  0.2`\
`#> [2,]  0.2  0.7`\
[`stopifnot`](https://rdrr.io/r/base/stopifnot.html)`(`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(``x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(``target ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``recovered``$``iota``)``, current ``=`` ``iota``)``)``,`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(``x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(``target ``=`` ``recovered``$``phi``, current ``=`` ``phi``)``)``,`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(``x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(``target ``=`` `[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``recovered``$``sigma_l``)``, current ``=`` ``sigma``)``)`\
`)`

`SSM2LinSDE()` uses
$`\boldsymbol{\Phi} = \log\left(\boldsymbol{\beta}_{h}\right) / h`$ on
the principal matrix-logarithm branch and solves the integral equations
for the intercept and diffusion. A valid discrete-time covariance need
not produce a positive-semidefinite continuous-time diffusion. The
function rejects such inputs, nonreal logarithms beyond `tol`, and
nonunique integral inversions. It does not search alternative logarithm
branches or resolve sampling aliasing. Thus, a forward/inverse round
trip recovers the original drift only when it lies on the selected
branch.

`ExpMat()` and `LogMat()` expose the corresponding matrix operations:

\
`simStateSpace``::`[`ExpMat`](https://jeksterslab.github.io/simStateSpace//reference/ExpMat.html)`(``x ``=`` ``phi`` ``*`` ``delta_t``)`\
`#>            [,1]       [,2]`\
`#> [1,] 0.82071184 0.07797746`\
`#> [2,] 0.03898873 0.74273438`\
`simStateSpace``::`[`LogMat`](https://jeksterslab.github.io/simStateSpace//reference/LogMat.html)`(``x ``=`` ``ssm``$``beta``)`` ``/`` ``delta_t`\
`#>      [,1] [,2]`\
`#> [1,] -0.4  0.2`\
`#> [2,]  0.1 -0.6`

## VAR and SVAR transformations

A vector autoregressive model of order $`p`$, VAR($`p`$), is
``` math
\begin{equation}
  \boldsymbol{y}_{t} = \boldsymbol{\alpha} +
      \sum_{j = 1}^{p}\boldsymbol{\beta}_{j}\boldsymbol{y}_{t - jh} +
      \boldsymbol{\epsilon}_{t},
\end{equation}
```
and a structural vector autoregressive model, SVAR($`p`$), is
``` math
\begin{equation}
  \boldsymbol{y}_{t} = \boldsymbol{\alpha}^{\ast} +
      \boldsymbol{\beta}_{0}^{\ast}\boldsymbol{y}_{t} +
      \sum_{j = 1}^{p}\boldsymbol{\beta}_{j}^{\ast}\boldsymbol{y}_{t - jh} +
      \boldsymbol{\epsilon}_{t}^{\ast}.
\end{equation}
```
Let $`\boldsymbol{M} = \boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast}`$.
Then
$`\boldsymbol{\alpha} = \boldsymbol{M}^{-1}\boldsymbol{\alpha}^{\ast}`$,
$`\boldsymbol{\beta}_{j} = \boldsymbol{M}^{-1}\boldsymbol{\beta}_{j}^{\ast}`$,
and
$`\boldsymbol{\Psi} = \boldsymbol{M}^{-1}\boldsymbol{\Psi}^{\ast}\left(\boldsymbol{M}^{-1}\right)^{\prime}`$.
[`SVAR2VAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md)
requires $`\boldsymbol{M}`$ to be nonsingular.

A reduced-form VAR does not uniquely identify a general SVAR.
[`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md)
chooses the specific Table 1D normalization
``` math
\begin{equation}
  \boldsymbol{M} = (-1)^{p + 1}h^{-p}\boldsymbol{\beta}_{p}^{-1},
  \qquad
  \boldsymbol{\beta}_{p}^{\ast} = (-1)^{p + 1}h^{-p}\boldsymbol{I}.
\end{equation}
```
The final lag matrix must therefore be nonsingular. The contemporaneous
matrix need not have a zero diagonal. This normalization alone does not
establish a causal interpretation.

\
`var`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  alpha ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.1``, ``-``0.1``)``,`\
`  beta ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.6``, ``0.1``, ``0.05``, ``0.5``)``, nrow ``=`` ``2``)``)``,`\
`  psi_l ``=`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``x ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.4``, ``0.3``)``)`\
`)`\
`svar`` ``<-`` ``approxCTVAR``::`[`VAR2SVAR`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md)`(`\
`  alpha ``=`` ``var``$``alpha``, beta ``=`` ``var``$``beta``,`\
`  psi_l ``=`` ``var``$``psi_l``, delta_t ``=`` ``delta_t`\
`)`\
`svar``$``beta_0_star`\
`#>            [,1]       [,2]`\
`#> [1,] -2.3898305  0.3389831`\
`#> [2,]  0.6779661 -3.0677966`\
`back`` ``<-`` ``approxCTVAR``::`[`SVAR2VAR`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2VAR.md)`(`\
`  alpha_star ``=`` ``svar``$``alpha_star``,`\
`  beta_0_star ``=`` ``svar``$``beta_0_star``,`\
`  beta_star ``=`` ``svar``$``beta_star``,`\
`  psi_star_l ``=`` ``svar``$``psi_star_l``,`\
`  delta_t ``=`` ``delta_t`\
`)`\
`` #> Error in `approxCTVAR::SVAR2VAR()`: ``\
`#> ! unused argument (delta_t = delta_t)`\
[`stopifnot`](https://rdrr.io/r/base/stopifnot.html)`(`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(``x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(``target ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``back``$``alpha``)``, current ``=`` ``var``$``alpha``)``)``,`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(``x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(``target ``=`` ``back``$``beta``, current ``=`` ``var``$``beta``)``)``,`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(``x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(``target ``=`` `[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``back``$``psi_l``)``, current ``=`` `[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``var``$``psi_l``)``)``)`\
`)`\
`#> Error:`\
`#> ! object 'back' not found`

## Finite-difference CTVAR transformations

For a continuous-time vector autoregressive model (CTVAR) of derivative
order $`p`$, `phi` is a list containing
$`\boldsymbol{S}_{0}, \ldots, \boldsymbol{S}_{p - 1}`$, with the implied
$`\boldsymbol{S}_{p} = -\boldsymbol{I}`$. These are derivative
coefficients, not VAR lag coefficients. Using the backward differences
of Equation (19) gives
``` math
\begin{align}
  \boldsymbol{\beta}_{0}^{\ast} &= \boldsymbol{I} +
    \sum_{m = 0}^{p}\boldsymbol{S}_{m} h^{-m}, \\
  \boldsymbol{\beta}_{j}^{\ast} &= (-1)^{j}
    \sum_{m = j}^{p}\binom{m}{j}\boldsymbol{S}_{m} h^{-m},
    \qquad j = 1, \ldots, p.
\end{align}
```
The constant term maps as
$`\boldsymbol{\alpha}^{\ast} = \boldsymbol{\iota}`$. Following Equation
(22), the structural covariance is
$`\boldsymbol{\Psi}^{\ast} = \boldsymbol{M}\boldsymbol{\Psi}_{h}\boldsymbol{M}^{\prime}`$.
For higher orders, the implementation obtains $`\boldsymbol{\Psi}_{h}`$
by projecting the integrated derivative-state covariance onto
$`\boldsymbol{y}`$. This covariance convention accompanies approximate
coefficients; it does not make the resulting observed VAR an exactly
sampled CTVAR.

\
`approx_svar`` ``<-`` ``approxCTVAR``::`[`CTVAR2SVAR`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2SVAR.md)`(`\
`  iota ``=`` ``iota``, phi ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``phi``)``,`\
`  sigma_l ``=`` ``sigma_l``, delta_t ``=`` ``delta_t`\
`)`\
`approx_var`` ``<-`` ``approxCTVAR``::`[`CTVAR2VAR`](https://jeksterslab.github.io/approxCTVAR/reference/CTVAR2VAR.md)`(`\
`  iota ``=`` ``iota``, phi ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``phi``)``,`\
`  sigma_l ``=`` ``sigma_l``, delta_t ``=`` ``delta_t`\
`)`\
`# Compare the approximate and exact first-order transitions.`\
`approx_var``$``beta``[[``1``]``]`\
`#>            [,1]       [,2]`\
`#> [1,] 0.83601286 0.06430868`\
`#> [2,] 0.03215434 0.77170418`\
`ssm``$``beta`\
`#>            [,1]       [,2]`\
`#> [1,] 0.82071184 0.07797746`\
`#> [2,] 0.03898873 0.74273438`

In the scalar first-order case, the approximate VAR coefficient is
$`\left(1 - \phi h\right)^{-1}`$, whereas the exact transition is
$`\exp\left(\phi h\right)`$. The difference decreases as the sampling
interval decreases:

\
`h`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``0.5``, ``0.1``, ``0.01``)`\
`drift`` ``<-`` ``-``0.4`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  delta_t ``=`` ``h``,`\
`  exact ``=`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``x ``=`` ``drift`` ``*`` ``h``)``,`\
`  backward_difference ``=`` ``1`` ``/`` ``(``1`` ``-`` ``drift`` ``*`` ``h``)`\
`)`\
`#>   delta_t     exact backward_difference`\
`#> 1    1.00 0.6703200           0.7142857`\
`#> 2    0.50 0.8187308           0.8333333`\
`#> 3    0.10 0.9607894           0.9615385`\
`#> 4    0.01 0.9960080           0.9960159`

The inverse functions undo this difference mapping.
[`SVAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/SVAR2CTVAR.md)
requires the normalized final structural lag displayed above.
[`VAR2CTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md)
first applies
[`VAR2SVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2SVAR.md).
Both return `psi_l` for interval noise and `sigma_l` for continuous-time
diffusion, recovered by an additional covariance-integral inversion.
This last step extends Table 1C, which recovers interval covariance
only. Inputs without uniquely recoverable positive-semidefinite
diffusion are rejected.

\
`ct`` ``<-`` ``approxCTVAR``::`[`VAR2CTVAR`](https://jeksterslab.github.io/approxCTVAR/reference/VAR2CTVAR.md)`(`\
`  alpha ``=`` ``approx_var``$``alpha``, beta ``=`` ``approx_var``$``beta``,`\
`  psi_l ``=`` ``approx_var``$``psi_l``, delta_t ``=`` ``delta_t`\
`)`\
`ct``$``phi`\
`#> [[1]]`\
`#>      [,1] [,2]`\
`#> [1,] -0.4  0.2`\
`#> [2,]  0.1 -0.6`\
[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``ct``$``psi_l``)`\
`#>           [,1]      [,2]`\
`#> [1,] 0.4209754 0.1005086`\
`#> [2,] 0.1005086 0.2673669`\
[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``ct``$``sigma_l``)`\
`#>      [,1] [,2]`\
`#> [1,]  1.0  0.2`\
`#> [2,]  0.2  0.7`\
[`stopifnot`](https://rdrr.io/r/base/stopifnot.html)`(`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(``x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(``target ``=`` ``ct``$``phi``[[``1``]``]``, current ``=`` ``phi``)``)``,`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(``x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(``target ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``ct``$``iota``)``, current ``=`` ``iota``)``)``,`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(``x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(``target ``=`` `[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``ct``$``sigma_l``)``, current ``=`` ``sigma``)``)`\
`)`

## Exact sampling of higher-order models

`CTVAR2SSM()` uses the state
``` math
\begin{equation}
  \boldsymbol{x} = \left(
    \boldsymbol{y}^{\prime},
    \left[\boldsymbol{y}^{(1)}\right]^{\prime},
    \ldots,
    \left[\boldsymbol{y}^{(p - 1)}\right]^{\prime}
  \right)^{\prime}.
\end{equation}
```
Its drift has identity blocks on the block superdiagonal and
$`\boldsymbol{S}_{0}, \ldots, \boldsymbol{S}_{p - 1}`$ on the last block
row. The intercept and diffusion enter the last derivative block. The
returned `lambda` selects $`\boldsymbol{y}`$ from the full state.

For example, consider a position driven by a noisy velocity. With zero
restoring and damping coefficients and diffusion variance $`4`$, the
exact transition and interval covariance are
``` math
\begin{equation}
  \boldsymbol{\beta}_{h} = \left( \begin{array}{cc} 1 & h \\ 0 & 1 \end{array} \right),
  \qquad
  \boldsymbol{\Psi}_{h} = 4
    \left( \begin{array}{cc} \frac{h^{3}}{3} & \frac{h^{2}}{2} \\ \frac{h^{2}}{2} & h \end{array} \right).
\end{equation}
```

\
`h`` ``<-`` ``0.5`\
`higher`` ``<-`` ``simStateSpace``::`[`CTVAR2SSM`](https://jeksterslab.github.io/simStateSpace//reference/CTVAR2SSM.html)`(`\
`  iota ``=`` ``0.3``,`\
`  phi ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`      data ``=`` ``0``,`\
`      nrow ``=`` ``1`\
`    ``)``,`\
`    `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`      data ``=`` ``0``,`\
`      nrow ``=`` ``1`\
`    ``)`\
`  ``)``,`\
`  sigma_l ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` ``2``,`\
`    nrow ``=`` ``1`\
`  ``)``,`\
`  delta_t ``=`` ``h`\
`)`\
`higher``$``alpha`\
`#>        [,1]`\
`#> [1,] 0.0375`\
`#> [2,] 0.1500`\
`higher``$``beta`\
`#>      [,1] [,2]`\
`#> [1,]    1  0.5`\
`#> [2,]    0  1.0`\
[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(``x ``=`` ``higher``$``psi_l``)`\
`#>           [,1] [,2]`\
`#> [1,] 0.1666667  0.5`\
`#> [2,] 0.5000000  2.0`\
`higher``$``lambda`\
`#>      [,1] [,2]`\
`#> [1,]    1    0`\
[`stopifnot`](https://rdrr.io/r/base/stopifnot.html)`(`\
`  `[`isTRUE`](https://rdrr.io/r/base/Logic.html)`(`\
`    x ``=`` `[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(`\
`      target ``=`` `[`tcrossprod`](https://rdrr.io/r/base/crossprod.html)`(`\
`        x ``=`` ``higher``$``psi_l`\
`      ``)``,`\
`      current ``=`` ``4`` ``*`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`        data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`          ``h``^``3`` ``/`` ``3``,`\
`          ``h``^``2`` ``/`` ``2``,`\
`          ``h``^``2`` ``/`` ``2``,`\
`          ``h`\
`        ``)``,`\
`        nrow ``=`` ``2`\
`      ``)`\
`    ``)`\
`  ``)`\
`)`

Keep the full derivative state when using this exact representation. In
general, eliminating the unobserved derivatives introduces
moving-average structure in the sampled observations; the result is not
an exact VAR($`p`$) in $`\boldsymbol{y}`$ alone.

`CompanionMat()` instead constructs a **VAR lag companion**, with lag
coefficients in its first block row and identity blocks on the block
subdiagonal. Its ordering differs from the derivative companion used
internally by `CTVAR2SSM()`.

\
`simStateSpace``::`[`CompanionMat`](https://jeksterslab.github.io/simStateSpace//reference/CompanionMat.html)`(`\
`  x ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`      data ``=`` ``0.6``,`\
`      nrow ``=`` ``1`\
`    ``)``,`\
`    `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`      data ``=`` ``-``0.1``,`\
`      nrow ``=`` ``1`\
`    ``)`\
`  ``)`\
`)`\
`#>      [,1] [,2]`\
`#> [1,]  0.6 -0.1`\
`#> [2,]  1.0  0.0`

## References

Chow, Sy-Miin, Diane Losardo, Jonathan J. Park, and Peter C. M.
Molenaar. 2023. “Continuous-Time Dynamic Models: Connections to
Structural Equation Models and Other Discrete-Time Models.” In *Handbook
of Structural Equation Modeling*, 2nd ed., edited by Rick H. Hoyle. The
Guilford Press.
