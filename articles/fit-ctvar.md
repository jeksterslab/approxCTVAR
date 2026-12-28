# Continuous-Time Parameters and Their Uncertainty from a Fitted Model

[`FitCTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)
takes the estimates of a discrete-time vector autoregressive (VAR) model
and their sampling covariance matrix, converts them to continuous-time
parameters, and gives a standard error and a confidence interval for
every converted quantity. The coefficients of a discrete-time model hold
only for the interval at which the data were collected, so conclusions
drawn from them can change with the interval (Kuiper and Ryan 2018; Ryan
and Hamaker 2022). The continuous-time parameters do not depend on the
interval, and they give the discrete-time coefficients at any other
interval (Oud and Jansen 2000; Voelkle et al. 2012).

## Model

The fitted model at the interval $`\Delta t`$ is
``` math
\boldsymbol{y}_{t} = \boldsymbol{\alpha} +
    \boldsymbol{\beta} \boldsymbol{y}_{t - \Delta t} +
    \boldsymbol{\epsilon}_{t},
  \qquad
  \boldsymbol{\epsilon}_{t} \sim \mathcal{N}\left(\boldsymbol{0}, \boldsymbol{\Psi}\right).
```
The continuous-time model is
``` math
\mathrm{d}\boldsymbol{y}(t) = \left[\boldsymbol{\iota} +
    \boldsymbol{\Phi} \boldsymbol{y}(t)\right] \mathrm{d}t +
    \boldsymbol{\Sigma}^{\frac{1}{2}} \mathrm{d}\boldsymbol{W}(t).
```

[`FitCTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)
converts by two routes. The exact route solves the stochastic
differential equation:
``` math
\begin{aligned}
  \boldsymbol{\Phi} &= \log\left(\boldsymbol{\beta}\right) / \Delta t, \\
  \boldsymbol{\beta}(h) &= \exp\left(\boldsymbol{\Phi} h\right), \\
  \boldsymbol{\Psi}(h) &= \int_{0}^{h} \exp\left(\boldsymbol{\Phi} s\right)
    \boldsymbol{\Sigma} \exp\left(\boldsymbol{\Phi}^{\prime} s\right) \mathrm{d}s.
\end{aligned}
```
The integral is computed with the matrix exponential of Van Loan (1978).
The approximate route uses the backward finite difference of Chow et al.
(2023):
``` math
\begin{aligned}
  \boldsymbol{\Phi} &= \left(\boldsymbol{I} - \boldsymbol{\beta}^{-1}\right) / \Delta t, \\
  \boldsymbol{\beta}(h) &= \left(\boldsymbol{I} - h \boldsymbol{\Phi}\right)^{-1}.
\end{aligned}
```

## A fitted model

[`FitCTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)
reads any fitted model with
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) methods, for example a
`dynr` or an `OpenMx` fit, or a list with the elements `coef` and
`vcov`. Here we simulate 1,000 daily observations of two variables and
fit a VAR(1) by least squares, one regression per variable (Lütkepohl
2005).

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``42``)`\
`n`` ``<-`` ``1000`\
`alpha`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``0.2``)`\
`beta`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.6``, ``0.2``, ``0.1``, ``0.5``)``, nrow ``=`` ``2``)`\
`psi`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.3``, ``0.05``, ``0.05``, ``0.4``)``, nrow ``=`` ``2``)`\
`noise`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n ``=`` ``2`` ``*`` ``n``)``, ncol ``=`` ``2``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``x ``=`` ``psi``)`\
`y`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``0``, nrow ``=`` ``n``, ncol ``=`` ``2``)`\
`y``[``1``, ``]`` ``<-`` `[`solve`](https://rdrr.io/r/base/solve.html)`(``a ``=`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``2``)`` ``-`` ``beta``, b ``=`` ``alpha``)`\
`for`` ``(``t`` ``in`` ``2``:``n``)`` ``{`\
`  ``y``[``t``, ``]`` ``<-`` ``alpha`` ``+`` ``beta`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``y``[``t`` ``-`` ``1``, ``]`` ``+`` ``noise``[``t``, ``]`\
`}`

The estimates get names, and the names are all that
[`FitCTVAR()`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)
needs to find them. The large-sample covariance matrix of the residual
covariances is
$`2 \boldsymbol{D}^{+} \left(\boldsymbol{\Psi} \otimes \boldsymbol{\Psi}\right) \boldsymbol{D}^{+ \prime} / n`$,
where $`\boldsymbol{D}^{+}`$ is the generalized inverse of the
duplication matrix, and it is independent of the coefficients (Lütkepohl
2005).

\
`x`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``1``, ``y``[``-``n``, ``]``)`\
`coefs`` ``<-`` `[`solve`](https://rdrr.io/r/base/solve.html)`(``a ``=`` `[`crossprod`](https://rdrr.io/r/base/crossprod.html)`(``x``)``, b ``=`` `[`crossprod`](https://rdrr.io/r/base/crossprod.html)`(``x``, ``y``[``-``1``, ``]``)``)`\
`resid`` ``<-`` ``y``[``-``1``, ``]`` ``-`` ``x`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``coefs`\
`psi_hat`` ``<-`` `[`crossprod`](https://rdrr.io/r/base/crossprod.html)`(``resid``)`` ``/`` ``(``n`` ``-`` ``1``)`\
`d_plus`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``0``, ``0``, ``0``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.5``, ``0.5``, ``0``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``, ``0``, ``1``)``)`\
`est`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``coefs``)``, ``psi_hat``[`[`lower.tri`](https://rdrr.io/r/base/lower.tri.html)`(``psi_hat``, diag ``=`` ``TRUE``)``]``)`\
[`names`](https://rdrr.io/r/base/names.html)`(``est``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"alpha_1"``, ``"beta_1_1"``, ``"beta_1_2"``,`\
`  ``"alpha_2"``, ``"beta_2_1"``, ``"beta_2_2"``,`\
`  ``"psi_1_1"``, ``"psi_2_1"``, ``"psi_2_2"`\
`)`\
`vcov_est`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``0``, nrow ``=`` ``9``, ncol ``=`` ``9``)`\
`vcov_est``[``1``:``6``, ``1``:``6``]`` ``<-`` `[`kronecker`](https://rdrr.io/r/base/kronecker.html)`(``psi_hat``, `[`solve`](https://rdrr.io/r/base/solve.html)`(`[`crossprod`](https://rdrr.io/r/base/crossprod.html)`(``x``)``)``)`\
`vcov_est``[``7``:``9``, ``7``:``9``]`` ``<-`` ``2`` ``*`` ``d_plus`` `[`%*%`](https://rdrr.io/r/base/matmult.html)\
`  `[`kronecker`](https://rdrr.io/r/base/kronecker.html)`(``psi_hat``, ``psi_hat``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`t`](https://rdrr.io/r/base/t.html)`(``d_plus``)`` ``/`` ``(``n`` ``-`` ``1``)`\
[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``vcov_est``)`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``est``)``, `[`names`](https://rdrr.io/r/base/names.html)`(``est``)``)`\
`fit`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``coef ``=`` ``est``, vcov ``=`` ``vcov_est``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``est``, se ``=`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`diag`](https://rdrr.io/r/base/diag.html)`(``vcov_est``)``)``)``, digits ``=`` ``3``)`\
`#>            est    se`\
`#> alpha_1  0.508 0.041`\
`#> beta_1_1 0.597 0.026`\
`#> beta_1_2 0.081 0.024`\
`#> alpha_2  0.199 0.046`\
`#> beta_2_1 0.191 0.030`\
`#> beta_2_2 0.508 0.027`\
`#> psi_1_1  0.301 0.013`\
`#> psi_2_1  0.052 0.011`\
`#> psi_2_2  0.388 0.017`

## Drift, diffusion, and other intervals

`beta` and `psi` are matrices of parameter names. The row of `beta` is
the outcome and the column is the predictor. Only the lower triangle of
`psi` is read, and `NA` fixes an element at zero.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`approxCTVAR`](https://github.com/jeksterslab/approxCTVAR)`)`\
`vars`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"x"``, ``"y"``)`\
`beta_names`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"beta_1_1"``, ``"beta_2_1"``, ``"beta_1_2"``, ``"beta_2_2"``)``,`\
`  nrow ``=`` ``2``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``vars``, ``vars``)`\
`)`\
`psi_names`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"psi_1_1"``, ``"psi_2_1"``, ``NA``, ``"psi_2_2"``)``,`\
`  nrow ``=`` ``2``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``vars``, ``vars``)`\
`)`\
`out`` ``<-`` `[`FitCTVAR`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)`(`\
`  object ``=`` ``fit``,`\
`  beta ``=`` ``beta_names``,`\
`  psi ``=`` ``psi_names``,`\
`  delta_t ``=`` ``1``,`\
`  intervals ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``1``, ``2``)`\
`)`\
`tab`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``out``)`\
`tab``[``tab``$``quantity`` ``==`` ``"drift"``, ``]`\
`#>                      name       route quantity interval row col        est`\
`#> 1        exact:drift[x,x]       exact    drift       NA   x   x -0.5408066`\
`#> 2        exact:drift[y,x]       exact    drift       NA   y   x  0.3520701`\
`#> 3        exact:drift[x,y]       exact    drift       NA   x   y  0.1489806`\
`#> 4        exact:drift[y,y]       exact    drift       NA   y   y -0.7054680`\
`#> 32 approximate:drift[x,x] approximate    drift       NA   x   x -0.7652196`\
`#> 33 approximate:drift[y,x] approximate    drift       NA   y   x  0.6630297`\
`#> 34 approximate:drift[x,y] approximate    drift       NA   x   y  0.2805650`\
`#> 35 approximate:drift[y,y] approximate    drift       NA   y   y -1.0753153`\
`#>            se  R        2.5%      97.5%`\
`#> 1  0.04817569 NA -0.63522924 -0.4463840`\
`#> 2  0.05934108 NA  0.23576369  0.4683764`\
`#> 3  0.04606263 NA  0.05869949  0.2392617`\
`#> 4  0.05679079 NA -0.81677592 -0.5941601`\
`#> 32 0.09439447 NA -0.95022941 -0.5802099`\
`#> 33 0.12702754 NA  0.41406027  0.9119991`\
`#> 34 0.09241167 NA  0.09944150  0.4616886`\
`#> 35 0.12435927 NA -1.31905499 -0.8315756`\
`tab``[``tab``$``quantity`` ``==`` ``"beta"`` ``&`` ``tab``$``row`` ``==`` ``"y"`` ``&`` ``tab``$``col`` ``==`` ``"x"``, ``]`\
`#>                          name       route quantity interval row col       est`\
`#> 9        exact:beta(0.5)[y,x]       exact     beta      0.5   y   x 0.1292284`\
`#> 16         exact:beta(1)[y,x]       exact     beta      1.0   y   x 0.1906702`\
`#> 23         exact:beta(2)[y,x]       exact     beta      2.0   y   x 0.2105835`\
`#> 40 approximate:beta(0.5)[y,x] approximate     beta      0.5   y   x 0.1594224`\
`#> 47   approximate:beta(1)[y,x] approximate     beta      1.0   y   x 0.1906702`\
`#> 54   approximate:beta(2)[y,x] approximate     beta      2.0   y   x 0.1834516`\
`#>            se  R       2.5%     97.5%`\
`#> 9  0.02080601 NA 0.08844932 0.1700074`\
`#> 16 0.02978145 NA 0.13229961 0.2490407`\
`#> 23 0.03253813 NA 0.14680992 0.2743570`\
`#> 40 0.02596352 NA 0.10853482 0.2103100`\
`#> 47 0.02978145 NA 0.13229961 0.2490407`\
`#> 54 0.02853413 NA 0.12752574 0.2393775`

At $`h = \Delta t`$ both routes return the estimate of
$`\boldsymbol{\beta}`$ itself.

## Uncertainty

`method` selects how the uncertainty of the estimates is carried to the
converted quantities.

- `"delta"`: the delta method (Oehlert 1992), with normal-theory
  intervals.
- `"mc"`: the Monte Carlo method (MacKinnon et al. 2004; Pesigan and
  Cheung 2024), with percentile intervals. Pesigan et al. (2025) compare
  these methods for continuous-time mediation models.
- `"boot"`: bootstrap estimates of the discrete-time model (Efron and
  Tibshirani 1993), given in `boot`, one row per replicate, with
  percentile intervals.

\
`out_mc`` ``<-`` `[`FitCTVAR`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)`(`\
`  object ``=`` ``fit``,`\
`  beta ``=`` ``beta_names``,`\
`  psi ``=`` ``psi_names``,`\
`  method ``=`` ``"mc"``,`\
`  R ``=`` ``1000L``,`\
`  seed ``=`` ``42`\
`)`\
[`confint`](https://rdrr.io/r/stats/confint.html)`(``out``, parm ``=`` ``"exact:drift[y,x]"``)`\
`#>                       2.5%     97.5%`\
`#> exact:drift[y,x] 0.2357637 0.4683764`\
[`confint`](https://rdrr.io/r/stats/confint.html)`(``out_mc``, parm ``=`` ``"exact:drift[y,x]"``)`\
`#>                       2.5%     97.5%`\
`#> exact:drift[y,x] 0.2431585 0.4732511`

A draw can have no continuous-time counterpart, for example when
$`\boldsymbol{\beta}`$ has no real logarithm or the drift is not stable.
Such draws are dropped and counted by the stage at which they fail.

\
`out_mc``$``failures`\
`#>          route     stage count`\
`#> 1        exact       psi     0`\
`#> 2        exact  real_log     0`\
`#> 3        exact  singular     0`\
`#> 4        exact diffusion     0`\
`#> 5        exact     other     0`\
`#> 6        exact stability     0`\
`#> 7        exact      kept  1000`\
`#> 8  approximate       psi     0`\
`#> 9  approximate  real_log     0`\
`#> 10 approximate  singular     0`\
`#> 11 approximate diffusion     0`\
`#> 12 approximate     other     0`\
`#> 13 approximate stability     0`\
`#> 14 approximate      kept  1000`

## Numerical and analytic derivatives

The delta method needs the Jacobian $`\boldsymbol{J}`$ of the converted
quantities with respect to the estimates. `jacobian = "numerical"` (the
default) differentiates numerically, and `jacobian = "analytic"` uses
the chain rule. The derivative of the matrix exponential in the
direction $`\boldsymbol{E}`$, its Fréchet derivative
$`L\left(\boldsymbol{A}, \boldsymbol{E}\right)`$, is a block of the
exponential of a larger matrix (Mathias 1996; Najfeld and Havel 1995),
the device that Van Loan (1978) uses for the covariance integral:
``` math
\exp\left(
  \begin{array}{cc}
    \boldsymbol{A} & \boldsymbol{0} \\
    \boldsymbol{E} & \boldsymbol{A}
  \end{array}
  \right) =
  \left(
  \begin{array}{cc}
    \exp\left(\boldsymbol{A}\right) & \boldsymbol{0} \\
    L\left(\boldsymbol{A}, \boldsymbol{E}\right) & \exp\left(\boldsymbol{A}\right)
  \end{array}
  \right).
```
The derivative of the matrix logarithm is the inverse of this linear map
(Higham 2008). Al-Mohy and Higham (2009) and Al-Mohy et al. (2013) give
other algorithms for the two derivatives.

\
`out_analytic`` ``<-`` `[`FitCTVAR`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)`(`\
`  object ``=`` ``fit``,`\
`  beta ``=`` ``beta_names``,`\
`  psi ``=`` ``psi_names``,`\
`  delta_t ``=`` ``1``,`\
`  intervals ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``1``, ``2``)``,`\
`  jacobian ``=`` ``"analytic"`\
`)`\
[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(`[`vcov`](https://rdrr.io/r/stats/vcov.html)`(``out``)``, `[`vcov`](https://rdrr.io/r/stats/vcov.html)`(``out_analytic``)``, tolerance ``=`` ``1e-6``)`\
`#> [1] TRUE`

The two agree up to the error of the numerical derivative. The analytic
Jacobian is faster with several variables; it is for first-order models.

## Intercepts and means

With `alpha`, the names of the intercepts, the output also has the
continuous-time intercept $`\boldsymbol{\iota}`$ (`iota`), the intercept
at each interval (`alpha`), and the mean of the process (`mean`):
``` math
\boldsymbol{\alpha}(h) = \int_{0}^{h} \exp\left(\boldsymbol{\Phi} s\right)
    \boldsymbol{\iota} \, \mathrm{d}s,
  \qquad
  \boldsymbol{\mu} = - \boldsymbol{\Phi}^{-1} \boldsymbol{\iota}.
```
The approximate route replaces the integral with
$`h \left(\boldsymbol{I} - h \boldsymbol{\Phi}\right)^{-1} \boldsymbol{\iota}`$.

\
`out_alpha`` ``<-`` `[`FitCTVAR`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)`(`\
`  object ``=`` ``fit``,`\
`  beta ``=`` ``beta_names``,`\
`  psi ``=`` ``psi_names``,`\
`  alpha ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"alpha_1"``, ``"alpha_2"``)``,`\
`  delta_t ``=`` ``1``,`\
`  intervals ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``1``, ``2``)`\
`)`\
`tab`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``out_alpha``)`\
`tab``[``tab``$``quantity`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`c`](https://rdrr.io/r/base/c.html)`(``"iota"``, ``"alpha"``, ``"mean"``)``, ``]`\
`#>                         name       route quantity interval row  col        est`\
`#> 8              exact:iota[x]       exact     iota       NA   x <NA> 0.64253027`\
`#> 9              exact:iota[y]       exact     iota       NA   y <NA> 0.17028563`\
`#> 17       exact:alpha(0.5)[x]       exact    alpha      0.5   x <NA> 0.28464304`\
`#> 18       exact:alpha(0.5)[y]       exact    alpha      0.5   y <NA> 0.09495637`\
`#> 26         exact:alpha(1)[x]       exact    alpha      1.0   x <NA> 0.50842596`\
`#> 27         exact:alpha(1)[y]       exact    alpha      1.0   y <NA> 0.19892252`\
`#> 35         exact:alpha(2)[x]       exact    alpha      2.0   x <NA> 0.82790782`\
`#> 36         exact:alpha(2)[y]       exact    alpha      2.0   y <NA> 0.39684353`\
`#> 40             exact:mean[x]       exact     mean       NA   x <NA> 1.45456456`\
`#> 41             exact:mean[y]       exact     mean       NA   y <NA> 0.96729297`\
`#> 49       approximate:iota[x] approximate     iota       NA   x <NA> 0.84167278`\
`#> 50       approximate:iota[y] approximate     iota       NA   y <NA> 0.07572546`\
`#> 58 approximate:alpha(0.5)[x] approximate    alpha      0.5   x <NA> 0.31373968`\
`#> 59 approximate:alpha(0.5)[y] approximate    alpha      0.5   y <NA> 0.09226507`\
`#> 67   approximate:alpha(1)[x] approximate    alpha      1.0   x <NA> 0.50842596`\
`#> 68   approximate:alpha(1)[y] approximate    alpha      1.0   y <NA> 0.19892252`\
`#> 76   approximate:alpha(2)[x] approximate    alpha      2.0   x <NA> 0.74547519`\
`#> 77   approximate:alpha(2)[y] approximate    alpha      2.0   y <NA> 0.36183083`\
`#> 81       approximate:mean[x] approximate     mean       NA   x <NA> 1.45456456`\
`#> 82       approximate:mean[y] approximate     mean       NA   y <NA> 0.96729297`\
`#>            se  R        2.5%     97.5%`\
`#> 8  0.06298229 NA  0.51908724 0.7659733`\
`#> 9  0.07718121 NA  0.01901324 0.3215580`\
`#> 17 0.02517556 NA  0.23529985 0.3339862`\
`#> 18 0.02961553 NA  0.03691099 0.1530017`\
`#> 26 0.04075853 NA  0.42854071 0.5883112`\
`#> 27 0.04628590 NA  0.10820383 0.2896412`\
`#> 35 0.05523796 NA  0.71964341 0.9361722`\
`#> 36 0.05952405 NA  0.28017853 0.5135085`\
`#> 40 0.04873692 NA  1.35904196 1.5500872`\
`#> 41 0.04948096 NA  0.87031206 1.0642739`\
`#> 49 0.10284904 NA  0.64009237 1.0432532`\
`#> 50 0.13840493 NA -0.19554323 0.3469941`\
`#> 58 0.02969731 NA  0.25553403 0.3719453`\
`#> 59 0.03560551 NA  0.02247955 0.1620506`\
`#> 67 0.04075853 NA  0.42854071 0.5883112`\
`#> 68 0.04628590 NA  0.10820383 0.2896412`\
`#> 76 0.04769976 NA  0.65198539 0.8389650`\
`#> 77 0.05163527 NA  0.26062755 0.4630341`\
`#> 81 0.04873692 NA  1.35904196 1.5500872`\
`#> 82 0.04948096 NA  0.87031206 1.0642739`

The mean does not depend on the interval, so both routes give
$`\left(\boldsymbol{I} - \boldsymbol{\beta}\right)^{-1} \boldsymbol{\alpha}`$,
with the same standard error.

## Comparing the routes

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a
quantity against the interval, with a pointwise confidence band, one
panel per coefficient (row: outcome; column: predictor). A fine grid of
intervals gives a smooth curve.

\
`grid`` ``<-`` `[`FitCTVAR`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)`(`\
`  object ``=`` ``fit``,`\
`  beta ``=`` ``beta_names``,`\
`  psi ``=`` ``psi_names``,`\
`  delta_t ``=`` ``1``,`\
`  intervals ``=`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``from ``=`` ``0.25``, to ``=`` ``6``, by ``=`` ``0.25``)`\
`)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``grid``)`

![Four panels of autoregressive and cross-lagged coefficients against
the interval, each with one line and band for the exact route and one
for the approximate route. The lines cross at an interval of
one.](fig-vignettes-fit-ctvar-plot-1.png)

plot of chunk plot

The cross-lagged coefficients rise and then fall with the interval, so a
coefficient at one interval does not rank the effects in general (Kuiper
and Ryan 2018). The routes agree at $`h = \Delta t`$, where both return
the estimates, and separate away from it. `route = "difference"` gives
the approximate minus the exact value, which is the discretization error
of the finite difference (Chow et al. 2023) at the estimates. Its
standard error accounts for the two values coming from the same
estimates.

\
`tab`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``out``, route ``=`` ``"difference"``)`\
`tab``[``tab``$``quantity`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`c`](https://rdrr.io/r/base/c.html)`(``"drift"``, ``"beta"``)``, ``]`\
`#>                         name      route quantity interval row col         est`\
`#> 1      difference:drift[x,x] difference    drift       NA   x   x -0.22441302`\
`#> 2      difference:drift[y,x] difference    drift       NA   y   x  0.31095962`\
`#> 3      difference:drift[x,y] difference    drift       NA   x   y  0.13158446`\
`#> 4      difference:drift[y,y] difference    drift       NA   y   y -0.36984728`\
`#> 8  difference:beta(0.5)[x,x] difference     beta      0.5   x   x -0.02850031`\
`#> 9  difference:beta(0.5)[y,x] difference     beta      0.5   y   x  0.03019403`\
`#> 10 difference:beta(0.5)[x,y] difference     beta      0.5   x   y  0.01277679`\
`#> 11 difference:beta(0.5)[y,y] difference     beta      0.5   y   y -0.04262190`\
`#> 15   difference:beta(1)[x,x] difference     beta      1.0   x   x  0.00000000`\
`#> 16   difference:beta(1)[y,x] difference     beta      1.0   y   x  0.00000000`\
`#> 17   difference:beta(1)[x,y] difference     beta      1.0   x   y  0.00000000`\
`#> 18   difference:beta(1)[y,y] difference     beta      1.0   y   y  0.00000000`\
`#> 22   difference:beta(2)[x,x] difference     beta      2.0   x   x  0.06430662`\
`#> 23   difference:beta(2)[y,x] difference     beta      2.0   y   x -0.02713186`\
`#> 24   difference:beta(2)[x,y] difference     beta      2.0   x   y -0.01148101`\
`#> 25   difference:beta(2)[y,y] difference     beta      2.0   y   y  0.07699606`\
`#>             se  R         2.5%        97.5%`\
`#> 1  0.047489566 NA -0.317490862 -0.131335183`\
`#> 2  0.069540588 NA  0.174662572  0.447256669`\
`#> 3  0.046892805 NA  0.039676248  0.223492665`\
`#> 4  0.068617925 NA -0.504335940 -0.235358617`\
`#> 8  0.004087371 NA -0.036511407 -0.020489206`\
`#> 9  0.005239920 NA  0.019923975  0.040464085`\
`#> 10 0.003975996 NA  0.004983978  0.020569597`\
`#> 11 0.005074855 NA -0.052568436 -0.032675370`\
`#> 15 0.000000000 NA  0.000000000  0.000000000`\
`#> 16 0.000000000 NA  0.000000000  0.000000000`\
`#> 17 0.000000000 NA  0.000000000  0.000000000`\
`#> 18 0.000000000 NA  0.000000000  0.000000000`\
`#> 22 0.004176359 NA  0.056121109  0.072492136`\
`#> 23 0.004338165 NA -0.035634511 -0.018629216`\
`#> 24 0.003291916 NA -0.017933051 -0.005028976`\
`#> 25 0.003335759 NA  0.070458092  0.083534026`

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``grid``, route ``=`` ``"difference"``)`

![Four panels of the approximate minus the exact coefficient against the
interval, with a confidence band. Every line is zero at an interval of
one.](fig-vignettes-fit-ctvar-plot-difference-1.png)

plot of chunk plot-difference

## Structural models

A structural VAR also has the coefficients of one variable on another at
the same occasion (Lütkepohl 2005):
``` math
\boldsymbol{y}_{t} = \boldsymbol{\alpha}^{\ast} +
    \boldsymbol{\beta}_{0}^{\ast} \boldsymbol{y}_{t} +
    \boldsymbol{\beta}_{1}^{\ast} \boldsymbol{y}_{t - \Delta t} +
    \boldsymbol{\epsilon}_{t}^{\ast}.
```
Its reduced form has
$`\boldsymbol{\beta} = \left(\boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast}\right)^{-1} \boldsymbol{\beta}_{1}^{\ast}`$
and
$`\boldsymbol{\Psi} = \left(\boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast}\right)^{-1}
\boldsymbol{\Psi}^{\ast}
\left(\boldsymbol{I} - \boldsymbol{\beta}_{0}^{\ast}\right)^{-1 \prime}`$.
We fit the recursive model in which `x` predicts `y` at the same
occasion. Its two errors are uncorrelated, so each equation is an
ordinary regression.

\
`Regress`` ``<-`` ``function``(``outcome``, ``design``)`` ``{`\
`  ``xtx_inv`` ``<-`` `[`solve`](https://rdrr.io/r/base/solve.html)`(``a ``=`` `[`crossprod`](https://rdrr.io/r/base/crossprod.html)`(``design``)``)`\
`  ``b`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``xtx_inv`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`crossprod`](https://rdrr.io/r/base/crossprod.html)`(``design``, ``outcome``)``)`\
`  ``s2`` ``<-`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``(``outcome`` ``-`` ``design`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``b``)``^``2``)`\
`  `[`list`](https://rdrr.io/r/base/list.html)`(``est ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``b``, ``s2``)``, vcov ``=`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`\
`    `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``s2`` ``*`` ``xtx_inv``, ``0``)``,`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``x ``=`` ``0``, times ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``b``)``)``, ``2`` ``*`` ``s2``^``2`` ``/`` `[`length`](https://rdrr.io/r/base/length.html)`(``outcome``)``)`\
`  ``)``)`\
`}`\
`eq_x`` ``<-`` ``Regress``(``outcome ``=`` ``y``[``-``1``, ``1``]``, design ``=`` ``x``)`\
`eq_y`` ``<-`` ``Regress``(``outcome ``=`` ``y``[``-``1``, ``2``]``, design ``=`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``x``, ``y``[``-``1``, ``1``]``)``)`\
`est_svar`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``eq_x``$``est``, ``eq_y``$``est``)`\
[`names`](https://rdrr.io/r/base/names.html)`(``est_svar``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"alpha_1"``, ``"beta_1_1"``, ``"beta_1_2"``, ``"psi_1_1"``,`\
`  ``"alpha_2"``, ``"beta_2_1"``, ``"beta_2_2"``, ``"beta_0_2_1"``, ``"psi_2_2"`\
`)`\
`vcov_svar`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``0``, nrow ``=`` ``9``, ncol ``=`` ``9``)`\
`vcov_svar``[``1``:``4``, ``1``:``4``]`` ``<-`` ``eq_x``$``vcov`\
`vcov_svar``[``5``:``9``, ``5``:``9``]`` ``<-`` ``eq_y``$``vcov`\
[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``vcov_svar``)`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``est_svar``)``, `[`names`](https://rdrr.io/r/base/names.html)`(``est_svar``)``)`

`beta_0` names the contemporaneous coefficients, and `beta` and `psi`
then name the structural parameters.

\
`out_svar`` ``<-`` `[`FitCTVAR`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)`(`\
`  object ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``coef ``=`` ``est_svar``, vcov ``=`` ``vcov_svar``)``,`\
`  beta ``=`` ``beta_names``,`\
`  psi ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"psi_1_1"``, ``NA``, ``NA``, ``"psi_2_2"``)``, nrow ``=`` ``2``)``,`\
`  delta_t ``=`` ``1``,`\
`  beta_0 ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``NA``, ``"beta_0_2_1"``, ``NA``, ``NA``)``, nrow ``=`` ``2``)`\
`)`\
`tab`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``out_svar``)`\
`tab``[``tab``$``route`` ``==`` ``"exact"`` ``&`` ``tab``$``quantity`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`c`](https://rdrr.io/r/base/c.html)`(``"drift"``, ``"diffusion"``)``, ``]`\
`#>                   name route  quantity interval row col         est         se`\
`#> 1     exact:drift[x,x] exact     drift       NA   x   x -0.54080662 0.04817569`\
`#> 2     exact:drift[y,x] exact     drift       NA   y   x  0.35207006 0.05934108`\
`#> 3     exact:drift[x,y] exact     drift       NA   x   y  0.14898059 0.04606263`\
`#> 4     exact:drift[y,y] exact     drift       NA   y   y -0.70546803 0.05679079`\
`#> 5 exact:diffusion[x,x] exact diffusion       NA   x   x  0.48487707 0.02847767`\
`#> 6 exact:diffusion[y,x] exact diffusion       NA   y   x -0.02078856 0.02524480`\
`#> 7 exact:diffusion[y,y] exact diffusion       NA   y   y  0.70558370 0.04377252`\
`#>    R        2.5%       97.5%`\
`#> 1 NA -0.63522924 -0.44638401`\
`#> 2 NA  0.23576369  0.46837643`\
`#> 3 NA  0.05869949  0.23926169`\
`#> 4 NA -0.81677592 -0.59416013`\
`#> 5 NA  0.42906187  0.54069228`\
`#> 6 NA -0.07026746  0.02869033`\
`#> 7 NA  0.61979113  0.79137626`

This recursive model fits the data exactly as well as the reduced-form
model, so the drift, the diffusion, and their standard errors equal
those above.

\
`same`` ``<-`` ``out_svar``$``key``$``name``[`\
`  ``out_svar``$``key``$``quantity`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`c`](https://rdrr.io/r/base/c.html)`(``"drift"``, ``"diffusion"``)`\
`]`\
[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(`[`coef`](https://rdrr.io/r/stats/coef.html)`(``out_svar``)``[``same``]``, `[`coef`](https://rdrr.io/r/stats/coef.html)`(``out``)``[``same``]``)`\
`#> [1] TRUE`\
[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(`[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`diag`](https://rdrr.io/r/base/diag.html)`(`[`vcov`](https://rdrr.io/r/stats/vcov.html)`(``out_svar``)``)``)``[``same``]``, `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`diag`](https://rdrr.io/r/base/diag.html)`(`[`vcov`](https://rdrr.io/r/stats/vcov.html)`(``out``)``)``)``[``same``]``)`\
`#> [1] TRUE`

The approximate route also returns a structural form at each interval
(`beta_0_star`, `beta_star`, and `psi_star`). It is the normalization of
Chow et al. (2023), with
$`\boldsymbol{\beta}_{1}^{\ast}(h) = h^{-1} \boldsymbol{I}`$, and not
the recursive identification of the fitted model.

## Higher-order models

For a VAR($`p`$), `beta` is a list with one matrix of names per lag. The
continuous-time model is then a $`p`$-th order differential equation
(Chow et al. 2023), for $`p = 2`$
``` math
\frac{\mathrm{d}^{2} \boldsymbol{y}(t)}{\mathrm{d} t^{2}} = \boldsymbol{\iota} +
    \boldsymbol{\Phi}_{0} \boldsymbol{y}(t) +
    \boldsymbol{\Phi}_{1} \frac{\mathrm{d} \boldsymbol{y}(t)}{\mathrm{d} t} +
    \boldsymbol{\zeta}(t),
```
where $`\boldsymbol{\zeta}(t)`$ is white noise with covariance
$`\boldsymbol{\Sigma}`$. For one variable this is a damped oscillator:
$`\Phi_{0} < 0`$ pulls the variable back to its equilibrium, and
$`\Phi_{1} < 0`$ damps the oscillation.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``42``)`\
`z`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`arima.sim`](https://rdrr.io/r/stats/arima.sim.html)`(``model ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``ar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1.4``, ``-``0.5``)``)``, n ``=`` ``1000``)``)`\
`lags`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``z``[``2``:``999``]``, ``z``[``1``:``998``]``)`\
`eq_z`` ``<-`` ``Regress``(``outcome ``=`` ``z``[``3``:``1000``]``, design ``=`` ``lags``)`\
[`names`](https://rdrr.io/r/base/names.html)`(``eq_z``$``est``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"b_1"``, ``"b_2"``, ``"psi"``)`\
[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``eq_z``$``vcov``)`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``eq_z``$``est``)``, `[`names`](https://rdrr.io/r/base/names.html)`(``eq_z``$``est``)``)`\
`out_p2`` ``<-`` `[`FitCTVAR`](https://jeksterslab.github.io/approxCTVAR/reference/FitCTVAR.md)`(`\
`  object ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``coef ``=`` ``eq_z``$``est``, vcov ``=`` ``eq_z``$``vcov``)``,`\
`  beta ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"b_1"``, dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``"z"``, ``"z"``)``)``,`\
`    `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"b_2"``)`\
`  ``)``,`\
`  psi ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"psi"``)``,`\
`  delta_t ``=`` ``1``,`\
`  intervals ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``1``)`\
`)`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``out_p2``)`\
`#>                            name       route   quantity interval row col`\
`#> 1      approximate:drift_0[z,z] approximate    drift_0       NA   z   z`\
`#> 2      approximate:drift_1[z,z] approximate    drift_1       NA   z   z`\
`#> 3    approximate:diffusion[z,z] approximate  diffusion       NA   z   z`\
`#> 4  approximate:beta_1(0.5)[z,z] approximate     beta_1      0.5   z   z`\
`#> 5  approximate:beta_2(0.5)[z,z] approximate     beta_2      0.5   z   z`\
`#> 6     approximate:psi(0.5)[z,z] approximate        psi      0.5   z   z`\
`#> 7    approximate:beta_1(1)[z,z] approximate     beta_1      1.0   z   z`\
`#> 8    approximate:beta_2(1)[z,z] approximate     beta_2      1.0   z   z`\
`#> 9       approximate:psi(1)[z,z] approximate        psi      1.0   z   z`\
`#> 10  approximate:stationary[z,z] approximate stationary       NA   z   z`\
`#>           est          se  R       2.5%      97.5%`\
`#> 1  -0.2100154 0.021692796 NA -0.2525324 -0.1674983`\
`#> 2  -0.8061749 0.105858325 NA -1.0136534 -0.5986964`\
`#> 3   5.4475077 0.446981200 NA  4.5714407  6.3235748`\
`#> 4   1.6509356 0.025463157 NA  1.6010287  1.7008425`\
`#> 5  -0.6870060 0.025548052 NA -0.7370793 -0.6369328`\
`#> 6   0.1678992 0.009220201 NA  0.1498280  0.1859705`\
`#> 7   1.3918205 0.027456479 NA  1.3380068  1.4456342`\
`#> 8  -0.4959849 0.027470305 NA -0.5498257 -0.4421441`\
`#> 9   0.9958187 0.044578969 NA  0.9084456  1.0831919`\
`#> 10 16.0874622 2.160877536 NA 11.8522201 20.3227044`

`drift_0` and `drift_1` are $`\boldsymbol{\Phi}_{0}`$ and
$`\boldsymbol{\Phi}_{1}`$. Only the approximate route is available when
$`p > 1`$: the logarithm of the companion matrix of a VAR($`p`$) is not,
in general, the companion matrix of a $`p`$-th order differential
equation.

\
`out_p2``$``admissibility``$``exact``$``message`\
`#> [1] "The exact route is for first-order models."`

## References

Al-Mohy, Awad H., and Nicholas J. Higham. 2009. “Computing the Fréchet
Derivative of the Matrix Exponential, with an Application to Condition
Number Estimation.” *SIAM Journal on Matrix Analysis and Applications*
30 (4): 1639–57. <https://doi.org/10.1137/080716426>.

Al-Mohy, Awad H., Nicholas J. Higham, and Samuel D. Relton. 2013.
“Computing the Fréchet Derivative of the Matrix Logarithm and Estimating
the Condition Number.” *SIAM Journal on Scientific Computing* 35 (4):
C394–410. <https://doi.org/10.1137/120885991>.

Chow, Sy-Miin, Diane Losardo, Jonathan J. Park, and Peter C. M.
Molenaar. 2023. “Continuous-Time Dynamic Models: Connections to
Structural Equation Models and Other Discrete-Time Models.” In *Handbook
of Structural Equation Modeling*, 2nd ed., edited by Rick H. Hoyle. The
Guilford Press.

Efron, Bradley, and Robert J. Tibshirani. 1993. *An Introduction to the
Bootstrap*. Monographs on Statistics and Applied Probability ; 57.
Chapman & Hall. <https://doi.org/10.1201/9780429246593>.

Higham, Nicholas J. 2008. “Matrix Logarithm.” In *Functions of Matrices:
Theory and Computation*. Society for Industrial; Applied Mathematics.
<https://doi.org/10.1137/1.9780898717778.ch11>.

Kuiper, Rebecca M., and Oisin Ryan. 2018. “Drawing Conclusions from
Cross-Lagged Relationships: Re-Considering the Role of the
Time-Interval.” *Structural Equation Modeling: A Multidisciplinary
Journal* 25 (5): 809–23.
<https://doi.org/10.1080/10705511.2018.1431046>.

Lütkepohl, Helmut. 2005. *New Introduction to Multiple Time Series
Analysis*. Springer Berlin Heidelberg.
<https://doi.org/10.1007/978-3-540-27752-1>.

MacKinnon, David P., Chondra M. Lockwood, and Jason Williams. 2004.
“Confidence Limits for the Indirect Effect: Distribution of the Product
and Resampling Methods.” *Multivariate Behavioral Research* 39 (1):
99–128. <https://doi.org/10.1207/s15327906mbr3901_4>.

Mathias, Roy. 1996. “A Chain Rule for Matrix Functions and
Applications.” *SIAM Journal on Matrix Analysis and Applications* 17
(3): 610–20. <https://doi.org/10.1137/s0895479895283409>.

Najfeld, Igor, and Timothy F. Havel. 1995. “Derivatives of the Matrix
Exponential and Their Computation.” *Advances in Applied Mathematics* 16
(3): 321–75. <https://doi.org/10.1006/aama.1995.1017>.

Oehlert, Gary W. 1992. “A Note on the Delta Method.” *The American
Statistician* 46 (1): 27–29.
<https://doi.org/10.1080/00031305.1992.10475842>.

Oud, Johan H. L., and Robert A. R. G. Jansen. 2000. “Continuous Time
State Space Modeling of Panel Data by Means of SEM.” *Psychometrika* 65
(2): 199–215. <https://doi.org/10.1007/bf02294374>.

Pesigan, Ivan Jacob Agaloos, and Shu Fai Cheung. 2024. “Monte Carlo
Confidence Intervals for the Indirect Effect with Missing Data.”
*Behavior Research Methods* 56 (3): 1678–96.
<https://doi.org/10.3758/s13428-023-02114-4>.

Pesigan, Ivan Jacob Agaloos, Michael A. Russell, and Sy-Miin Chow. 2025.
“Inferences and Effect Sizes for Direct, Indirect, and Total Effects in
Continuous-Time Mediation Models.” *Psychological Methods*, ahead of
print, October 2. <https://doi.org/10.1037/met0000779>.

Ryan, Oisin, and Ellen L. Hamaker. 2022. “Time to Intervene: A
Continuous-Time Approach to Network Analysis and Centrality.”
*Psychometrika* 87 (1): 214–52.
<https://doi.org/10.1007/s11336-021-09767-0>.

Van Loan, Charles F. 1978. “Computing Integrals Involving the Matrix
Exponential.” *IEEE Transactions on Automatic Control* 23 (3): 395–404.
<https://doi.org/10.1109/tac.1978.1101743>.

Voelkle, Manuel C., Johan H. L. Oud, Eldad Davidov, and Peter Schmidt.
2012. “An SEM Approach to Continuous Time Modeling of Panel Data:
Relating Authoritarianism and Anomia.” *Psychological Methods* 17 (2):
176–92. <https://doi.org/10.1037/a0027543>.
