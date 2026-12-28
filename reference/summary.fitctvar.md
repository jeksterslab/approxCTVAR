# Summary Method for an Object of Class \`fitctvar\`

Summary Method for an Object of Class \`fitctvar\`

## Usage

``` r
# S3 method for class 'fitctvar'
summary(
  object,
  alpha = 0.05,
  route = c("both", "exact", "approximate", "difference"),
  ...
)
```

## Arguments

- object:

  Object of class \`fitctvar\`.

- alpha:

  Numeric vector. Significance level \\(\alpha\\) of each confidence
  interval.

- route:

  Character string. \`"both"\` (default), \`"exact"\`,
  \`"approximate"\`, or \`"difference"\` (approximate minus exact).

- ...:

  additional arguments.

## Value

Returns a data frame with one row per transformed quantity: \`name\`,
\`route\`, \`quantity\`, \`interval\`, \`row\`, \`col\`, \`est\`,
\`se\`, \`R\` (the number of draws kept, \`NA\` for the delta method),
and one column per interval bound. Filter \`quantity == "beta"\` for
\\(\boldsymbol{\beta}(h)\\) across the intervals \\(h\\).

## Details

With \`route = "difference"\` each row is the difference between the
approximate and the exact value of a quantity, the discretization error
of the finite-difference approximation (Chow et al., 2023) at the
estimates. The two values come from the same estimates, so the standard
error uses their covariance (delta method) or the difference in each
draw (Monte Carlo and bootstrap methods), and it is not found from the
two separate standard errors. The difference is zero for
\\(\boldsymbol{\beta}(h)\\), \\(\boldsymbol{\Psi}(h)\\), and
\\(\boldsymbol{\alpha}(h)\\) at \\(h = \Delta t\\), where both routes
return the estimates (differences at the level of rounding error are set
to zero). It is available for first-order models.

## References

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), \_Handbook
of structural equation modeling\_ (2nd ed.). The Guilford Press.

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
est <- c(beta = 0.6, psi = 0.3)
vcov_est <- diag(x = 0.001, nrow = 2)
dimnames(vcov_est) <- list(names(est), names(est))
out <- FitCTVAR(
  object = list(coef = est, vcov = vcov_est),
  beta = matrix(data = "beta"),
  psi = matrix(data = "psi"),
  intervals = c(0.5, 1, 2)
)
summary(out)
#>                             name       route   quantity interval row col
#> 1             exact:drift[y1,y1]       exact      drift       NA  y1  y1
#> 2         exact:diffusion[y1,y1]       exact  diffusion       NA  y1  y1
#> 3         exact:beta(0.5)[y1,y1]       exact       beta      0.5  y1  y1
#> 4          exact:psi(0.5)[y1,y1]       exact        psi      0.5  y1  y1
#> 5           exact:beta(1)[y1,y1]       exact       beta      1.0  y1  y1
#> 6            exact:psi(1)[y1,y1]       exact        psi      1.0  y1  y1
#> 7           exact:beta(2)[y1,y1]       exact       beta      2.0  y1  y1
#> 8            exact:psi(2)[y1,y1]       exact        psi      2.0  y1  y1
#> 9        exact:stationary[y1,y1]       exact stationary       NA  y1  y1
#> 10      approximate:drift[y1,y1] approximate      drift       NA  y1  y1
#> 11  approximate:diffusion[y1,y1] approximate  diffusion       NA  y1  y1
#> 12  approximate:beta(0.5)[y1,y1] approximate       beta      0.5  y1  y1
#> 13   approximate:psi(0.5)[y1,y1] approximate        psi      0.5  y1  y1
#> 14    approximate:beta(1)[y1,y1] approximate       beta      1.0  y1  y1
#> 15     approximate:psi(1)[y1,y1] approximate        psi      1.0  y1  y1
#> 16    approximate:beta(2)[y1,y1] approximate       beta      2.0  y1  y1
#> 17     approximate:psi(2)[y1,y1] approximate        psi      2.0  y1  y1
#> 18 approximate:stationary[y1,y1] approximate stationary       NA  y1  y1
#>           est         se  R       2.5%      97.5%
#> 1  -0.5108256 0.05270463 NA -0.6141248 -0.4075265
#> 2   0.4788990 0.05468012 NA  0.3717280  0.5860701
#> 3   0.7745967 0.02041241 NA  0.7345891  0.8146043
#> 4   0.1875000 0.02010865 NA  0.1480878  0.2269122
#> 5   0.6000000 0.03162278 NA  0.5380205  0.6619795
#> 6   0.3000000 0.03162278 NA  0.2380205  0.3619795
#> 7   0.3600000 0.03794733 NA  0.2856246  0.4343754
#> 8   0.4080000 0.04448820 NA  0.3208047  0.4951953
#> 9   0.4687500 0.05669111 NA  0.3576375  0.5798625
#> 10 -0.6666667 0.08784105 NA -0.8388320 -0.4945014
#> 11  0.5431809 0.06839548 NA  0.4091283  0.6772336
#> 12  0.7500000 0.02470529 NA  0.7015785  0.7984215
#> 13  0.1982269 0.02171388 NA  0.1556685  0.2407853
#> 14  0.6000000 0.03162278 NA  0.5380205  0.6619795
#> 15  0.3000000 0.03162278 NA  0.2380205  0.3619795
#> 16  0.4285714 0.03226814 NA  0.3653270  0.4918158
#> 17  0.3790791 0.04230470 NA  0.2961635  0.4619948
#> 18  0.4073857 0.05000357 NA  0.3093805  0.5053909
# approximate minus exact
summary(out, route = "difference")
#>                           name      route   quantity interval row col
#> 1      difference:drift[y1,y1] difference      drift       NA  y1  y1
#> 2  difference:diffusion[y1,y1] difference  diffusion       NA  y1  y1
#> 3  difference:beta(0.5)[y1,y1] difference       beta      0.5  y1  y1
#> 4   difference:psi(0.5)[y1,y1] difference        psi      0.5  y1  y1
#> 5    difference:beta(1)[y1,y1] difference       beta      1.0  y1  y1
#> 6     difference:psi(1)[y1,y1] difference        psi      1.0  y1  y1
#> 7    difference:beta(2)[y1,y1] difference       beta      2.0  y1  y1
#> 8     difference:psi(2)[y1,y1] difference        psi      2.0  y1  y1
#> 9 difference:stationary[y1,y1] difference stationary       NA  y1  y1
#>           est          se  R         2.5%       97.5%
#> 1 -0.15584104 0.035136418 NA -0.224707158 -0.08697493
#> 2  0.06428192 0.017741541 NA  0.029509138  0.09905470
#> 3 -0.02459667 0.004292880 NA -0.033010559 -0.01618278
#> 4  0.01072691 0.002474695 NA  0.005876598  0.01557722
#> 5  0.00000000 0.000000000 NA  0.000000000  0.00000000
#> 6  0.00000000 0.000000000 NA  0.000000000  0.00000000
#> 7  0.06857143 0.005679193 NA  0.057440416  0.07970244
#> 8 -0.02892086 0.003947978 NA -0.036658754 -0.02118296
#> 9 -0.06136429 0.006824144 NA -0.074739370 -0.04798922
```
