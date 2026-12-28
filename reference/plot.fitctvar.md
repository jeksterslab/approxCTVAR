# Plot Method for an Object of Class \`fitctvar\`

Plots a quantity that depends on the interval, for example
\\(\boldsymbol{\beta}(h)\\), against the interval, with a confidence
band, one panel per element.

## Usage

``` r
# S3 method for class 'fitctvar'
plot(
  x,
  quantity = NULL,
  route = c("both", "exact", "approximate", "difference"),
  alpha = 0.05,
  ...
)
```

## Arguments

- x:

  Object of class \`fitctvar\` with at least two values in
  \`intervals\`.

- quantity:

  Character string. Quantity to plot: \`"beta"\`, \`"psi"\`, or
  \`"alpha"\`, or any other value of \`quantity\` in \`summary(x)\` that
  has an interval (\`"beta_1"\`, \`"beta_2"\`, and so on for a
  higher-order model). With \`NULL\` (default), the matrix of the first
  lag.

- route:

  Character string. \`"both"\` (default) draws every route in the
  object, \`"exact"\` or \`"approximate"\` draws one, and
  \`"difference"\` draws approximate minus exact.

- alpha:

  Number in \\((0, 1)\\). Significance level \\(\alpha\\) of the
  confidence band.

- ...:

  additional arguments.

## Value

Draws the plot and returns, invisibly, the data frame drawn: \`route\`,
\`quantity\`, \`interval\`, \`row\`, \`col\`, \`est\`, \`lower\`, and
\`upper\`.

## Details

The band joins the pointwise confidence intervals of
\[summary.fitctvar()\]; it is not a simultaneous band. How the lagged
coefficients change with the interval is discussed by Kuiper and Ryan
(2018) and Ryan and Hamaker (2022). A fine grid in \`intervals\` gives a
smooth curve. The panels of a matrix are laid out as the matrix (row:
outcome; column: predictor).

## References

Kuiper, R. M., & Ryan, O. (2018). Drawing conclusions from cross-lagged
relationships: Re-considering the role of the time-interval.
\_Structural Equation Modeling: A Multidisciplinary Journal\_,
\_25\_(5), 809–823.
[doi:10.1080/10705511.2018.1431046](https://doi.org/10.1080/10705511.2018.1431046)

Ryan, O., & Hamaker, E. L. (2022). Time to intervene: A continuous-time
approach to network analysis and centrality. \_Psychometrika\_,
\_87\_(1), 214–252.
[doi:10.1007/s11336-021-09767-0](https://doi.org/10.1007/s11336-021-09767-0)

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
psi <- matrix(data = c("psi_1_1", NA, NA, "psi_2_2"), nrow = 2)
est <- c(
  beta_1_1 = 0.6, beta_2_1 = 0.2, beta_1_2 = 0.1, beta_2_2 = 0.5,
  psi_1_1 = 0.3, psi_2_2 = 0.4
)
vcov_est <- diag(x = 0.001, nrow = 6)
dimnames(vcov_est) <- list(names(est), names(est))
out <- FitCTVAR(
  object = list(coef = est, vcov = vcov_est),
  beta = beta,
  psi = psi,
  intervals = seq(from = 0.25, to = 4, by = 0.25)
)
plot(out)

plot(out, route = "difference")

```
