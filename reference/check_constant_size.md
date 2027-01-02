# Check the assumption of a common event size

[`cpn()`](https://laszlopecze77.github.io/CPN/reference/cpn.md) lets
predictors change only the event rate. For each predictor, this function
compares that model with one in which the mean (`mu`) and standard
deviation (`sigma`) of the event size also depend on the predictor,
using a likelihood ratio test.

## Usage

``` r
check_constant_size(fit)
```

## Arguments

- fit:

  A `cpn` object with at least one predictor.

## Value

A data frame with one row per predictor: the likelihood ratio statistic,
its degrees of freedom, the p-value, the Holm-adjusted p-value, and the
ranges of `mu` and `sigma` estimated when they are allowed to vary.

## Details

A small p-value is evidence that the event size is not common. A large
p-value does not show that it is: the test has little power in small
samples. The p-values rely on a large-sample approximation. Predictors
are examined one at a time, and only linear trends in `mu` and
`log(sigma)` are tested for numeric predictors.

## Examples

``` r
dat <- simulate_cpn_data(200, beta = c(0.5, -0.3, 0.3))
fit <- cpn(y ~ x1 + x2, data = dat)
check_constant_size(fit)
#>   variable       LR df    p_value     p_holm      mu_range  sigma_range
#> 1       x1 6.517180  2 0.03844256 0.07688513 0.837 to 1.08 1.61 to 2.21
#> 2       x2 3.626498  2 0.16312331 0.16312331 0.566 to 1.36  1.5 to 2.43
```
