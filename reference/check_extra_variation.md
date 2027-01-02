# Check for variation that the model does not capture

Is there variation that the independent Compound Poisson-Normal model
does not capture well, in a way that a within-observation correlation
would explain? The function compares the fitted model with one in which
any two event sizes of the same observation have correlation `rho`,
using a likelihood ratio test of `rho = 0`.

## Usage

``` r
check_extra_variation(fit)
```

## Arguments

- fit:

  A `cpn` object.

## Value

A data frame with the estimated `rho`, the likelihood ratio statistic
`LR` and the `p_value`.

## Details

A small p-value does not tell which assumption fails. Possible causes
are:

- dependence between event sizes within an observation,

- event counts that are not Poisson, such as rates that vary between
  otherwise similar observations,

- an omitted predictor of the event rate or the event size,

- event sizes that differ between observations,

- event sizes that are not normal.

A large p-value does not rule out any of these, because the test can
miss them, especially in small samples. `rho` is a measure of lack of
fit and should not be read as an estimated correlation unless the other
causes can be excluded.

## Examples

``` r
dat <- simulate_cpn_data(200, beta = c(0.5, -0.3, 0.3))
fit <- cpn(y ~ x1 + x2, data = dat)
#> Warning: k_max = 10 may be too small and estimates may be biased; refit with k_max = 100 and compare
check_extra_variation(fit)
#>           rho       LR   p_value
#> 1 -0.09860225 2.058316 0.1513774
```
