# Compound Poisson-Normal Regression

Fits a Compound Poisson-Normal (CPN) regression model to the response
variable using maximum likelihood estimation via the Nelder-Mead method,
with several starting values and restarts (Nelder and Mead 1965) .

## Usage

``` r
cpn(formula, data = NULL, mu_init = NULL, sigma_init = NULL, k_max = 10)
```

## Arguments

- formula:

  A formula specifying the model, e.g., `y ~ x1 + x2`.

- data:

  An optional data frame, list, or environment containing the variables
  in the model. If not found in `data`, the variables are taken from the
  environment from which `cpn` is called.

- mu_init:

  Optional initial value for the Normal mean parameter. If `NULL`,
  moment-based starting values are used.

- sigma_init:

  Optional initial value for the Normal standard deviation. If `NULL`,
  moment-based starting values are used.

- k_max:

  Upper limit of summation used in approximating the Poisson
  convolution. Should be between 10 and 100. Default is 10. If it is too
  small, estimates may be biased, even for Poisson means around 10. A
  warning is given when this is detected; refit with `k_max = 100` and
  compare the results.

## Value

An object of class `"cpn"` containing the following components:

- coefficients:

  Estimated regression coefficients.

- mu:

  Estimated mean of the Normal component.

- sigma:

  Estimated standard deviation of the Normal component.

- se:

  Standard errors of the estimated parameters.

- model:

  The model frame used.

- terms:

  The terms object from the model.

- formula:

  The model formula.

- data:

  The original data passed in.

- deviance_residuals:

  Deviance residuals. Each compares the fitted log-likelihood with the
  largest value any Poisson mean could give that observation, with `mu`
  and `sigma` held at their estimates.

- fitted_values:

  Fitted values (Poisson mean times Normal mean).

- neg_log_likelihood:

  Negative log-likelihood at the optimum.

- convergence:

  0 if the fit was stable after restarts, otherwise 1.

- message:

  Description of the convergence status.

- null_deviance:

  Null model deviance.

- residual_deviance:

  Residual deviance of the fitted model.

- df_null:

  Degrees of freedom for the null model.

- df_residual:

  Degrees of freedom for the fitted model.

- k_max:

  Value used to truncate the Poisson convolution sum.

- call:

  The matched function call.

## Details

The function fits a regression model where the response is assumed to
follow a Compound Poisson-Normal distribution. The model estimates
regression coefficients for the Poisson intensity, and mean and standard
deviation of the Normal component.

The optimization is performed via maximum likelihood using the
Nelder-Mead method. Standard errors are computed via the observed
information matrix using numerical Hessian. If the Hessian is singular
or not positive definite, a warning is issued and standard errors are
returned as `NA`. Rank-deficient design matrices are rejected.

## References

Nelder JA, Mead R (1965). “A simplex method for function minimization.”
*The computer journal*, **7**(4), 308–313.
[doi:10.1093/comjnl/7.4.308](https://doi.org/10.1093/comjnl/7.4.308) .

## Examples

``` r
set.seed(123)
data <- simulate_cpn_data()

fit <- cpn(y ~ x1 + x2, data = data)
#> Warning: k_max = 10 may be too small and estimates may be biased; refit with k_max = 100 and compare
summary(fit)
#> Call:
#> cpn(formula = y ~ x1 + x2, data = data)
#> 
#> Deviance Residuals:
#>     Min      1Q  Median      3Q     Max 
#> -2.1857 -0.8537 -0.1440  0.5428  2.7565 
#> 
#> Coefficients:
#>             Estimate Std.Error z.value      Pr.z    
#> (Intercept)  0.63744   0.15191  4.1962 2.715e-05 ***
#> x1B         -0.60722   0.22934 -2.6476  0.008106 ** 
#> x2           0.53607   0.10792  4.9675 6.782e-07 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Estimated mu parameter: 0.9604
#> Estimated sigma parameter: 1.7062
#> 
#> Null deviance: 112.30 on 99 degrees of freedom
#> Residual deviance: 98.29 on 95 degrees of freedom
#> AIC: 459.74
```
