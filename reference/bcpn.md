# Bayesian Compound Poisson-Normal (bCPN) Regression Model

Fits a Bayesian Compound Poisson-Normal regression model using JAGS.
Supports intercept-only or single binary factor models.

## Usage

``` r
bcpn(
  formula,
  data,
  n_iter = 20000,
  burn_in = 5000,
  n_chains = 1,
  k_max = NULL,
  priors = list(beta_0 = "dnorm(0, 0.000001)", beta_1 = "dnorm(0, 0.00001)", mu =
    "dnorm(0, 0.000000001)", sigma = "dgamma(0.01, 0.01)"),
  seed = NULL
)
```

## Arguments

- formula:

  A formula specifying the model. Must be either intercept-only
  (`y ~ 1`) or contain exactly one binary factor (`y ~ factor`).

- data:

  A data frame containing the variables in the model.

- n_iter:

  Integer. Number of MCMC iterations to run after burn-in. Default is
  20,000.

- burn_in:

  Integer. Number of MCMC burn-in iterations. Default is 5,000.

- n_chains:

  Integer. Number of MCMC chains. Default is 1.

- k_max:

  Deprecated and ignored. It is kept so that older code still runs, and
  will be removed in a future release.

- priors:

  A named list specifying prior distributions as JAGS model strings.
  Defaults are:

  - `beta_0`: prior for intercept (default: `"dnorm(0, 0.000001)"`)

  - `beta_1`: prior for factor levels (default: `"dnorm(0, 0.00001)"`)

  - `mu`: prior for normal mean (default: `"dnorm(0, 0.000000001)"`)

  - `sigma`: prior for normal sd (default: `"dgamma(0.01, 0.01)"`)

  The priors for `mu` and `sigma` apply to `y / sd(y)`, not to `y` in
  its original units.

- seed:

  Optional single integer. With the same seed, data, arguments and
  software versions, the results are identical. The state of R's random
  number generator is not changed.

## Value

An `mcmc.list` object from the `coda` package containing posterior
samples for monitored parameters (including `mu`, `sigma`, `Expected`,
and `Diff` if applicable).

## Details

The model assumes the response follows a Compound Poisson-Normal
distribution where the count variable \\X\\ is Poisson-distributed with
a log-linear model for its rate parameter, and the observations \\y\\
are normal with mean \\\\\mu\\ X\\ and variance \\\\\sigma\\^2 X\\ (with
a large variance if \\X=0\\).

The model is fitted to `y / sd(y)` and the samples are converted back,
so the results do not depend on the units of `y`.

The counts are sampled by JAGS, so no truncation of the Poisson
distribution is needed. Starting values are based on the moments of `y`.
Check convergence, for example with several chains and
[`coda::gelman.diag`](https://rdrr.io/pkg/coda/man/gelman.diag.html).

A warning is given if `mu` has an effective sample size below 100, or,
with several chains, an R-hat above 1.1. This is common when the Poisson
mean is large.

Only models with an intercept or a single binary factor are supported.

## Examples

``` r
testdata <- simulate_cpn_data()
fit <- bcpn(y ~ x1, data = testdata, n_iter = 20000)
#> Compiling model graph
#>    Resolving undeclared variables
#>    Allocating nodes
#> Graph information:
#>    Observed stochastic nodes: 100
#>    Unobserved stochastic nodes: 105
#>    Total graph size: 722
#> 
#> Initializing model
#> 
summary(fit)
#> 
#> Iterations = 6001:26000
#> Thinning interval = 1 
#> Number of chains = 1 
#> Sample size per chain = 20000 
#> 
#> 1. Empirical mean and standard deviation for each variable,
#>    plus standard error of the mean:
#> 
#>               Mean     SD Naive SE Time-series SE
#> Diff        -1.267 0.5117 0.003618       0.006621
#> Expected[1]  2.837 0.4919 0.003478       0.004339
#> Expected[2]  1.570 0.3524 0.002492       0.003858
#> mu           1.836 0.2844 0.002011       0.004083
#> sigma        2.521 0.2928 0.002070       0.004544
#> 
#> 2. Quantiles for each variable:
#> 
#>               2.5%    25%    50%     75%   97.5%
#> Diff        -2.315 -1.597 -1.252 -0.9198 -0.3014
#> Expected[1]  1.959  2.491  2.811  3.1480  3.8847
#> Expected[2]  0.972  1.319  1.539  1.7896  2.3450
#> mu           1.315  1.641  1.824  2.0196  2.4307
#> sigma        2.020  2.312  2.497  2.7022  3.1657
#> 
```
