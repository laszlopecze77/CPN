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
  k_max = 10,
  priors = list(beta_0 = "dnorm(0, 0.000001)", beta_1 = "dnorm(0, 0.00001)", mu =
    "dnorm(0, 0.000000001)", sigma = "dgamma(0.01, 0.01)")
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

  Numeric scalar or NULL. Maximum truncation value for the Poisson
  counts. Must be between 10 and 100. Default is 10.

- priors:

  A named list specifying prior distributions as JAGS model strings.
  Defaults are:

  - `beta_0`: prior for intercept (default: `"dnorm(0, 0.000001)"`)

  - `beta_1`: prior for factor levels (default: `"dnorm(0, 0.00001)"`)

  - `mu`: prior for normal mean (default: `"dnorm(0, 0.000000001)"`)

  - `sigma`: prior for normal sd (default: `"dgamma(0.01, 0.01)"`)

## Value

An `mcmc.list` object from the `coda` package containing posterior
samples for monitored parameters (including `mu`, `sigma`, `Expected`,
and `Diff` if applicable).

## Details

The model assumes the response follows a Compound Poisson-Normal
distribution where the count variable \\X\\ is Poisson-distributed with
a log-linear model for its rate parameter, and the observations \\y\\
are normal with mean \\\\\mu\\ X\\ and variance \\\\\sigma\\^2 / X\\
(with a large variance if \\X=0\\).

The parameter `k_max` truncates the Poisson rate at a maximum value to
avoid numerical issues in JAGS.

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
#>    Total graph size: 725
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
#> Diff        -1.286 0.5182 0.003665       0.006616
#> Expected[1]  2.843 0.4990 0.003528       0.004340
#> Expected[2]  1.557 0.3508 0.002480       0.003793
#> mu           1.837 0.2898 0.002049       0.004063
#> sigma        2.531 0.2980 0.002107       0.004594
#> 
#> 2. Quantiles for each variable:
#> 
#>               2.5%    25%    50%     75%   97.5%
#> Diff        -2.353 -1.616 -1.271 -0.9263 -0.3088
#> Expected[1]  1.942  2.496  2.815  3.1607  3.9007
#> Expected[2]  0.950  1.306  1.529  1.7758  2.3211
#> mu           1.294  1.638  1.825  2.0218  2.4437
#> sigma        2.016  2.321  2.507  2.7159  3.1771
#> 
```
