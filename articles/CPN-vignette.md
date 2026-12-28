# Compound Poisson-Normal Regression

## Introduction

In many applied settings—including insurance claims, biological systems,
and environmental monitoring—the observed data arise from a random
number of additive events, where each event contributes a continuous
value. A natural model for such data is the **Compound Poisson-Normal
(CPN)** distribution.

The CPN model assumes that the number of events follows a Poisson
distribution, and that each event contributes an independent and
identically distributed (i.i.d.) **normally distributed** amount.

Formally, let:

- $`N \sim \text{Poisson}(\lambda)`$ denote the number of events,
- $`X_1, X_2, \ldots, X_N \overset{\text{i.i.d.}}{\sim} \mathcal{N}(\mu, \sigma^2)`$,
  independent of $`N`$,

Then the total observed outcome is modeled as a **compound sum**:

``` math
Y = \sum_{i=1}^{N} X_i
```

The resulting distribution of $`Y`$ is known as the **Compound
Poisson-Normal distribution**.

The first two moments of the CPN distribution are:

``` math
\mathbb{E}[Y] = \lambda \mu,\quad \text{Var}(Y) = \lambda (\mu^2 + \sigma^2)
```

These follow from the properties of the compound distribution, combining
Poisson and Gaussian contributions. The (approximate) probability
density function (pdf) of $`Y`$ is:

``` math
f_Y(y; \lambda, \mu, \sigma) =
\begin{cases}
e^{-\lambda}, & \text{if } y = 0 \\\\
\sum_{k=1}^{K_{\text{max}}} \frac{e^{-\lambda} \lambda^k}{k!} \cdot \frac{1}{\sqrt{2\pi k \sigma^2}} \exp\left( -\frac{(y - k\mu)^2}{2k\sigma^2} \right), & \text{if } y \neq 0
\end{cases}
```

**Where:**

- $`y`$: the observed total from the compound process  
- $`\lambda`$: expected number of Poisson events  
- $`\mu`$: mean of each normal component  
- $`\sigma`$: standard deviation of each normal component  
- $`k`$: number of events (from 1 to $`K_{\text{max}}`$)  
- $`K_{\text{max}}`$: maximum number of events used in the approximation

When $`k = 0`$, the sum is defined as a point mass at zero, and its
probability is:

``` math
P(Y = 0) = P(N = 0) = e^{-\lambda}
```

In theory, the compound distribution sums over an infinite range of
possible Poisson event counts. In practice, this sum must be
**truncated** at a finite maximum value $`K_{\max}`$, chosen so that the
remaining tail probability is negligible.

## Getting Started

To use the function, load the package:

``` r

library(CPN)
```

## Simulating Data

We’ll simulate a dataset that mimics typical CPN behavior. This includes
both categorical and continuous predictors, and outcomes generated via a
Poisson count of normally distributed values.

``` r

set.seed(123)
data <- simulate_cpn_data()
head(data)
#            y x1          x2
# 1 -0.5703738  A  0.25331851
# 2  0.0000000  A -0.02854676
# 3  0.9613621  A -0.04287046
# 4  5.3350483  B  1.36860228
# 5  3.1328607  A -0.22577099
# 6 -2.6186645  B  1.51647060
```

## Plot the simulated data

Visualize the response y against predictor x2, colored by group x1.

``` r

# Scatter plot of y vs x1
stripchart(
  y ~ x1, data = data,
  vertical = TRUE, method = "jitter",
  pch = 19, cex = 0.6,
  col = c("blue",  "red"),
  xlab = "x1", ylab = "y",
  main = "Scatter Plot of y by x1"
)
```

![](CPN-vignette_files/figure-html/simuplot-1.png)

## Fit the CPN Model

Fit a Compound Poisson-Normal regression model to the data using a
standard formula interface. The response variable y is modeled as a
function of predictors x1 (categorical) and x2 (continuous).

``` r

fit <- cpn(y ~ x1 + x2, data = data)
# Warning in cpn(y ~ x1 + x2, data = data): k_max = 10 may be too small and
# estimates may be biased; refit with k_max = 100 and compare
```

## Summary of Results

Get a summary of the fitted model, including coefficient estimates,
standard errors, z-values, and p-values. The summary also includes
estimates of the mu and sigma parameters (mean and SD of the normal
component) and model fit statistics like AIC.

``` r

summary(fit)
# Call:
# cpn(formula = y ~ x1 + x2, data = data)
# 
# Deviance Residuals:
#     Min      1Q  Median      3Q     Max 
# -2.1857 -0.8537 -0.1440  0.5428  2.7565 
# 
# Coefficients:
#             Estimate Std.Error z.value      Pr.z    
# (Intercept)  0.63744   0.15191  4.1962 2.715e-05 ***
# x1B         -0.60722   0.22934 -2.6476  0.008106 ** 
# x2           0.53607   0.10792  4.9675 6.782e-07 ***
# ---
# Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# 
# Estimated mu parameter: 0.9604
# Estimated sigma parameter: 1.7062
# 
# Null deviance: 112.30 on 99 degrees of freedom
# Residual deviance: 98.29 on 95 degrees of freedom
# AIC: 459.74
```

## Extracting Model Components

You can directly access key components of the fitted model object:

``` r

fit$coefficients
# (Intercept)         x1B          x2 
#   0.6374374  -0.6072163   0.5360677
fit$mu
#       mu 
# 0.960404
fit$sigma
#   sigma 
# 1.70618
fit$fitted_values[1:10]  # preview only
#  [1] 2.0809657 1.7891367 1.7754515 2.0616020 1.6096353 2.2316713 0.4315307
#  [8] 1.3542021 1.9414410 2.0396852
```

## Coefficients and Interpretation

Use coef() to extract model coefficients. Setting full = FALSE shows
only the linear predictor coefficients (excluding auxiliary parameters
like mu and sigma).

``` r

coef(fit)
# (Intercept)         x1B          x2          mu       sigma 
#   0.6374374  -0.6072163   0.5360677   0.9604040   1.7061796
coef(fit, full = FALSE)  # Includes only linear predictors
# (Intercept)         x1B          x2 
#   0.6374374  -0.6072163   0.5360677
```

## Diagnostics and Residuals

Basic diagnostic plots and residuals help check model fit and detect
issues like non-linearity or outliers.

``` r

plot(fit)
```

![](CPN-vignette_files/figure-html/diagnostics-1.png)

``` r

residuals(fit)[1:10]
#  [1] -0.25261274 -1.93023318 -0.07225362  0.95829276  0.49272534 -0.03935493
#  [7]  1.70465838  0.85678723 -0.11045099 -0.20645550
```

## Likelihood and Information Criteria

These metrics are useful for comparing model fit.
[`logLik()`](https://rdrr.io/r/stats/logLik.html) gives the
log-likelihood, [`AIC()`](https://rdrr.io/r/stats/AIC.html) the Akaike
Information Criterion (lower is better), and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the
variance-covariance matrix of the parameters.

``` r

logLik(fit)
# 'log Lik.' -224.8705 (df=5)
AIC(fit)
# [1] 459.741
vcov(fit)
#              (Intercept)           x1B            x2           mu        sigma
# (Intercept)  0.023076413 -0.0183948698 -0.0025109549 -0.010223513 -0.007322165
# x1B         -0.018394870  0.0525980308  0.0002861074  0.002778938 -0.001477897
# x2          -0.002510955  0.0002861074  0.0116456673 -0.002750519 -0.001567103
# mu          -0.010223513  0.0027789382 -0.0027505187  0.027457194  0.008130989
# sigma       -0.007322165 -0.0014778974 -0.0015671034  0.008130989  0.033652981
```

## Type I Analysis of Deviance

The function `anova(fit)` provides a sequential (Type I) analysis of
deviance.  
This examines the incremental contribution of each predictor to the
model’s fit, based on the order in which they appear in the formula.

``` r

anova(fit)
# Warning in cpn(current_formula, data = data, k_max = x$k_max): k_max = 10 may
# be too small and estimates may be biased; refit with k_max = 100 and compare
#       Term     Df Deviance Resid. Df Resid. Dev   Pr(>Chi) Signif
#  Residuals                        97      112.3                  
#         x1      1   6.7993        96     108.16  0.0091193     **
#         x2      1   21.657        95     98.288 3.2607e-06    ***
# ---
# Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Model Update and Comparison

You can update a model (e.g., remove predictors) and compare nested
models using the likelihood ratio test:

``` r

fit2 <- update(fit, . ~ . - x2)

anova(fit, fit2)  # Likelihood ratio test
#    Model Resid. Df Resid. Dev     Df Deviance   Pr(>Chi) Signif
#  Model 1        95     98.288                                  
#  Model 2        96     108.16      1   21.657 3.2607e-06    ***
# ---
# Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Prediction

Once you have fitted a Compound Poisson-Normal (CPN) regression model
using the
[`cpn()`](https://laszlopecze77.github.io/CPN/reference/cpn.md)
function, you can generate predictions on both the **original data** and
**new observations** using the
[`predict()`](https://rdrr.io/r/stats/predict.html) method for `cpn`
objects.

This method supports three prediction types:

- **“link”**: Returns the linear predictor $`\eta = X\beta`$.
- **“rate”**: Returns the rate component $`\exp(\eta)`$, representing
  the expected number of latent events.
- **“response”**: Returns the expected response
  $`\mathbb{E}[Y] = \mu \cdot \exp(\eta)`$, combining the frequency and
  magnitude components of the compound distribution.

Additionally, confidence intervals can be requested using the
`interval = "confidence"` argument, which computes approximate
**normal-theory confidence intervals** using the **delta method**.

### Predicting on the Original Data

By default, [`predict()`](https://rdrr.io/r/stats/predict.html) uses the
original dataset used for model fitting. You can obtain point estimates
or confidence intervals for the fitted values.

``` r

# Point predictions on the response scale
predict(fit, type = "response")[1:5]
# [1] 2.080966 1.789137 1.775451 2.061602 1.609635

# Confidence intervals for response predictions
predict(fit, type = "response", interval = "confidence")[1:5, ]
#        fit      lwr      upr
# 1 2.080966 1.379509 2.782423
# 2 1.789137 1.163118 2.415155
# 3 1.775451 1.152607 2.398296
# 4 2.061602 1.063355 3.059849
# 5 1.609635 1.023017 2.196254
```

### Predicting on New Data

To make predictions on new data, provide a `data.frame` to the `newdata`
argument. The function will internally align factor levels and construct
the appropriate model matrix.

``` r

# Define new observations
new_df <- data.frame(
  x1 = c("A", "A", "B", "B"),
  x2 = c(-0.5, -0.2, -0.3, -0.3)
)

# Predictions on the link scale (linear predictor η)
predict(fit, newdata = new_df, type = "link", interval = "confidence")
#          fit         lwr       upr
# 1  0.3694036  0.03853064 0.7002765
# 2  0.5302239  0.22314926 0.8372985
# 3 -0.1305992 -0.52875528 0.2675569
# 4 -0.1305992 -0.52875528 0.2675569

# Predictions on the rate scale (exp(η))
predict(fit, newdata = new_df, type = "rate", interval = "confidence")
#         fit       lwr      upr
# 1 1.4468714 1.0392826 2.014310
# 2 1.6993127 1.2500071 2.310118
# 3 0.8775694 0.5893381 1.306768
# 4 0.8775694 0.5893381 1.306768

# Predictions on the response scale (μ × exp(η))
predict(fit, newdata = new_df, type = "response", interval = "confidence")
#         fit       lwr      upr
# 1 1.3895811 0.8459619 1.933200
# 2 1.6320268 1.0407399 2.223314
# 3 0.8428212 0.4475684 1.238074
# 4 0.8428212 0.4475684 1.238074
```

### Confidence Intervals

When `interval = "confidence"` is used:

- On the **link** and **rate** scales, confidence intervals are based
  solely on the uncertainty in the regression coefficients ($`\beta`$).
- On the **response** scale, the intervals additionally incorporate
  uncertainty in the mean magnitude parameter ($`\mu`$) using the
  **delta method**:

``` math
\text{SE}[\mu \cdot \exp(\eta)] \approx \sqrt{(\mu \cdot \exp(\eta))^2 \cdot \text{Var}[\eta] + (\exp(\eta))^2 \cdot \text{Var}[\mu]}
```

This provides a more accurate reflection of total uncertainty when
predicting expected values of the compound outcome.

\`\`\`

## Conclusion

The `CPN` package enables effective modeling of semicontinuous data
using the Compound Poisson-Normal model. It supports flexible model
specification, S3 methods for diagnostics and inference, and prediction
on new data. For more advanced use, refer to the function documentation
or the package reference manual.

## References

D. C. Nascimento, Abraão, Leandro C. Rêgo, and Raphaela L. B. A.
Nascimento. 2019. “Compound Truncated Poisson Normal Distribution:
Mathematical Properties and Moment Estimation.” *Inverse Problems &Amp;
Imaging* 13 (4): 787–803. <https://doi.org/10.3934/ipi.2019036>.

Hu, Haoran, Xinjun Wang, Site Feng, et al. 2024. “A Unified Model-Based
Framework for Doublet or Multiplet Detection in Single-Cell Multiomics
Data.” *Nature Communications* 15 (1): 5562.

Raqab, Mohammad Z, Debasis Kundu, and Fahimah A Al-Awadhi. 2021.
“Compound Zero-Truncated Poisson Normal Distribution and Its
Applications.” *Communications in Statistics-Theory and Methods* 50
(13): 3030–50.
