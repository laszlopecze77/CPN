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

To use the package, load it:

``` r

library(CPN)
```

## Simulating Data

We’ll simulate a dataset that mimics typical CPN behavior. This includes
both categorical and continuous predictors, and outcomes generated via a
Poisson count of normally distributed values.

The package function
[`simulate_cpn_data()`](https://laszlopecze77.github.io/CPN/reference/simulate_cpn_data.md)
uses these true values by default, so you can compare them with the
estimates below:

- $`\log \lambda = 0.5 - 0.3 \cdot [x_1 = B] + 0.7 \cdot x_2`$
- $`\mu = 1`$ and $`\sigma = 2`$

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

Visualize the response `y` in each group of `x1`.

``` r

stripchart(
  y ~ x1, data = data,
  vertical = TRUE, method = "jitter",
  pch = 19, cex = 0.6,
  col = c("blue", "red"),
  xlab = "x1", ylab = "y",
  main = "y by x1"
)
```

![](CPN-vignette_files/figure-html/simuplot-1.png)

## Fit the CPN Model

Fit a Compound Poisson-Normal regression model to the data using a
standard formula interface. The response variable y is modeled as a
function of predictors x1 (categorical) and x2 (continuous).

``` r

fit <- cpn(y ~ x1 + x2, data = data)
# Warning in check_k_max(beta_hat, X, y, k_max, offset, lambda_hat, fit$value):
# k_max = 10 may be too small and estimates may be biased; refit with k_max = 100
# and compare
```

## Choosing the Truncation Parameter (`k_max`)

The CPN likelihood involves an infinite summation over the possible
values of the latent Poisson variable. Since evaluating an infinite sum
is not computationally feasible, the calculation is approximated using a
finite number of terms, controlled by `k_max`.

The default value is `k_max = 10`. However, this may be insufficient for
some datasets. A value that is too small can result in an inaccurate
likelihood and potentially biased parameter estimates.

Increasing `k_max` improves the approximation but also increases
computational time, as more terms must be evaluated during model
fitting. Therefore, the goal is to select a value large enough to obtain
stable estimates without unnecessary computational cost.

The package automatically warns when the default truncation limit may be
insufficient. In such cases, we recommend refitting the model with
larger values of `k_max` and comparing the parameter estimates:

``` r

# Refit using larger truncation limits
fit30 <- cpn(y ~ x1 + x2, data = data, k_max = 30)
fit100 <- cpn(y ~ x1 + x2, data = data, k_max = 100)

# Compare parameter estimates
rbind(
  k_max_10 = coef(fit),
  k_max_30 = coef(fit30),
  k_max_100 = coef(fit100)
)
#           (Intercept)        x1B        x2        mu    sigma
# k_max_10    0.6374374 -0.6072163 0.5360677 0.9604040 1.706180
# k_max_30    0.6544089 -0.6220968 0.5539173 0.9405269 1.695273
# k_max_100   0.6544089 -0.6220968 0.5539173 0.9405269 1.695273
```

The estimates obtained with `k_max = 10` differ from those obtained with
larger values, whereas the estimates for `k_max = 30` and `k_max = 100`
are identical to the displayed precision. Thus, `k_max = 30` appears
sufficient for this dataset.

For the subsequent analyses, we use `fit30`, the model fitted with
`k_max = 30`.

**Recommendation:** When a warning is issued, increase `k_max` (e.g., to
100) and compare the parameter estimates. Choose the smallest value that
provides stable estimates, balancing numerical accuracy and
computational efficiency.

## Summary of Results

Obtain a summary of the fitted model, including coefficient estimates,
standard errors, z-values, and p-values. The summary also includes
estimates of `mu` and `sigma` (mean and standard deviation of the normal
component) and model fit statistics such as AIC.

``` r

summary(fit30)
# Call:
# cpn(formula = y ~ x1 + x2, data = data, k_max = 30)
# 
# Deviance Residuals:
#     Min      1Q  Median      3Q     Max 
# -2.2129 -0.8704 -0.1514  0.5503  2.9161 
# 
# Coefficients:
#             Estimate Std.Error z.value      Pr.z    
# (Intercept)  0.65441   0.15751  4.1547 3.257e-05 ***
# x1B         -0.62210   0.23207 -2.6806  0.007349 ** 
# x2           0.55392   0.11647  4.7560 1.975e-06 ***
# ---
# Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# 
# Estimated mu parameter: 0.9405
# Estimated sigma parameter: 1.6953
# 
# Null deviance: 112.95 on 97 degrees of freedom
# Residual deviance: 100.90 on 95 degrees of freedom
# AIC: 459.48
```

### Reading the output

The coefficients act on the logarithm of the expected number of events,
$`\lambda`$. Holding other predictors fixed, a one-unit increase in `x2`
multiplies $`\lambda`$, and therefore $`\mathbb{E}[Y] = \lambda\mu`$, by
`exp(coefficient)`. The `x1B` coefficient gives the same kind of ratio
for group B compared with group A.

`mu` is the average contribution of one event and `sigma` is its
standard deviation. It is assumed that predictors change only the event
rate (`lambda`), not the event size (`mu` and `sigma`). If groups may
differ in event size, fit each group separately with `y ~ 1` and compare
the estimates.

``` r

exp(coef(fit30, full = FALSE)[-1])
#       x1B        x2 
# 0.5368176 1.7400559
```

## Extracting Model Components

You can directly access key components of the fitted model object:

``` r

fit30$coefficients
# (Intercept)         x1B          x2 
#   0.6544089  -0.6220968   0.5539173
fit30$mu
#        mu 
# 0.9405269
fit30$sigma
#    sigma 
# 1.695273
fit30$fitted_values[1:10]
#  [1] 2.0821715 1.7811893 1.7671130 2.0731920 1.5968539 2.2501486 0.4119374
#  [8] 1.3428909 1.9380821 2.0395060
```

## Coefficients

Use [`coef()`](https://rdrr.io/r/stats/coef.html) to extract model
coefficients. Setting `full = FALSE` shows only the linear predictor
coefficients, excluding auxiliary parameters such as `mu` and `sigma`.

``` r

coef(fit30)
# (Intercept)         x1B          x2          mu       sigma 
#   0.6544089  -0.6220968   0.5539173   0.9405269   1.6952733
coef(fit30, full = FALSE)
# (Intercept)         x1B          x2 
#   0.6544089  -0.6220968   0.5539173
```

## Diagnostics and Residuals

Basic diagnostic plots and residuals help assess model fit. Look for
trends or unusually large values in the residual plot, and for marked
departures from the line in the Q-Q plot. Because `y` has a point mass
at zero, the zeros can form a visible band, and exact normality of the
residuals should not be expected.

``` r

plot(fit30)
```

![](CPN-vignette_files/figure-html/diagnostics-1.png)

``` r

plot(fit30, which = "qq")
```

![](CPN-vignette_files/figure-html/diagnostics-2.png)

``` r

residuals(fit30)[1:10]
#  [1] -0.26855375 -1.94618638 -0.08230524  0.95717838  0.49583554 -0.02494426
#  [7]  1.73497655  0.86281782 -0.12209258 -0.22100204
```

## Checking Model Assumptions

Two functions help to check whether the model is suitable for the data.
In both, a p-value below 0.05 indicates a possible problem. A larger
p-value means that no evidence of a problem was found, not that the
assumption has been proven.

### Is the event size common to all observations?

The model lets predictors change only the event rate, and assumes that
`mu` and `sigma` are the same for all observations. For each predictor,
[`check_constant_size()`](https://laszlopecze77.github.io/CPN/reference/check_constant_size.md)
compares the fitted model with one in which `mu` and `sigma` can also
depend on that predictor, using a likelihood ratio test.

``` r

check_constant_size(fit30)
#   variable        LR df   p_value    p_holm      mu_range  sigma_range
# 1       x1 2.7223563  2 0.2563586 0.5127172 0.748 to 1.33 1.56 to 1.83
# 2       x2 0.9000246  2 0.6376203 0.6376203 0.562 to 1.25 1.63 to 1.77
```

Use `p_holm`, which is adjusted for testing several predictors. A value
below 0.05 suggests that the event size may depend on the predictor. The
columns `mu_range` and `sigma_range` show how much the event size would
vary in the larger model.

### Is there variation that the model does not capture?

[`check_extra_variation()`](https://laszlopecze77.github.io/CPN/reference/check_extra_variation.md)
compares the fitted model with one in which the event sizes within an
observation can be correlated (`rho`), and tests whether `rho` is zero.

``` r

check_extra_variation(fit30)
#           rho        LR   p_value
# 1 -0.03438276 0.6446538 0.4220306
```

A p-value below 0.05 indicates that the model may not describe the
variation well. Possible causes include dependent event sizes,
non-Poisson event counts, an omitted predictor, event sizes that differ
between observations, and non-normal event sizes. The test cannot tell
which of these applies, so `rho` should not be read as a proven
correlation.

### Interpreting the checks

With little data, a real problem can easily be missed. With a large
sample, a very small departure can give a small p-value, so the size of
the effect also matters.

## Likelihood and Information Criteria

These metrics are useful for assessing and comparing model fit.
[`logLik()`](https://rdrr.io/r/stats/logLik.html) gives the
log-likelihood, [`AIC()`](https://rdrr.io/r/stats/AIC.html) the Akaike
Information Criterion (lower values indicate a better trade-off between
fit and model complexity), and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the
variance-covariance matrix of the parameters.

``` r

logLik(fit30)
# 'log Lik.' -224.7377 (df=5)
AIC(fit30)
# [1] 459.4754
vcov(fit30)
#               (Intercept)           x1B            x2           mu
# (Intercept)  0.0248092959 -0.0198264749 -0.0007513374 -0.012161340
# x1B         -0.0198264749  0.0538578408 -0.0014290974  0.004636741
# x2          -0.0007513374 -0.0014290974  0.0135644837 -0.004924574
# mu          -0.0121613403  0.0046367407 -0.0049245739  0.029009798
# sigma       -0.0084002667 -0.0006465473 -0.0025044009  0.009187914
#                     sigma
# (Intercept) -0.0084002667
# x1B         -0.0006465473
# x2          -0.0025044009
# mu           0.0091879145
# sigma        0.0339386620
```

## Type I Analysis of Deviance

The function `anova(fit30)` provides a sequential (Type I) analysis of
deviance. This examines the incremental contribution of each predictor
to the model fit, based on the order in which they appear in the
formula.

``` r

anova(fit30)
#  Term     Df Deviance Resid. Df Resid. Dev   Pr(>Chi) Signif
#  NULL                        97     112.95                  
#    x1      1   6.7994        96     108.97  0.0091188     **
#    x2      1   21.922        95      100.9 2.8394e-06    ***
# ---
# Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

`Deviance` is the likelihood ratio statistic, twice the gain in
log-likelihood when a term is added. It is not the difference between
successive `Resid. Dev` values, because `mu` and `sigma` are
re-estimated in every model.

## Model Update and Comparison

You can update a model (e.g., remove predictors) and compare nested
models using the likelihood ratio test:

``` r

fit2 <- update(fit30, . ~ . - x2)

anova(fit30, fit2)
#    Model Resid. Df Resid. Dev     Df Deviance   Pr(>Chi) Signif
#  Model 1        95      100.9                                  
#  Model 2        96     108.97      1   21.922 2.8394e-06    ***
# ---
# Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Prediction

Once you have fitted a Compound Poisson-Normal regression model using
the [`cpn()`](https://laszlopecze77.github.io/CPN/reference/cpn.md)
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
normal-theory confidence intervals using the delta method.

### Predicting on the Original Data

By default, [`predict()`](https://rdrr.io/r/stats/predict.html) uses the
original dataset used for model fitting. You can obtain point estimates
or confidence intervals for the fitted values.

``` r

# Point predictions on the response scale
predict(fit30, type = "response")[1:5]
# [1] 2.082172 1.781189 1.767113 2.073192 1.596854

# Confidence intervals for response predictions
predict(fit30, type = "response",
        interval = "confidence")[1:5, ]
#        fit      lwr      upr
# 1 2.082172 1.380287 2.784056
# 2 1.781189 1.155751 2.406627
# 3 1.767113 1.144828 2.389398
# 4 2.073192 1.070310 3.076074
# 5 1.596854 1.010172 2.183536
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

# Predictions on the link scale
predict(fit30, newdata = new_df,
        type = "link", interval = "confidence")
#          fit         lwr       upr
# 1  0.3774502  0.04395816 0.7109423
# 2  0.5436254  0.22971034 0.8575405
# 3 -0.1338631 -0.53334615 0.2656199
# 4 -0.1338631 -0.53334615 0.2656199

# Predictions on the rate scale
predict(fit30, newdata = new_df,
        type = "rate", interval = "confidence")
#         fit       lwr      upr
# 1 1.4585609 1.0449386 2.035909
# 2 1.7222394 1.2582355 2.357356
# 3 0.8747098 0.5866387 1.304239
# 4 0.8747098 0.5866387 1.304239

# Predictions on the response scale
predict(fit30, newdata = new_df,
        type = "response", interval = "confidence")
#         fit       lwr      upr
# 1 1.3718158 0.8265867 1.917045
# 2 1.6198125 1.0285821 2.211043
# 3 0.8226881 0.4228858 1.222490
# 4 0.8226881 0.4228858 1.222490
```

### Confidence Intervals

When `interval = "confidence"` is used:

- On the **link** and **rate** scales, confidence intervals are based
  solely on the uncertainty in the regression coefficients ($`\beta`$).
- On the **response** scale, the intervals additionally incorporate
  uncertainty in the mean magnitude parameter ($`\mu`$) using the delta
  method:

``` math
\text{SE}[\mu \cdot \exp(\eta)] \approx
\sqrt{
(\mu \cdot \exp(\eta))^2 \cdot \text{Var}[\eta]
+
(\exp(\eta))^2 \cdot \text{Var}[\mu]
+
2 \mu \cdot \exp(2\eta) \cdot \text{Cov}[\eta, \mu]
}
```

This provides a more complete reflection of uncertainty when predicting
expected values of the compound outcome.

## Estimated Marginal Means with `emmeans`

`cpn` objects work with the `emmeans` package, which summarizes and
compares groups while holding numeric predictors at a reference value
(by default, their mean).

``` r

library(emmeans)

# Expected outcome E[Y] in each group
emm <- emmeans(fit30, ~ x1, type = "response", mode = "mean")
emm
#  x1 response    SE  df asymp.LCL asymp.UCL
#  A     1.756 0.316 Inf     1.234       2.5
#  B     0.943 0.224 Inf     0.591       1.5
# 
# Confidence level used: 0.95 
# Intervals are back-transformed from the log scale

# Ratio between the groups
pairs(emm)
#  contrast ratio    SE  df null z.ratio p.value
#  A / B     1.86 0.432 Inf    1   2.681  0.0073
# 
# Tests are performed on the log scale

# Expected number of events (lambda) in each group
emmeans(fit30, ~ x1, type = "response")
#  x1 response    SE  df asymp.LCL asymp.UCL
#  A      1.87 0.295 Inf      1.37      2.54
#  B      1.00 0.199 Inf      0.68      1.48
# 
# Confidence level used: 0.95 
# Intervals are back-transformed from the log scale
```

With `mode = "mean"`, `emmeans` estimates
$`\mathbb{E}[Y] = \lambda\mu`$, and its standard errors include the
uncertainty in `mu`. This requires a positive estimate of `mu`. Without
`mode`, it estimates the event rate $`\lambda`$.

The point estimates agree with
[`predict()`](https://rdrr.io/r/stats/predict.html) at the same
predictor values. The confidence limits differ slightly, because
`emmeans` builds them on the log scale and
[`predict()`](https://rdrr.io/r/stats/predict.html) on the response
scale.

## Conclusion

The `CPN` package enables effective modeling of data with exact zeros
and continuous non-zero values using the Compound Poisson-Normal model.
It supports flexible model specification, S3 methods for diagnostics and
inference, and prediction on new data.

When fitting the model, the truncation parameter `k_max` should be
sufficiently large to ensure stable parameter estimates while avoiding
unnecessary computational cost. For more advanced use, refer to the
function documentation or the package reference manual.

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
