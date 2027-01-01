# Predict Method for CPN Model Objects

Computes predictions from a fitted Compound Poisson-Normal (CPN)
regression model. Supports predictions on the link, rate, or response
scale, with optional confidence intervals.

## Usage

``` r
# S3 method for class 'cpn'
predict(
  object,
  newdata = NULL,
  type = c("link", "rate", "response"),
  interval = c("none", "confidence"),
  level = 0.95,
  ...
)
```

## Arguments

- object:

  An object of class `cpn`, typically the result of a call to a function
  fitting a Compound Poisson-Normal regression model.

- newdata:

  An optional data frame in which to look for variables with which to
  predict. If omitted, the original model data is used.

- type:

  Type of prediction: `"link"` returns the linear predictor \\\eta =
  X\beta\\; `"rate"` returns \\\exp(\eta)\\; `"response"` returns the
  mean response \\E\[Y\] = \mu \cdot \exp(\eta)\\.

- interval:

  Type of interval calculation. Either `"none"` (default) or
  `"confidence"` for confidence intervals around the predicted values.

- level:

  Confidence level for the interval. Defaults to 0.95.

- ...:

  Further arguments passed to or from other methods (not currently
  used).

## Value

If `interval = "none"`, returns a numeric vector of predicted values on
the specified scale. If `interval = "confidence"`, returns a data frame
with columns:

- `fit`:

  Predicted value

- `lwr`:

  Lower bound of the confidence interval

- `upr`:

  Upper bound of the confidence interval

## Details

For predictions on the response scale with confidence intervals, the
standard errors of both the linear predictor and the estimated `mu`
parameter are combined using the delta method.

Factor levels in `newdata` are aligned to match those used in the
original model fit, and unknown levels are an error. There is one
prediction per row of `newdata`; rows with missing predictors give `NA`.

## See also

[`cpn`](https://laszlopecze77.github.io/CPN/reference/cpn.md),
[`vcov`](https://rdrr.io/r/stats/vcov.html),
[`model.matrix`](https://rdrr.io/r/stats/model.matrix.html),
[`predict`](https://rdrr.io/r/stats/predict.html)

## Examples

``` r
set.seed(123)
data <- simulate_cpn_data()

fit <- cpn(y ~ x1 + x2, data = data)
#> Warning: k_max = 10 may be too small and estimates may be biased; refit with k_max = 100 and compare
predict(fit, type = "response", interval = "confidence")
#>           fit        lwr       upr
#> 1   2.0809657 1.37950885 2.7824226
#> 2   1.7891367 1.16311833 2.4151550
#> 3   1.7754515 1.15260688 2.3982960
#> 4   2.0616020 1.06335491 3.0598491
#> 5   1.6096353 1.02301662 2.1962541
#> 6   2.2316713 1.12083998 3.3425027
#> 7   0.4315307 0.16832207 0.6947394
#> 8   1.3542021 0.75374624 1.9546579
#> 9   1.9414410 1.27797294 2.6049090
#> 10  2.0396852 1.34985131 2.7295192
#> 11  1.2132859 0.67644691 1.7501250
#> 12  0.7561923 0.38953699 1.1228477
#> 13  0.8279505 0.43770010 1.2182010
#> 14  1.0523343 0.57045014 1.5342184
#> 15  0.5572547 0.25332572 0.8611837
#> 16  2.1377377 1.41975717 2.8557182
#> 17  1.2587141 0.70197573 1.8154525
#> 18  1.8690870 1.22390968 2.5142642
#> 19  2.9785423 1.94167814 4.0154064
#> 20  5.4522066 2.86843070 8.0359825
#> 21  1.3962782 0.85141124 1.9411451
#> 22  0.2870637 0.07748785 0.4966396
#> 23  3.1148474 2.01387291 4.2158218
#> 24  1.2421659 0.72550614 1.7588257
#> 25  1.2563579 0.73712808 1.7755878
#> 26  3.1481403 2.03102782 4.2652528
#> 27  0.8497290 0.45213795 1.2473201
#> 28  0.5144960 0.22410787 0.8048841
#> 29  2.0021611 1.32261053 2.6817116
#> 30  0.9188473 0.49731248 1.3403821
#> 31  1.8223488 1.18850150 2.4561960
#> 32  1.2169604 0.67853336 1.7553874
#> 33  1.4893463 0.92680093 2.0518917
#> 34  1.3982890 0.77678993 2.0197880
#> 35  0.8795227 0.47173603 1.2873094
#> 36  2.1703616 1.44260016 2.8981231
#> 37  3.2707397 2.09263228 4.4488472
#> 38  2.2940595 1.52729396 3.0608250
#> 39  1.5254887 0.95587407 2.0951033
#> 40  1.8324585 0.97628897 2.6886281
#> 41  3.0944851 2.00328939 4.1856809
#> 42  1.3281643 0.73988267 1.9164459
#> 43  1.1250148 0.62518903 1.6248407
#> 44  1.2974957 0.77079918 1.8241922
#> 45  3.7675994 2.31890715 5.2162917
#> 46  1.3168683 0.78664101 1.8470956
#> 47  5.8684750 2.96416104 8.7727889
#> 48  2.2510639 1.12703398 3.3750937
#> 49  1.6010903 1.01623635 2.1859443
#> 50  1.0479177 0.56686553 1.5289700
#> 51  0.6763760 0.33514186 1.0176101
#> 52  2.0849466 1.38235155 2.7875417
#> 53  1.5916841 1.00876236 2.1746059
#> 54  1.5079179 0.94175610 2.0740797
#> 55  1.0907922 0.60172841 1.5798560
#> 56  0.9662641 0.52767906 1.4048492
#> 57  0.6498965 0.31697438 0.9828187
#> 58  0.7429744 0.32627932 1.1596696
#> 59  0.8073425 0.42395665 1.1907283
#> 60  2.9733243 1.93885053 4.0077980
#> 61  1.3345728 0.80110734 1.8680383
#> 62  1.3712598 0.76272606 1.9797936
#> 63  0.4158316 0.15797409 0.6736892
#> 64  1.7634132 1.14333575 2.3834906
#> 65  2.4000117 1.59740650 3.2026170
#> 66  1.1632973 0.64768589 1.6789087
#> 67  1.9226141 1.26399539 2.5812329
#> 68  1.2886232 0.76354014 1.8137063
#> 69  1.1520433 0.65172967 1.6523569
#> 70  1.0492061 0.56791107 1.5305012
#> 71  1.0543099 0.58258237 1.5260374
#> 72  1.0932180 0.60370485 1.5827312
#> 73  1.3966328 0.85169972 1.9415659
#> 74  1.5836835 1.00239676 2.1649702
#> 75  4.8815905 2.71398504 7.0491960
#> 76  0.6979070 0.34987897 1.0459350
#> 77  1.1229992 0.62399331 1.6220052
#> 78  1.8942604 1.24282477 2.5456961
#> 79  0.5910821 0.27654756 0.9056165
#> 80  0.9527468 0.51907703 1.3864165
#> 81  2.1472693 1.09303316 3.2015054
#> 82  1.2609389 0.70321106 1.8186667
#> 83  1.8573297 1.21503768 2.4996218
#> 84  0.7892540 0.41183231 1.1666757
#> 85  0.3292758 0.10280500 0.5557465
#> 86  1.8153771 0.96932622 2.6614280
#> 87  0.8303020 0.39332735 1.2672767
#> 88  2.7012055 1.78457408 3.6178370
#> 89  2.7544799 1.26455802 4.2444018
#> 90  0.8377896 0.39916275 1.2764164
#> 91  1.4419895 0.79910256 2.0848765
#> 92  0.8600749 0.45896405 1.2611858
#> 93  0.7821259 0.35609498 1.2081569
#> 94  0.4394881 0.17359772 0.7053785
#> 95  0.4194915 0.16037896 0.6786041
#> 96  1.3667482 0.82736281 1.9061336
#> 97  0.8298056 0.39294095 1.2666703
#> 98  1.4313096 0.79369793 2.0689213
#> 99  5.6003931 2.90405601 8.2967303
#> 100 0.9112853 0.45704319 1.3655274
```
