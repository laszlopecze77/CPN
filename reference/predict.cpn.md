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
original model fit.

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
predict(fit, type = "response", interval = "confidence")
#>           fit        lwr       upr
#> 1   2.0809657 1.14804505 3.0138864
#> 2   1.7891367 0.98186833 2.5964050
#> 3   1.7754515 0.97372451 2.5771784
#> 4   2.0616020 0.88788830 3.2353157
#> 5   1.6096353 0.87264901 2.3466217
#> 6   2.2316713 0.92908611 3.5342566
#> 7   0.4315307 0.15945902 0.7036025
#> 8   1.3542021 0.65181249 2.0565917
#> 9   1.9414410 1.07039323 2.8124887
#> 10  2.0396852 1.12541576 2.9539547
#> 11  1.2132859 0.59026090 1.8363110
#> 12  0.7561923 0.35348828 1.1588964
#> 13  0.8279505 0.39425243 1.2616486
#> 14  1.0523343 0.50647515 1.5981934
#> 15  0.5572547 0.23547358 0.8790359
#> 16  2.1377377 1.17869296 3.0967824
#> 17  1.2587141 0.61068786 1.9067403
#> 18  1.8690870 1.02882392 2.7093500
#> 19  2.9785423 1.57117208 4.3859125
#> 20  5.4522066 2.21987024 8.6845430
#> 21  1.3962782 0.73653352 2.0560228
#> 22  0.2870637 0.07577558 0.4983519
#> 23  3.1148474 1.62476363 4.6049311
#> 24  1.2421659 0.63466979 1.8496621
#> 25  1.2563579 0.64415162 1.8685642
#> 26  3.1481403 1.63746578 4.6588148
#> 27  0.8497290 0.40638394 1.2930741
#> 28  0.5144960 0.20957031 0.8194217
#> 29  2.0021611 1.10459386 2.8997283
#> 30  0.9188473 0.44409279 1.3936018
#> 31  1.8223488 1.00150343 2.6431941
#> 32  1.2169604 0.59193404 1.8419867
#> 33  1.4893463 0.79668642 2.1820062
#> 34  1.3982890 0.66998696 2.1265910
#> 35  0.8795227 0.42278883 1.3362566
#> 36  2.1703616 1.19605719 3.1446660
#> 37  3.2707397 1.68296500 4.8585145
#> 38  2.2940595 1.26026486 3.3278541
#> 39  1.5254887 0.81973067 2.2312467
#> 40  1.8324585 0.82355669 2.8413604
#> 41  3.0944851 1.61692072 4.5720496
#> 42  1.3281643 0.64083932 2.0154893
#> 43  1.1250148 0.54895111 1.7010786
#> 44  1.2974957 0.67152898 1.9234624
#> 45  3.7675994 1.84806741 5.6871315
#> 46  1.3168683 0.68436264 1.9493740
#> 47  5.8684750 2.27554863 9.4614013
#> 48  2.2510639 0.93345143 3.5686763
#> 49  1.6010903 0.86732340 2.3348572
#> 50  1.0479177 0.50347234 1.5923631
#> 51  0.6763760 0.30686986 1.0458821
#> 52  2.0849466 1.15021198 3.0196813
#> 53  1.5916841 0.86144827 2.3219200
#> 54  1.5079179 0.80855055 2.2072853
#> 55  1.0907922 0.53259894 1.6489854
#> 56  0.9662641 0.46923742 1.4632908
#> 57  0.6498965 0.29115381 1.0086393
#> 58  0.7429744 0.29741633 1.1885326
#> 59  0.8073425 0.38266720 1.2320178
#> 60  2.9733243 1.56906892 4.3775796
#> 61  1.3345728 0.69605629 1.9730894
#> 62  1.3712598 0.65890453 2.0836151
#> 63  0.4158316 0.15006332 0.6816000
#> 64  1.7634132 0.96653528 2.5602910
#> 65  2.4000117 1.31323226 3.4867912
#> 66  1.1632973 0.56713070 1.7594638
#> 67  1.9226141 1.05966189 2.7855664
#> 68  1.2886232 0.66563837 1.9116081
#> 69  1.1520433 0.57407701 1.7300095
#> 70  1.0492061 0.50434837 1.5940639
#> 71  1.0543099 0.51430724 1.5943125
#> 72  1.0932180 0.53424503 1.6521910
#> 73  1.3966328 0.73676484 2.0565007
#> 74  1.5836835 0.85644056 2.3109264
#> 75  4.8815905 2.12219907 7.6409819
#> 76  0.6979070 0.31956362 1.0762504
#> 77  1.1229992 0.54798270 1.6980158
#> 78  1.8942604 1.04338702 2.7451339
#> 79  0.5910821 0.25590354 0.9262606
#> 80  0.9527468 0.46213073 1.4433629
#> 81  2.1472693 0.90930467 3.3852339
#> 82  1.2609389 0.61167385 1.9102039
#> 83  1.8573297 1.02198576 2.6926737
#> 84  0.7892540 0.37241608 1.2060920
#> 85  0.3292758 0.09938950 0.5591620
#> 86  1.8153771 0.81832847 2.8124257
#> 87  0.8303020 0.35577821 1.3048258
#> 88  2.7012055 1.45390727 3.9485038
#> 89  2.7544799 1.02519565 4.4837642
#> 90  0.8377896 0.36082188 1.3147573
#> 91  1.4419895 0.68750643 2.1964726
#> 92  0.8600749 0.41210592 1.3080440
#> 93  0.7821259 0.32346375 1.2407881
#> 94  0.4394881 0.16423667 0.7147396
#> 95  0.4194915 0.15224980 0.6867332
#> 96  1.3667482 0.71721820 2.0162782
#> 97  0.8298056 0.35544404 1.3041672
#> 98  1.4313096 0.68326999 2.1793492
#> 99  5.6003931 2.24112406 8.9596622
#> 100 0.9112853 0.41054967 1.4120209
```
