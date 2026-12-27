# Predictions from an IVX fit

The one-step-ahead conditional mean \\\hat\mu + \hat\beta' x_t\\ of the
predictive regression: each row of `newdata` holds the predictors
\\x_t\\, and the value returned for it predicts \\y\_{t+1}\\. Fitting on
a training sample and predicting over the full sample gives an
out-of-sample path with the coefficients held fixed.

## Usage

``` r
# S3 method for class 'ivx'
predict(object, newdata, ...)
```

## Arguments

- object:

  a fitted `ivx` object (plain
  [`ivx()`](https://kvasilopoulos.github.io/ivx/reference/ivx.md),
  `horizon = 1`, no `lag_y` and no weights).

- newdata:

  a data frame containing the predictors. If omitted, the fitted values
  of the estimation sample are returned.

- ...:

  further arguments, currently ignored.

## Value

A numeric vector of predictions, one per row of `newdata`.

## Examples

``` r
# coefficients from the first 600 months, predictions for the rest
train <- ivx(Ret ~ DP + TBL, data = kms[1:600, ])
head(predict(train, newdata = kms[601:nrow(kms), ]))
#>           1           2           3           4           5           6 
#> 0.001937467 0.002291050 0.002555497 0.002850101 0.003024174 0.003006174 
```
