# Fitter Function for IV Predictability Tests

Basic function called by `ivx_iv`. Should only be used directly by
experienced users.

## Usage

``` r
ivx_iv_fit(y, x, instruments = "comb", d = 0.5, kappa = 0.2, eta = 0.85, ...)
```

## Arguments

- y:

  vector of observations of length `n`, or a matrix with `n` rows.

- x:

  design matrix of dimension `n * p`.

- instruments:

  instrument set; see Details.

- d:

  memory of the fractional instrument \\\Delta\_+^{1-d} x\_{t-1}\\ for
  `"frac"` and `"comb"` (Section 2.2, case 3), in (0, 1/2\]; the paper's
  simulations use 1/2.

- kappa, eta:

  the long-difference lag is \\k_T = \min\\\lfloor \kappa T^\eta
  \rfloor, t - 1\\\\ (Section 2.2, case 4), with \\\kappa \> 0\\, \\0 \<
  \eta \< 1\\; the paper's simulations use 0.2 and 0.85.

- ...:

  currently unused.

## Examples

``` r
ivx_iv_fit(kms$Ret, as.matrix(kms$DP))$tstat
#>       x1 
#> 0.490082 
```
