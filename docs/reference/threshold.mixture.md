# Mixture Threshold

Point between two components' means where their weighted densities are
equal: the lowest and highest component (`cut = "outer"`), the lowest
two (`"lower"`) or the highest two (`"upper"`); with two components the
three are the same. Falls back to the midpoint of the means when the
densities do not cross between them.

## Usage

``` r
threshold.mixture(x, n.components = 2L, cut = "outer")
```

## Arguments

- x:

  Numeric vector.

- n.components:

  2 or 3.

- cut:

  `"outer"`, `"lower"` or `"upper"`.

## Value

Numeric threshold.

## Details

Gaussian mixture crossover threshold
