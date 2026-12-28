# Threshold Without Negatives

Negative cells lie around zero. When the lower of two mixture components
is centred nearer to the upper one than to zero, both are positive (CD45
on the cells of spleen or lymph node), and a threshold between them
would divide the positive cells. The threshold is then set halfway
between zero and the upper component, or, where the lowest of three
components does lie at zero (tissue cells beside microglia and
lymphocytes), between the lowest two.

## Usage

``` r
threshold.without.negatives(x, threshold, zero)
```

## Arguments

- x:

  Numeric vector (transformed scale).

- threshold:

  Threshold calculated on `x`.

- zero:

  Zero on the same scale.

## Value

The threshold to use, at most `threshold`.

## Details

Threshold when hardly any cell is negative
