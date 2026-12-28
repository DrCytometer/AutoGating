# Nudge Threshold

Converts a display-scale threshold to raw units, multiplies it by
`factor` (2 = twice the intensity, i.e. stricter), and converts it back.
A threshold at or below zero in raw units is left unchanged.

## Usage

``` r
nudge.threshold(t, factor, transform.params = NULL)
```

## Arguments

- t:

  Threshold on the display scale.

- factor:

  Multiplier.

- transform.params:

  Transform parameters of the channel (see
  [`make.transform`](https://drcytometer.github.io/AutoGating/reference/make.transform.md));
  `NULL` for untransformed data.

## Value

List with `threshold` and `note` (empty unless the factor could not be
applied).

## Details

Multiply a threshold in raw units
