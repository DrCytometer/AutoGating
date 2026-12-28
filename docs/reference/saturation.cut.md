# Saturation Cut

Events above the top of scale (`ag.defaults$scale.top`, 1 on the display
scale: the instrument's top of range T) are off scale; a pile of events
within 0.1\\ saturated. Both are left out of scatter gate calculations.

## Usage

``` r
saturation.cut(values, min.fraction = 5e-04)
```

## Arguments

- values:

  Numeric vector.

- min.fraction:

  Fraction of events at the maximum that counts as a pile.

## Value

Value just below the pile, the top of scale when there are off-scale
events and no pile, or `NULL` when there is neither.

## Details

Cut below a saturated pile or the top of scale
