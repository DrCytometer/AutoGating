# Negative Population

Peak and standard deviation of the negative population of one channel in
one sample. The peak is the density peak nearest zero on an arcsinh
scale, so the dead cells and debris that compensation throws far below
zero, a peak of their own in some channels, are not taken for it. The
standard deviation comes from the events just below that peak alone
([`negative.spread`](https://drcytometer.github.io/AutoGating/reference/negative.spread.md),
as in
[`threshold.robust.tail`](https://drcytometer.github.io/AutoGating/reference/threshold.robust.tail.md)),
which outliers hardly move.

## Usage

``` r
negative.population(a)
```

## Arguments

- a:

  Numeric vector of finite raw values.

## Value

Numeric vector with `peak` and `spread`.

## Details

Negative population of one sample
