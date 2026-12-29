# Population Shape

Tells from the cells whether a population is mostly positive for a
marker, has a positive and a negative part, or is nearly negative (see
the header of `population_shape.R`).

## Usage

``` r
population.shape(
  x,
  anchor,
  zero = NA_real_,
  usual.spread = NA_real_,
  tail.fraction = ag.defaults$tail.fraction
)
```

## Arguments

- x:

  Values of the population (transformed scale).

- anchor:

  Values of the anchor, the cells left by the last clean-up gate.

- zero:

  Zero on the same scale; `NA` when the scale does not extend below it.

- usual.spread:

  Usual spread of negative cells; `NA` when not known.

- tail.fraction:

  As in
  [`threshold.robust.tail`](https://drcytometer.github.io/AutoGating/reference/threshold.robust.tail.md).

## Value

List with `shape` ("positive", "two", "dip", "unclear" or "negative");
`threshold`, for a dip and for a positive population whose threshold is
set from zero, otherwise `NA`; and the measures `shift`, `height`,
`mirrored` and `mirrored.edge`, the mirrored share of the cells more
than 2 spreads above the peak.

## Details

Shape of a population on one marker

## Examples

``` r
set.seed( 1 )
negative <- rnorm( 2000, 0.2, 0.04 )
population.shape( negative, negative )$shape
population.shape( c( negative, rnorm( 1000, 0.6, 0.05 ) ), negative )$shape
population.shape( rnorm( 2000, 0.6, 0.05 ), negative )$shape
```
