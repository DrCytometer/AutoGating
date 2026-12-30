# Fit Split Threshold

The positive boundary of one marker (FOXP3) on cells that are negative
and cells that are positive for another (CD127), joined into one line
that never falls towards higher values of the other marker:

1.  A 2-component mixture on the other channel splits the cells.

2.  The threshold of the cells below the split comes from `algorithm`,
    that of the cells above it from their robust tail, where that is
    higher. Most cells below the split can be positive (their density
    peak is above the robust tail of the others), as for naive B cells.
    The few negative cells are then hidden, and the threshold lies
    between the negative peak of the cells above the split and that
    positive peak, equally many spreads from both; the spreads are those
    of the negatives' lower and the positives' upper half.

3.  Each threshold is placed where its cells are densest on the other
    channel, since most of the cells it was calculated on lie there, and
    the two points are joined by a straight line.

4.  Below the lower point the line falls gently to the robust tail of
    the cells below the split one level up in the hierarchy
    (`slope.above`), which it reaches at the other channel's zero, and
    is flat below zero. It is flat from the lower point on when that
    tail is not lower, when the cells below the split are themselves at
    zero (closer than one spread), when the zero or the population above
    is not known, or with `slope.level`.

5.  Above the upper point the slope eases off to flat, within one spread
    of the negatives
    ([`negative.spread`](https://drcytometer.github.io/AutoGating/reference/negative.spread.md)).

With `slope.negatives = "auto"` there is no boundary, so that the gate
keeps its straight threshold, in two cases. The robust tail above the
split is lower than the threshold below it, so that the boundary would
have to fall. Or the cells above the split do not show the negatives:
their density peak is above the straight threshold (two markers of the
same cells, such as CD19 and CD20) or more than `ag.slope$auto.shift`
spreads of the negatives from the peak of all negatives, or one of the
two points lies more than `ag.slope$line.fall` spreads below or
`ag.slope$auto.rise` above the straight threshold.

With `slope.negatives = "split"` the brightest and dimmest events are
not left out unless `quantile.trim`, `axis.lo` or `axis.hi` is set: the
positive cells of a fraction can be so few that they are a good part of
the brightest 0.1\\

## Usage

``` r
fit.split.threshold(values, cond, algorithm, params = list())
```

## Arguments

- values:

  Separation channel values.

- cond:

  Other channel values.

- algorithm:

  Threshold algorithm of the cells below the split.

- params:

  Named list: `tail.fraction`, `axis.lo`, `axis.hi`,
  `mixture.components`, `mixture.cut`, `slope.min.events` (fewest events
  on each side), `slope.zero` (zero of the other channel in display
  units), `slope.level` (`TRUE` for a line that stays level below the
  lower point, for a threshold between dim and bright cells) and
  `slope.above` (matrix of separation and other channel values, the
  events of the population above the gate's parent).
  [`sloped.knots`](https://drcytometer.github.io/AutoGating/reference/sloped.knots.md)
  sets the last two.

## Value

As
[`fit.sloped.threshold`](https://drcytometer.github.io/AutoGating/reference/fit.sloped.threshold.md).

## Details

Fit a boundary on the two sides of another marker
