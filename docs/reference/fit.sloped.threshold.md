# Fit Sloped Threshold

The positive boundary on the separation channel along the other plot
channel: the robust tail of the negatives in each slice of that channel,
passing through the straight threshold of the gate's algorithm.

1.  The negatives are the events below the straight threshold of
    `algorithm`, or below a 2-component mixture's where that is lower.

2.  Their main body on the other channel is cut into slices
    ([`traced.line`](https://drcytometer.github.io/AutoGating/reference/traced.line.md)).
    The upper edge of a slice is its density peak plus the spread of its
    lower half reflected about that peak
    ([`negative.spread`](https://drcytometer.github.io/AutoGating/reference/negative.spread.md)),
    out to `tail.fraction`. For a mixture or blend the spread counts
    less the further apart the two populations are
    ([`spread.weight`](https://drcytometer.github.io/AutoGating/reference/spread.weight.md)).
    It lies at most two spreads from the edge of all negatives. Slices
    with more than `ag.slope$slice.positives` positive cells above the
    negatives' median are left out: where two markers go together, their
    few events below the line are the lower end of the positives.

3.  The edge is smoothed by LOWESS, within the range of the slices'
    edges, and may not fall towards higher values of the other channel
    ([`rising.line`](https://drcytometer.github.io/AutoGating/reference/rising.line.md)).

4.  The negatives are taken again as the events below this line, and the
    line is traced again (three passes in all), so positive cells found
    at one end only do not lift it.

5.  It is extended past each end of the main body by 5\\ along its end
    slope, and flat beyond that.

6.  With `algorithm = "mixture"`, `"robust_tail"`, `"positive_tail"` or
    `"blend"` the line is shifted so that, at the negatives' median on
    the other channel, it equals the straight threshold. It lies at most
    one spread below and two above that threshold. With `"tail"` it
    stays where it was traced.

With `slope.negatives = "rare"` (positives too rare to form a population
of their own, such as antigen-specific T cells beside a stream of
spillover from a bright marker on the other channel), the slices are
taken over all events and each slice's boundary comes from
[`rare.slice.boundary`](https://drcytometer.github.io/AutoGating/reference/rare.slice.boundary.md);
the line is then smoothed and extended as in steps 3 and 5, and may
fall. With `slope.negatives = "split"` or `"auto"` the boundary comes
from
[`fit.split.threshold`](https://drcytometer.github.io/AutoGating/reference/fit.split.threshold.md)
instead. The gate's threshold factor nudges the whole line afterwards
([`sloped.knots`](https://drcytometer.github.io/AutoGating/reference/sloped.knots.md)).

## Usage

``` r
fit.sloped.threshold(values, cond, algorithm, params = list())
```

## Arguments

- values:

  Separation channel values.

- cond:

  Other channel values.

- algorithm:

  Threshold algorithm of the straight threshold.

- params:

  Named list: `tail.fraction`, `axis.lo`, `axis.hi`,
  `mixture.components`, `mixture.cut`, `slope.negatives`,
  `slope.slices`, `slope.min.events`, `slope.body`; for a split boundary
  also `slope.zero` and `slope.above`.

## Value

List with `knots` (k x 2 matrix, or `NULL` when a straight threshold
must be used) and `note` (why not).

## Details

Fit a sloped threshold
