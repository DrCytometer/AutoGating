# Axis Agreements

Agreement of tail and of the best mixture on each axis

## Usage

``` r
fj.axis.agreements(fit, chosen)
```

## Arguments

- fit:

  Fit scores (`fj.fit.scores`).

- chosen:

  Chosen per-axis labels (`fj.pick.fit`).

## Value

List, one entry per axis (`NULL` for an axis kept as it is): tail and
mixture (the agreement with the default tail and with the best-scoring
other candidate on that axis, the other axis as chosen), tail.label
(tail or robust_tail) and label (that other candidate).
