# Running Sum

Running sum of one set over one ranking

## Usage

``` r
running.sum(r, at, sign)
```

## Arguments

- r:

  Ranking statistic of every feature.

- at, sign:

  Features of the set and their signs.

## Value

List with curve (from 0, one value more than features), position (rank
of each feature of the set), ranked (the statistics in order, the set's
multiplied by their signs), es and leading (whether each feature is in
the leading edge: those up to the furthest point of the curve).
