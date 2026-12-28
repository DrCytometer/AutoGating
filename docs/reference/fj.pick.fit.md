# Pick Fit

The best-scoring combination, then, axis by axis, the default (the
threshold from the population above where that is a candidate, else tail
or robust_tail) unless the other candidate agrees better by at least
`fj.review$upstream.margin` or `fj.review$mixture.margin`.

## Usage

``` r
fj.pick.fit(fit, clear = list())
```

## Arguments

- fit:

  Fit scores (`fj.fit.scores`).

- clear:

  List, one entry per axis: labels of the populations above of which at
  most half carry the marker; they take the larger margin.

## Value

Per-axis labels of the chosen combination, or `NULL`.

## Details

Candidate combination chosen from the fit scores
