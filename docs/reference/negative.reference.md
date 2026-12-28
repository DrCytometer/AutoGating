# Negative Reference

The negative value \\(r\\) of Parks, Roederer & Moore 2006 for one
channel. A sample counts only when its negative events are a population
(at least `min.fraction` of its events): in a channel where nearly every
event is positive, the few negative events are outliers whose 5th
percentile can lie a hundred times further out than the spread at zero.
\\(r\\) is the median over the samples with at least `min.events`
negative events of each one's 5th percentile of the negative events, so
one sample cannot set it; when no sample has that many, the 5th
percentile of the counted samples' negative events pooled, if they reach
`min.events` together.

## Usage

``` r
negative.reference(
  x,
  min.fraction = ag.defaults$auto.w.min.negative.fraction,
  min.events = ag.defaults$auto.w.min.negative.events
)
```

## Arguments

- x:

  List of numeric vectors of raw values, one per sample (a numeric
  vector is one sample).

- min.fraction:

  Smallest share of a sample's events below zero for its negatives to
  count.

- min.events:

  Fewest negative events for a sample's own estimate.

## Value

Numeric \\(r\\), or `NULL` when no sample counts.

## Details

Negative reference value of one channel
