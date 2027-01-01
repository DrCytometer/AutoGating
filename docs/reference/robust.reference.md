# Robust Reference

A stand-in for the magnitude of
[`negative.reference`](https://drcytometer.github.io/AutoGating/reference/negative.reference.md)
that dead cells, debris and wrongly compensated events hardly move. A
sample's value is the smaller of two estimates of the 5th percentile of
its negative events: from the standard deviation of its negative
population
([`negative.population`](https://drcytometer.github.io/AutoGating/reference/negative.population.md)),
and from the median of its events below zero, where they are a
population. Dead cells inflate the second, and a channel in which every
cell is bright inflates the first. The result is the median over the
samples.

## Usage

``` r
robust.reference(x)
```

## Arguments

- x:

  List of numeric vectors of raw values, one per sample (a numeric
  vector is one sample).

## Value

List with `r`, or `NULL` without a sample of enough events, and
`negatives`, `FALSE` when no sample has a negative population; `r` is
then an upper bound only.

## Details

Robust negative reference of one channel
