# Overlapping Populations

Pairs of populations that gates are drawn on and that hold largely the
same events (intersection over union at least `limit`) although neither
lies below the other, as Honeychrome reports them. A population sharing
at least 90\\ represented by that one. Populations of one gate, and
populations with fewer than `min.events` events, are not compared.

## Usage

``` r
fj.overlapping.populations(
  gate.defs,
  result,
  n,
  limit = fj.review$overlap.limit,
  min.events = fj.review$overlap.min.events
)
```

## Arguments

- gate.defs:

  Gate definitions.

- result:

  Gating result.

- n:

  Number of events gated.

- limit:

  Smallest share reported.

- min.events:

  Smallest population compared.

## Value

`data.frame` with population.a, population.b and share.

## Details

Populations defined twice in a hierarchy
