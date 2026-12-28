# Find Split Rule

Split boundary that a gate on two markers gets

## Usage

``` r
find.split.rule(gate.def, type = NA_character_, channel.map = list())
```

## Arguments

- gate.def:

  Threshold gate definition.

- type:

  Cell type of the gate's parent, or of the nearest population above it
  that is recognised.

- channel.map:

  Named list channel -\> marker; channels missing from it are read as
  marker names.

## Value

`NULL`, or the entry of `ag.split.markers` that the gate is drawn on,
with `axis`: the axis of its sloped marker. A 1dsep gate counts when
that marker is the one it separates.
