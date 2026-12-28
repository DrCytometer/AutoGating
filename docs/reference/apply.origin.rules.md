# Apply Origin Rules

Set the thresholds of genotype and injected antibody markers

## Usage

``` r
apply.origin.rules(gate.def, origin, reason = character(0))
```

## Arguments

- gate.def:

  Gate definition.

- origin:

  Channels from
  [`origin.channels`](https://drcytometer.github.io/AutoGating/reference/origin.channels.md).

- reason:

  Named character vector axis -\> reason for its algorithm.

## Value

List: `gate.def`, with the settings of `ag.origin.markers` on the axes
that have one of the markers, and `reason`.
