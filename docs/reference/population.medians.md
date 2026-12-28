# Population Medians

Median of each channel in each population

## Usage

``` r
population.medians(gate.defs, result, data, channels, min.events = 1L)
```

## Arguments

- gate.defs:

  List of gate definitions.

- result:

  Gating result.

- data:

  Event matrix the result was computed on.

- channels:

  Channels to summarise.

- min.events:

  Populations with fewer events are left out.

## Value

`data.frame` with key, channel and median.
