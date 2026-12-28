# Channel Markers

Panels can use one channel for several markers of different lineages.
The marker is that of the positivity gate on the channel drawn on the
population, else on its nearest ancestor, else on the populations below
it when they agree; else the channel's antigen, when it is a single
marker and no gate on the channel names another.

## Usage

``` r
channel.markers(kinds, keys, channels, antigens = NULL)
```

## Arguments

- kinds:

  Table of
  [`population.kinds`](https://drcytometer.github.io/AutoGating/reference/population.kinds.md).

- keys, channels:

  Populations and channels, in parallel.

- antigens:

  Named list or vector, channel to antigen (antigens sharing a channel
  joined by "\_"); a channel not listed is its own antigen.

## Value

Database name of each marker, "" when it cannot be told.

## Details

Marker that a channel measures in a population
