# Write Trend Figures

For each kind of feature tested: the volcano plot, and when something is
called the trajectories, the shape patterns and the trend plots of the
strongest features (`trend_frequencies_volcano.png` and so on).

## Usage

``` r
write.trend.figures(trend, dir, resolution = 150, n.plots = 12L)
```

## Arguments

- trend:

  Result of
  [`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md).

- dir:

  Output directory (created when missing).

- resolution:

  Dots per inch.

- n.plots:

  Most trend plots per kind.

## Value

Character vector of the files written, invisibly.

## Details

Write the figures of trend statistics
