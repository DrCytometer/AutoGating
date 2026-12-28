# Write Differential Figures

Volcano plots, effect maps and group plots of the frequency and marker
tests (see the file header of `differential_figures.R`), as PNG files
written with ragg: `frequency_volcano.png`, `frequency_effects.png`,
`frequency_groups.png` and the same for `count_` and `marker_`. Effect
maps and group plots are written only when something is significant.

## Usage

``` r
write.differential.figures(stats, dir, resolution = 150)
```

## Arguments

- stats:

  Result of
  [`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md).

- dir:

  Output directory (created when missing).

- resolution:

  Dots per inch.

## Value

Character vector of the files written, invisibly.

## Details

Write the figures of differential statistics
