# Compare Batch Gates

Lists the thresholds of every threshold gate in each batch, those that
moved most first. A threshold far from the others is either a real shift
of the staining or a mistake in that batch: look at the training figures
of both. Polygon gates have no threshold and are not listed.

## Usage

``` r
compare.batch.gates(models)
```

## Arguments

- models:

  List of gating models named by batch
  ([`define.gates.by.batch`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md)).

## Value

`data.frame` with one row per threshold: gate, axis, channel, one column
per batch with its threshold on the display scale (the mean height of a
sloped one), and range, the largest minus the smallest.

## Details

Thresholds of each batch side by side
