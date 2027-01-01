# Population Figure

For each group, the events of the parent population pooled over the
group's samples (an equal share of each, at most `max.events` in all)
with the stored boundary of the gate and the share of the pooled events
in each population; then a dot and violin plot of the value of each
sample. The events come from the display events kept by
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md);
without them only the dot and violin plot is made. Boundaries
recalculated on a sample are not shown: the figure has the boundary
stored in the model. In a run with gates for each batch, the biplots
show the events and the gate of one batch, named in the subtitle; the
dot and violin plot has the samples of all batches.

## Usage

``` r
population.figure(
  gating,
  key,
  groups,
  group.levels = unique(groups),
  stats = NULL,
  comparison = NULL,
  measure = "percent",
  channel = NULL,
  dir = NULL,
  max.events = 100000L
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- key:

  Population key (`"gate/population"`, the `key` column of the
  population table).

- groups:

  Group of each sample (named by sample).

- group.levels:

  Groups shown, in order.

- stats:

  Result of
  [`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md),
  for the p-value and false discovery rate; or of
  [`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md),
  to show the values against its variable with the fitted curve in place
  of the dot and violin plot; or `NULL`.

- comparison:

  Comparison whose result is shown (default all).

- measure:

  "percent" of the parent population or "events".

- channel:

  Channel whose median in the population is shown instead of `measure`;
  its values are taken from `stats`.

- dir:

  Statistics directory of the run (default: where the run wrote it).

- max.events:

  Most events drawn per group.

## Value

An `ag.population.figure` object, drawn by its `print` method: a list
with biplots (`ag.gate.figure` objects named by group), values (a
ggplot2 object) and title.

## Details

Compare one population between groups

## See also

[`write.population.figure`](https://drcytometer.github.io/AutoGating/reference/write.population.figure.md)
