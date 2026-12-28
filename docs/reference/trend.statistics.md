# Trend Statistics

Tests whether population frequencies (log2 odds within the parent),
counts relative to an anchor population and marker medians change with a
numeric variable such as age or time after vaccination; the method is
described in the file header of `trend_statistics.R`.

## Usage

``` r
trend.statistics(
  gating,
  sample.table,
  variable,
  unit = "",
  group.column = NULL,
  groups = NULL,
  interaction = FALSE,
  reference = NULL,
  pairing.column = NULL,
  covariates = character(0),
  scale = "linear",
  shape = NULL,
  df = trend.defaults$df,
  pval.threshold = ds.defaults$pval.threshold,
  min.r2 = trend.defaults$min.r2,
  call = "either",
  run.frequencies = TRUE,
  use.stats.parent = TRUE,
  min.parent.events = ds.defaults$min.parent.events,
  run.counts = FALSE,
  counts.anchor = NULL,
  run.markers = TRUE,
  exclude.gating.markers = TRUE,
  min.marker.events = ds.defaults$min.marker.events,
  patterns = 0L,
  output.dir = NULL,
  figures = TRUE
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- sample.table:

  `data.frame`, or path to a CSV, with a `sample` column and the group,
  pairing and covariate columns.

- variable:

  Numeric column of the sample table.

- unit:

  Unit of the variable, for texts and figures (e.g. "weeks").

- group.column:

  Column holding each sample's group, adjusted for; `NULL` for no
  groups.

- groups:

  Groups included (default all).

- interaction:

  Test whether the trend differs between the two groups instead of the
  trend common to them.

- reference:

  Reference group of the interaction.

- pairing.column:

  Optional column naming each sample's individual.

- covariates:

  Covariate columns adjusted for.

- scale:

  "linear", or "log2" for time courses sampled on a doubling schedule.

- shape:

  "curve", "line" or "points" (each distinct value is a level); `NULL`
  chooses "points" for a designed time course and "curve" otherwise.

- df:

  Degrees of freedom of the curve.

- pval.threshold:

  FDR level.

- min.r2, call:

  See
  [`trend.calls`](https://drcytometer.github.io/AutoGating/reference/trend.calls.md).

- run.frequencies:

  Test the frequencies.

- use.stats.parent:

  Use statistics parents as denominators.

- min.parent.events:

  Smallest parent measured.

- run.counts:

  Test the events relative to an anchor population.

- counts.anchor:

  Key of the anchor population of the counts, "root" for all events or
  "parent" for each population's parent; by default the model's anchor
  ([`anchor.population`](https://drcytometer.github.io/AutoGating/reference/anchor.population.md)).

- run.markers:

  Test marker medians.

- exclude.gating.markers:

  Leave out channels that define each population.

- min.marker.events:

  Smallest population whose medians are used.

- patterns:

  Number of shape patterns the called features are grouped into; 0
  chooses it.

- output.dir:

  Optional directory; the result tables are written there as CSV files.

- figures:

  Also write the figures to `output.dir`
  ([`write.trend.figures`](https://drcytometer.github.io/AutoGating/reference/write.trend.figures.md)).

## Value

List with frequencies, counts and markers (each `NULL` or a list with
table, grid, curves, curve.se, group.curves, group.curve.se and
settings), frequency.values (% of the denominator), frequency.data (log2
odds), count.values, count.data, marker.values, samples, groups and time
(named by sample), pairing, related (other columns the variable
follows), settings and notes.

## Details

Trends of gated populations with a numeric variable

## See also

[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)
