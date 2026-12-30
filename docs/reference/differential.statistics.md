# Differential Statistics

Tests the population frequencies (log2 odds within the parent),
optionally the counts relative to an anchor population, and the marker
medians of every population between groups of samples, as Honeychrome
Automated Gating does; the method is described in the file header of
`differential_statistics.R`.

## Usage

``` r
differential.statistics(
  gating,
  sample.table,
  group.column = "group",
  group.order = NULL,
  contrast.mode = "reference",
  reference = NULL,
  pairing.column = NULL,
  pairing.mode = "auto",
  covariates = character(0),
  pval.threshold = ds.defaults$pval.threshold,
  fc.threshold = ds.defaults$fc.threshold,
  marker.threshold = ds.defaults$marker.threshold,
  use.treat = TRUE,
  fdr.scope = "global",
  use.stats.parent = TRUE,
  min.parent.events = ds.defaults$min.parent.events,
  run.counts = FALSE,
  counts.anchor = NULL,
  counts.method = "moderated",
  run.variance = FALSE,
  run.markers = TRUE,
  markers.population.first = TRUE,
  exclude.gating.markers = TRUE,
  min.marker.events = ds.defaults$min.marker.events,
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

- group.column:

  Column holding each sample's group; samples with an empty group are
  left out.

- group.order:

  Group order (the first qualifying group is the baseline); groups not
  listed follow in sorted order.

- contrast.mode:

  "reference" (every group against `reference`, one fit) or "pairwise"
  (every pair, each on its own samples).

- reference:

  Baseline group of "reference" mode.

- pairing.column:

  Optional column naming each sample's individual.

- pairing.mode:

  "auto", "fixed" or "random" (see the file header).

- covariates:

  Covariate columns adjusted for.

- pval.threshold:

  FDR level.

- fc.threshold:

  Threshold on \|log2 odds ratio\| for frequencies.

- marker.threshold:

  Threshold on \|difference\| of marker medians.

- use.treat:

  TREAT p-values (else the thresholds filter estimates).

- fdr.scope:

  "global" or "per.comparison".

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

- counts.method:

  "moderated" or "ql" (see the file header; "ql" needs edgeR).

- run.variance:

  Also run an analysis of variance (ANOVA): an F test of each variable,
  and how much of the variation goes with it
  ([`variance.table`](https://drcytometer.github.io/AutoGating/reference/variance.table.md)).

- run.markers:

  Test marker medians.

- markers.population.first:

  Stage-wise FDR with populations as families.

- exclude.gating.markers:

  Leave out channels that define each population.

- min.marker.events:

  Smallest population whose medians are used.

- output.dir:

  Optional directory; the result tables are written there as CSV files.

- figures:

  Also write the figures of the results to `output.dir`
  ([`write.differential.figures`](https://drcytometer.github.io/AutoGating/reference/write.differential.figures.md)).

## Value

List with frequencies (results), frequency.values (% of the denominator,
samples x populations), counts, count.values (events) and counts.anchor
when the counts are tested, markers, marker.values, variance (a list
with frequencies and markers) when asked for, comparisons, samples,
groups (sample -\> group), group.levels, pairing.mode and notes.

## Details

Compare gated populations between groups of samples

## See also

[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
