# Trend Enrichment

Tests which immune states of a library are gained or lost, or change in
any direction, with a numeric variable; the method is described in the
file header of `enrichment_trend.R`.

## Usage

``` r
trend.enrichment(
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
  patterns = NULL,
  species = "human",
  library = enrichment.library(species),
  anchor = NULL,
  cell.types = NULL,
  feature.types = enrichment.feature.types,
  marker.readout = "positivity",
  statistic = "signed.log10p",
  permutations = enrichment.defaults$permutations,
  seed = 42L,
  min.set.size = enrichment.defaults$min.set.size,
  min.samples = enrichment.defaults$min.samples,
  use.stats.parent = TRUE,
  min.parent.events = 0L,
  min.marker.events = ds.defaults$min.marker.events,
  exclude.gating.markers = TRUE,
  output.dir = NULL,
  progress = NULL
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

- patterns:

  Shape pattern of each population (named by key), e.g. from the
  frequencies of
  [`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md),
  to look for immune states over-represented in a pattern.

- species:

  Species of the samples, "human" or "mouse", which chooses the rows of
  the library.

- library:

  Library
  ([`enrichment.library`](https://drcytometer.github.io/AutoGating/reference/enrichment.library.md)).

- anchor:

  Key of the population that abundances are a share of ("root": all
  events); by default the model's anchor
  ([`anchor.population`](https://drcytometer.github.io/AutoGating/reference/anchor.population.md)).

- cell.types:

  Named character vector, population key to cell type
  ([`enrichment.cell.types`](https://drcytometer.github.io/AutoGating/reference/enrichment.cell.types.md);
  "" for none), for populations whose name is not recognised or is
  misread.

- feature.types:

  Features ranked: "positivity" (the share of a population positive for
  a marker), "subset" (a population's share of its parent), "abundance"
  (its share of the anchor) and "marker" (medians).

- marker.readout:

  How a marker of the library is read: "positivity" (the share positive
  where there is a gate for it, else the median) or "median" (the other
  way round).

- statistic:

  What the features are ranked by: "signed.log10p" (the sign of the
  difference times -log10 of its p-value) or "moderated.t".

- permutations:

  Number of permutations.

- seed:

  Seed of the permutations.

- min.set.size:

  Fewest features of a state that is tested.

- min.samples:

  Fewest samples with a value of the variable.

- use.stats.parent:

  Use statistics parents as denominators.

- min.parent.events:

  Smallest parent measured.

- min.marker.events:

  Smallest population whose medians are used.

- exclude.gating.markers:

  Leave out channels that define each population.

- output.dir:

  Optional directory; the result tables are written there as CSV files.

- progress:

  Optional function called with the fraction done and a message.

## Value

As
[`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md),
with the variable as the only comparison, any.P.Value and any.adj.P.Val
for a change in any direction, and pattern.states.

## Details

Immune states that change with a numeric variable

## See also

[`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md),
[`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md)
