# State Coherence

Whether the features of each immune state move together from donor to
donor within a group, whether that differs between groups, and which
states rise and fall together; see the file header of
`state_coherence.R`.

## Usage

``` r
state.coherence(
  gating,
  sample.table,
  enrichment,
  group.column = "group",
  group.order = NULL,
  contrast.mode = "reference",
  reference = NULL,
  pairing.column = NULL,
  pairing.mode = "auto",
  covariates = character(0),
  variable = NULL,
  background = TRUE,
  min.reliability = coherence.defaults$min.reliability,
  min.group.samples = coherence.defaults$min.group.samples,
  relabellings = coherence.defaults$relabellings,
  bootstrap = coherence.defaults$bootstrap,
  use.stats.parent = TRUE,
  min.parent.events = 0L,
  min.marker.events = ds.defaults$min.marker.events,
  exclude.gating.markers = TRUE,
  seed = 42L,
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

- enrichment:

  Result of
  [`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md),
  whose samples, groups, library matching and settings are used.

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

- variable:

  Optional numeric column taken out of the features within each group,
  e.g. age.

- background:

  Adjust positivity features for the marker's background.

- min.reliability:

  Smallest reliability of a feature in both groups.

- min.group.samples:

  Fewest samples of a group.

- relabellings:

  Relabellings of the comparisons; raised when needed for an edge of the
  network to reach an FDR of 0.05.

- bootstrap:

  Resamplings of the donors for the intervals.

- use.stats.parent:

  Use statistics parents as denominators.

- min.parent.events:

  Smallest parent measured.

- min.marker.events:

  Smallest population whose medians are used.

- exclude.gating.markers:

  Leave out channels that define each population.

- seed:

  Seed of the permutations.

- output.dir:

  Optional directory; the tables are written there as CSV files and the
  figures as PNG files.

- progress:

  Optional function called with the fraction done and a message.

## Value

List with coherence (one row per comparison and state), edges (one per
comparison and pair of states), members (features of each state, whether
they were used and why not), residuals (samples x features), groups,
comparisons, blocked, settings and notes.

## Details

Coherence of immune states and their network

## See also

[`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md)
