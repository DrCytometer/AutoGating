# Immune State Enrichment

Tests whether the features of each immune state of a library (the
abundance of cell types and the markers on them) shift together between
groups of samples, by gene set enrichment analysis with permuted sample
labels. The method, the features and the references are described in the
file header of `enrichment.R`.

A comparison needs at least `min.samples` samples in its two groups and
`min.group.samples` in each: with fewer, permuting the labels does not
give reliable p-values.

## Usage

``` r
immune.state.enrichment(
  gating,
  sample.table,
  group.column = "group",
  group.order = NULL,
  contrast.mode = "reference",
  reference = NULL,
  pairing.column = NULL,
  pairing.mode = "auto",
  covariates = character(0),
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
  min.group.samples = enrichment.defaults$min.group.samples,
  min.relabellings = enrichment.defaults$min.relabellings,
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

- min.samples, min.group.samples:

  Fewest samples of a comparison and of each of its groups.

- min.relabellings:

  When individuals gave several samples and each is in one group, the
  fewest distinct ways to label them.

- use.stats.parent:

  Use statistics parents as denominators.

- min.parent.events:

  Smallest parent measured.

- min.marker.events:

  Smallest population whose medians are used.

- exclude.gating.markers:

  Leave out channels that define each population.

- output.dir:

  Optional directory; the tables are written there as CSV files and the
  figures as PNG files.

- progress:

  Optional function called with the fraction done and a message.

## Value

List with states (one row per state and comparison: n.library rows of
the library, n.tested features, ES, NES, P.Value, adj.P.Val (FDR), FWER,
mean.t with self.P.Value and self.adj.P.Val, camera.t with
camera.P.Value and camera.adj.P.Val, direction "gained" or "lost" in the
group compared with the baseline, leading.edge and note), members (the
features of each state), ranks (the statistics of every feature),
matching
([`match.immune.states`](https://drcytometer.github.io/AutoGating/reference/match.immune.states.md)),
blocked (comparisons not tested), settings and notes.

## Details

Immune states that differ between groups of samples

## See also

[`match.immune.states`](https://drcytometer.github.io/AutoGating/reference/match.immune.states.md),
[`enrichment.library`](https://drcytometer.github.io/AutoGating/reference/enrichment.library.md),
[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)
