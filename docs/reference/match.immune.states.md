# Match Immune States

Shows, before anything is tested, which cell type each population is
taken for and which features of the gated results the rows of the
library use.

## Usage

``` r
match.immune.states(
  gating,
  library = enrichment.library(),
  samples = unique(gating$population.table$sample),
  anchor = NULL,
  cell.types = NULL,
  feature.types = enrichment.feature.types,
  marker.readout = "positivity",
  min.set.size = enrichment.defaults$min.set.size,
  use.stats.parent = TRUE,
  min.parent.events = 0L,
  min.marker.events = ds.defaults$min.marker.events,
  exclude.gating.markers = TRUE
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- library:

  Library
  ([`enrichment.library`](https://drcytometer.github.io/AutoGating/reference/enrichment.library.md)).

- samples:

  Samples to include.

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

- min.set.size:

  Fewest features of a state that is tested.

- use.stats.parent:

  Use statistics parents as denominators.

- min.parent.events:

  Smallest parent measured.

- min.marker.events:

  Smallest population whose medians are used.

- exclude.gating.markers:

  Leave out channels that define each population.

## Value

List with values (samples x features), features, cell.types, matches
(one row per row of the library), sets, anchor and notes.

## Details

Match the immune states to a gating model

## See also

[`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md)
