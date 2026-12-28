# Population Masks

Threshold gates are open-ended (`x >= t` is the positive side; a sloped
threshold `t` is taken at each event's value on the other channel);
polygons and ranges contain the events inside them, with events beyond
the display limits tested on the axis edge; a free-gate population with
region "outside" holds the other events (all of them when the polygon is
empty).

## Usage

``` r
population.masks(gate.def, boundary, data, axis.limits = NULL, tissue = NULL)
```

## Arguments

- gate.def:

  Effective gate definition.

- boundary:

  Named list of boundary entries.

- data:

  Event matrix (columns named by channel).

- axis.limits:

  Named list of display limits, or `NULL`.

- tissue:

  Tissues of the events, one value for all or one per event
  ([`sample.tissue`](https://drcytometer.github.io/AutoGating/reference/sample.tissue.md)).
  Where a population has an outline for a tissue
  ([`add.tissue.outlines`](https://drcytometer.github.io/AutoGating/reference/add.tissue.outlines.md)),
  it replaces the thresholds for the events of that tissue; so does the
  one outline for all tissues that a bright population can have
  ([`add.bright.outline`](https://drcytometer.github.io/AutoGating/reference/add.bright.outline.md)).

## Value

Named list population -\> logical vector over the rows of `data`; empty
when a channel is missing or the boundary is empty.

## Details

Population masks of one gate
