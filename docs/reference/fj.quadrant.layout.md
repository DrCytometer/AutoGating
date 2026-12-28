# FlowJo Quadrant Layout

The pair of thresholds at which the shapes' regions (see
[`fj.layout.costs`](https://drcytometer.github.io/AutoGating/reference/fj.layout.costs.md))
reproduce them best: every shape has a region, no two the same, and the
summed cost is lowest. Populations may overlap (a single-marker shape
spanning the other parameter keeps its double positives). Both
parameters are kept: whether a threshold that separates no two shapes
leaves out events (lymphocytes below granulocytes drawn on side scatter,
say) is decided on the review events when the gate is converted
([`fj.separating.axis.dropped`](https://drcytometer.github.io/AutoGating/reference/fj.separating.axis.dropped.md)).

## Usage

``` r
fj.quadrant.layout(grp)
```

## Arguments

- grp:

  List of pieces drawn on two threshold channels (fluorescence, or
  fluorescence and scatter).

## Value

Layout (see `fj.layout.at`), or `NULL` when no pair gives every shape a
region of its own.

## Details

Quadrant layout reproducing sibling shapes
