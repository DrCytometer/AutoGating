# Usable Definition

The database definition of a cell type that a panel can gate

## Usage

``` r
usable.definition(
  type,
  db,
  stained,
  known = character(0),
  above = character(0)
)
```

## Arguments

- type:

  Cell type.

- db:

  Gating rows
  ([`gating.database`](https://drcytometer.github.io/AutoGating/reference/gating.database.md)).

- stained:

  Stained channels
  ([`stained.channels`](https://drcytometer.github.io/AutoGating/reference/stained.channels.md)).

- known:

  Signs of the populations above, named by plain marker.

- above:

  Cell types of the populations above.

## Value

The first alternative whose markers are all stained and do not
contradict `known`, or `NA`. The rest of the parent after another cell
type ("not X") counts only where X is gated from a population that is
there: one that is not optional, one of `above`, or one that only leaves
cells out and that the panel has no markers for.
