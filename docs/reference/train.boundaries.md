# Train Boundaries

Calculates every gate on pooled training events (see
[`run.gating`](https://drcytometer.github.io/AutoGating/reference/run.gating.md));
gates in `done` are applied as they are.

## Usage

``` r
train.boundaries(
  gate.defs,
  data,
  axis.limits = NULL,
  done = NULL,
  transforms = NULL,
  borrow.below = 0L,
  tissue = NULL,
  tail.fraction = NULL
)
```

## Arguments

- gate.defs:

  List of gate definitions.

- data:

  Event matrix (transformed), columns named by channel.

- axis.limits:

  Named list channel -\> `c(lo, hi)` display limits: polygons and ranges
  test off-scale events on these edges, and threshold rectangles are
  drawn to them. `NULL` gives the display scale, 0 to 1, for every
  channel in `transforms`.

- done:

  Named list gate -\> boundary entries already trained.

- transforms:

  Named list of transform parameters (for threshold factors and the
  default display limits).

- borrow.below:

  Tail thresholds of a calculated gate whose parent has fewer events
  than this are calculated on a larger population above it
  ([`borrow.thresholds`](https://drcytometer.github.io/AutoGating/reference/borrow.thresholds.md));
  without one the gate is flagged "few events". Above 0, a robust_tail
  threshold is also calculated on a population above when most of the
  parent's cells are positive. 0 (default) always uses the parent.

- tissue:

  Tissues of the events, one value for all or one per event
  ([`sample.tissue`](https://drcytometer.github.io/AutoGating/reference/sample.tissue.md)).
  A population of one tissue, such as microglia, holds no events of
  samples from other tissues, and is left out where all are; the
  thresholds of its gate are calculated on the samples of its tissue.
  `NULL` or "" when not known.

- tail.fraction:

  Tail fraction of the thresholds whose gate has none of its own
  ([`set.tail.fraction`](https://drcytometer.github.io/AutoGating/reference/set.tail.fraction.md)).
  `NULL` is the default, 0.0001.

## Value

Gating result; status source "trained" for every calculated gate.

## Details

Train gate boundaries on pooled events
