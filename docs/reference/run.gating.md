# Run Gating

Without `reference` every gate is calculated from the data (training).
With `reference`, each gate uses its mode from `modes` (default
`default.mode`): "fixed" applies the reference boundary; "recalculate"
calculates a new one, falls back to the reference when that fails, and
flags a shift larger than `drift.limit`. Each gate is applied to its
parent population only, in hierarchy order.

In gates on two markers, the threshold of a marker that most cells of
the parent carry is taken from the populations above where that lies in
a thinner part of the parent
([`thresholds.from.above`](https://drcytometer.github.io/AutoGating/reference/thresholds.from.above.md)).

## Usage

``` r
run.gating(
  gate.defs,
  data,
  reference = NULL,
  modes = list(),
  default.mode = "fixed",
  drift.limit = ag.defaults$drift.limit,
  drift.action = "flag",
  axis.limits = NULL,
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

- reference:

  Named list gate -\> boundary entries, or `NULL`.

- modes:

  Named list gate -\> "fixed" or "recalculate".

- default.mode:

  Mode of gates not in `modes`.

- drift.limit:

  Largest drift not flagged.

- drift.action:

  "flag", or "reference" to use the reference boundary for flagged
  gates.

- axis.limits:

  Named list channel -\> `c(lo, hi)` display limits: polygons and ranges
  test off-scale events on these edges, and threshold rectangles are
  drawn to them. `NULL` gives the display scale, 0 to 1, for every
  channel in `transforms`.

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

Gating result (see the file header of `gate_application.R`).

## Details

Run a gate hierarchy on one event matrix
