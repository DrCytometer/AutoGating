# Convert Imported Gates

Gates the events with the hierarchy as imported (shapes as drawn), then
turns each imported gate into the trainable gate the events support
(rules in the file header of `flowjo_review.R`). The shapes as drawn
stay in `template`. Run it on the events the model will be trained on
(e.g. the gate-calculation samples).

## Usage

``` r
convert.imported.gates(
  gate.defs,
  data,
  transforms = list(),
  panel = NULL,
  gates = NULL,
  species = "human",
  tail.fraction = NULL
)
```

## Arguments

- gate.defs:

  Gate definitions (e.g. from
  [`import.flowjo.workspace`](https://drcytometer.github.io/AutoGating/reference/import.flowjo.workspace.md)).

- data:

  Event matrix (display units), columns named by channel.

- transforms:

  Named list channel -\> transform parameters of `data`.

- panel:

  Optional panel, for the viability lookup of the anchor population.

- gates:

  Names of the gates to convert; default every imported gate.

- species:

  Species of the cell types, "human" or "mouse", for the expected marker
  expression
  ([`marker.expression`](https://drcytometer.github.io/AutoGating/reference/marker.expression.md)).

- tail.fraction:

  Tail fraction of the model the gates are for
  ([`set.tail.fraction`](https://drcytometer.github.io/AutoGating/reference/set.tail.fraction.md));
  `NULL` is the default.

## Value

List with gate.definitions (converted), proposals (one row per converted
gate: type before and after, algorithm per axis, reason, share below
zero, share drawn positive, best agreement and, per axis, the agreement
with tail and with the best mixture (NA when less than 2\\ axis), and
repeats, the gate above it whose thresholds it repeats) and overlaps
(see `fj.overlapping.populations`, on the hierarchy as imported).

## Details

Convert imported gates into trainable gates
