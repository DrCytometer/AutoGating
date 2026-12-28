# Resolve Replicated Thresholds

Copies the gate definition with the thresholds of its replicated axes in
`gate.param$fixed.threshold.x/y`: copied from another gate's threshold
on the same channel, or calculated on a reference population's events
(multiplied by the axis's threshold factor). A sloped axis keeps its
knots in `fixed.curve.x/y`: it copies a source gate's sloped threshold
when that gate has one on the same channel against the same other
channel (otherwise its straight threshold), and calculates a sloped
threshold on a reference population against the other channel there. A
gate with a split boundary gets the events of the population above its
parent
([`events.above.parent`](https://drcytometer.github.io/AutoGating/reference/events.above.parent.md)).

## Usage

``` r
resolve.replicates(gate.def, data, result, by.name, ctx)
```

## Arguments

- gate.def:

  Effective gate definition.

- data:

  Event matrix the hierarchy is run on.

- result:

  Gating result so far.

- by.name:

  Named list of gate definitions.

- ctx:

  Calculation context (notes are added to it).

## Value

List with `gate.def` (`NULL` when a source is missing) and `reason`.

## Details

Fix replicated thresholds of a gate
