# Conversion Evidence

Evidence on converting one imported gate

## Usage

``` r
fj.conversion.evidence(
  gate.def,
  gate.defs,
  data,
  result,
  zeros,
  anchor,
  ctx,
  seed = 42L,
  shared = list(),
  types = character(0),
  table = NULL,
  db = NULL
)
```

## Arguments

- gate.def:

  Imported gate definition.

- gate.defs:

  All gate definitions.

- data:

  Event matrix the hierarchy was gated on.

- result:

  Gating result of the hierarchy as imported.

- zeros:

  Named numeric channel -\> raw zero in display units.

- anchor:

  Anchor population key, or `NULL`.

- ctx:

  Calculation context.

- seed:

  Seed of the parent subsample.

- shared:

  References already chosen for other gates (`fj.upstream.reference`).

- types:

  Cell types of the populations
  ([`population.cell.types`](https://drcytometer.github.io/AutoGating/reference/population.cell.types.md)).

- table:

  Expression table
  ([`marker.expression`](https://drcytometer.github.io/AutoGating/reference/marker.expression.md)).

- db:

  Gating rows of the cell type database.

## Value

Empty list when the gate has no drawn shape or too few parent events;
else a list with definition (the gate, as 1dsep when an axis separates
nothing, or a single scatter shape as a threshold gate), drop.axis,
scatter.threshold, repeats (`fj.repeated.ancestor`), n, positive,
below.zero, bimodal, fit, reference, reference.positive and, for a
scatter shape kept as a cell gate, cell.side.
