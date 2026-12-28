# Lymphocyte Gate Boundary

All events below
[`lymphocyte.limit`](https://drcytometer.github.io/AutoGating/reference/lymphocyte.limit.md)
on side scatter. The limit is set on the lymphocytes that carry a
landmark marker and none of other lineages
([`landmark.cells`](https://drcytometer.github.io/AutoGating/reference/landmark.cells.md),
with the channels in `gate.param$landmarks`), or on all events of the
gate where these are not measured or too few.

## Usage

``` r
calc.lymphocytes(data, gate.def, ctx, pops)
```

## Arguments

- data:

  Matrix of the parent population's events (transformed), columns named
  by channel.

- gate.def:

  Gate definition (effective definition for replicate gates, see
  [`effective.gate.def`](https://drcytometer.github.io/AutoGating/reference/effective.gate.def.md)).

- ctx:

  Calculation context
  ([`gate.context`](https://drcytometer.github.io/AutoGating/reference/gate.context.md)).

- pops:

  Populations
  ([`free.populations`](https://drcytometer.github.io/AutoGating/reference/free.populations.md)).

## Value

Named list of boundary entries
([`free.entries`](https://drcytometer.github.io/AutoGating/reference/free.entries.md)).

## Details

Lymphocyte gate boundary
