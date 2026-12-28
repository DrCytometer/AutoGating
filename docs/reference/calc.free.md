# Free Gate Boundary

Polygon gate (cells, all, ellipse)

## Usage

``` r
calc.free(data, gate.def, ctx)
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

## Value

Named list of boundary entries
([`free.entries`](https://drcytometer.github.io/AutoGating/reference/free.entries.md)).
