# 2dsep Gate Boundary

Each threshold is calculated on all events. With `gate.param$within.x`
or `within.y` set to "+" or "-", that one is calculated on the events on
that side of the other threshold only (CCR7 on the CD45RA- cells); with
both set, only `within.x` counts.

## Usage

``` r
calc.2dsep(data, gate.def, ctx)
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

Named list of boundary entries.

## Details

Two-threshold gate
