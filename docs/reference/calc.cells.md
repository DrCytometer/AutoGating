# Cells Gate Boundary

A rectangle whose lower side on the forward-scatter axis (`debris.axis`,
"x" or "y") is the debris cut
([`debris.cut`](https://drcytometer.github.io/AutoGating/reference/debris.cut.md),
multiplied by the threshold factor); on the events above the cut, the
other sides are where each axis's density falls to `edge.density` (per
axis `edge.density.x` / `edge.density.y`, default 0.002) of its peak.
`cell.side = "debris"` keeps the events below the cut instead. A
saturated pile at the top of either axis is cut off.

## Usage

``` r
calc.cells(data, gate.def, ctx, pops)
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

Cell gate on two scatter channels
