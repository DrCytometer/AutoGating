# Events Above the Parent

A split boundary
([`fit.split.threshold`](https://drcytometer.github.io/AutoGating/reference/fit.split.threshold.md))
runs down to the edge of the negative cells one level up, where they are
more numerous.

## Usage

``` r
events.above.parent(gate.def, data, result, by.name)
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

## Value

The gate definition; with `slope.negatives = "split"` and a population
above the parent, its events on each sloped channel and the other one
are in `gate.param$slope.above.x` / `.y`.

## Details

Events of the population above a gate's parent
