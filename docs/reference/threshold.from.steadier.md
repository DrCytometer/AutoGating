# Threshold from a Steadier Population

A threshold calculated on a cell type that varies much between donors
moves with the donors at hand. For the parents named in
`ag.expression$steadier`, a gate with one marker whose threshold would
be calculated on the parent takes the one of a larger population.

## Usage

``` r
threshold.from.steadier(chosen, gate.defs, channel.map, types, table)
```

## Arguments

- chosen:

  List with `gate.def` and `reason`, the choice for the gate itself
  ([`recommend.for.types`](https://drcytometer.github.io/AutoGating/reference/recommend.for.types.md)).

- gate.defs:

  List of gate definitions of the hierarchy, with their algorithms
  chosen.

- channel.map:

  Named list channel -\> marker name.

- types:

  Named character vector, population key to cell type.

- table:

  Expression table.

## Value

`chosen`, with the threshold copied from the gate for the same marker on
the steadier population, or calculated on that population when there is
no such gate.

## Details

Take the threshold of a gate from a steadier population
