# Population Table

One row per population: key ("gate/pop"), gate, population, label,
n.events, parent.key, n.parent, fraction.of.parent (NaN for an empty
parent) and, when the gate's `stats.parent` names a reference for the
population ("root", "gate/pop" or a gate name), stats.parent,
n.stats.parent and fraction.of.stats.parent (NaN with
stats.parent.missing when the reference is not in this sample).

## Usage

``` r
population.table(gate.defs, result, n.total)
```

## Arguments

- gate.defs:

  List of gate definitions.

- result:

  Gating result.

- n.total:

  Number of events in the data (for "root").

## Value

`data.frame`.

## Details

Population counts and fractions
