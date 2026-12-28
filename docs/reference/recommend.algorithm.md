# Recommend Algorithm

Chooses, for each threshold of a gate, the algorithm and the population
it is calculated on from the expected expression of the marker
([`marker.expression`](https://drcytometer.github.io/AutoGating/reference/marker.expression.md);
the rules are in the header of `marker_expression.R`). Cell types come
from the population names
([`population.cell.types`](https://drcytometer.github.io/AutoGating/reference/population.cell.types.md)).
A marker without an entry gets `"blend"`; a manual threshold is kept.

## Usage

``` r
recommend.algorithm(
  gate.def,
  gate.defs,
  channel.map,
  cell.types = NULL,
  table = marker.expression(species = species),
  species = "human"
)
```

## Arguments

- gate.def:

  Gate definition, with its populations named.

- gate.defs:

  List of the model's gate definitions.

- channel.map:

  Named list or vector, channel to antigen.

- cell.types:

  See
  [`population.cell.types`](https://drcytometer.github.io/AutoGating/reference/population.cell.types.md).

- table:

  Expression table.

- species:

  Species of the cell types, "human" or "mouse"; a model made by
  [`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
  has it in `metadata$species`.

## Value

List with `gate.def`, the definition with the algorithms set, and
`reason`, a named character vector with the reason for each axis (empty
for gates without thresholds).

## Details

Choose the threshold algorithms of a gate

## Examples

``` r
if (FALSE) { # \dontrun{
chosen <- recommend.algorithm( model$gate.definitions[[ 1 ]],
                               model$gate.definitions, model$channel.map )
chosen$reason
} # }
```
