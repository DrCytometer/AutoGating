# Checked on Parent

Gives up a borrowed threshold that lies beyond the positive cells of the
parent, and places the threshold of a small bright group (see the header
of `population_shape.R`).

## Usage

``` r
checked.on.parent(gate.def, data, result, by.name, ctx)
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

  Calculation context.

## Value

List with `gate.def`, the definition to calculate, and `text`, a named
character vector with what was changed on each axis.

## Details

Compare thresholds from elsewhere with the cells they divide
