# Thresholds By Shape

Applies to each threshold that was chosen from the expected expression
and is calculated on the gate's parent, or on the population that stands
in for it (see the header of `population_shape.R`).

## Usage

``` r
thresholds.by.shape(gate.def, data, result, by.name, ctx)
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

List with `gate.def`, the definition to calculate; `text`, a named
character vector with what was found on each axis that was changed; and
`edge`, the axes whose threshold was set at the edge of negative cells
around zero.

## Details

Fit the threshold algorithms of a gate to the shape of its parent
