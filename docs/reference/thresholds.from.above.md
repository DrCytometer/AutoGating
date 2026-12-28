# Thresholds From Above

Applies to the sloped axes of a gate on two markers with
`slope.negatives = "auto"`, except those with algorithm `"kde_min"` (a
valley between two populations, not the edge of the negatives), mixtures
with three components, those copied from another gate and those already
set. See the header of `thresholds_from_above.R` for when the threshold
from above is used.

## Usage

``` r
thresholds.from.above(gate.def, data, result, by.name, ctx)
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

  Calculation context (notes are added to it).

## Value

List with `gate.def`, in which the axes concerned have their knots in
`fixed.curve.x/y`, and `axes`.

## Details

Take thresholds of mostly positive markers from the populations above
