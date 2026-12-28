# Remap Boundaries

Moves thresholds, the knots of sloped thresholds (on both channels),
ranges and polygon vertices from the transforms they were calculated in
to other transforms (raw units in between). Thresholds convert exactly.
With `points.per.edge` above 1, the edges of polygon gates and shapes as
drawn longer than `ag.defaults$densify.spacing` are cut into pieces (at
most `points.per.edge`) before conversion, and the converted outline is
simplified to within `ag.defaults$simplify.tolerance`, so repeated
conversions keep the vertices the shape needs rather than multiplying
them. Channels whose transforms match, or that lack parameters on either
side, are left unchanged.

## Usage

``` r
remap.boundaries(
  gate.defs,
  boundaries,
  src.params,
  dst.params,
  points.per.edge = 64L
)
```

## Arguments

- gate.defs:

  List of gate definitions.

- boundaries:

  Named list gate -\> population -\> boundary entry.

- src.params, dst.params:

  Named lists channel -\> transform parameters.

- points.per.edge:

  Densification of polygon edges.

## Value

List with `boundaries` and `report` (named character vector channel -\>
"same", "remapped" or "unknown").

## Details

Convert gate boundaries between channel transforms
