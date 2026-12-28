# Upstream Reference

When more than `fj.review$mostly.positive` of a gate's parent lies on
the positive side of the drawn edge, the parent has too few negative
cells to place the threshold. Populations above it have more, and the
threshold is a mixture's there.

## Usage

``` r
fj.upstream.reference(
  gate.def,
  axis,
  gate.defs,
  data,
  result,
  anchor,
  ctx,
  shared = list()
)
```

## Arguments

- gate.def:

  Imported threshold gate.

- axis:

  "x" or "y".

- gate.defs, data, result, anchor, ctx:

  As in `fj.conversion.evidence`.

- shared:

  List of references chosen so far (channel, edge, population), used
  first for a gate drawn at the same place below the same population.

## Value

`NULL`, or a list, nearest population first, named as the candidates of
`fj.fit.candidates`, of lists with channel, edge, population, share and
share.above (positive fraction of the parent and of that population),
threshold, curve and straight (the threshold without a slope).

## Details

Population above a gate to find a threshold on
