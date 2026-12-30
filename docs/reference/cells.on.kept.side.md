# Cells On Kept Side

A gate such as CD127+HLA-DR- keeps cells on one side of HLA-DR only, and
its CD127 threshold matters for those cells alone. The sides are told
apart with the blend threshold of the other marker.

## Usage

``` r
cells.on.kept.side(
  gate.def,
  axis,
  data,
  events,
  tail.fraction = ag.defaults$tail.fraction
)
```

## Arguments

- gate.def:

  Gate definition.

- axis:

  "x" or "y", the axis whose threshold is considered.

- data:

  Event matrix the hierarchy is run on.

- events:

  Rows of the gate's parent.

- tail.fraction:

  Tail fraction of the blend threshold.

## Value

The rows on the kept side; all of `events` for a gate with one axis, or
with populations on both sides.

## Details

Cells on the side of the other axis that a gate keeps
