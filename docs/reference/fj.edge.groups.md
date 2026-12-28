# FlowJo Edge Groups

A shape fits a pair of thresholds when its conflict there (see
[`fj.layout.costs`](https://drcytometer.github.io/AutoGating/reference/fj.layout.costs.md):
its cells cut off, and cells of its region drawn only by other shapes)
exceeds its lowest conflict by at most `fj.layout$edge.tolerance` of the
cells it covers. The pair that the most shapes fit (then the lowest
summed relative cost) makes the first gate, of the shapes fitting it
with regions of their own (the first in workspace order when two have
the same region); the others are grouped again the same way. A shape
spanning one parameter (CXCR5+, full height) fits wherever its edge on
the other parameter lies, so it joins the largest group.

## Usage

``` r
fj.edge.groups(cls)
```

## Arguments

- cls:

  Pieces drawn on the same two threshold channels.

## Value

List of groups (lists of pieces), each with attribute `"layout"` (see
`fj.layout.at`).

## Details

Sibling shapes grouped by their drawn edges
