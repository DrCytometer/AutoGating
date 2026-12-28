# Tissue Outlines

For gates with `gate.param$outline = "ellipse"` and populations that are
positive on the first channel and dim on the second: the ellipse of
these cells
([`outline.dim.population`](https://drcytometer.github.io/AutoGating/reference/outline.dim.population.md))
in every tissue where they form a population of their own. Blood has
none, as tissue macrophages do not circulate. A threshold set by hand on
the second channel, or another algorithm than the cut between separate
populations, is kept as it is.

## Usage

``` r
add.tissue.outlines(gate.def, boundary, data, tissue = NULL, reference = NULL)
```

## Arguments

- gate.def:

  Effective gate definition.

- boundary:

  Boundary entries of the gate.

- data:

  Events of the parent.

- tissue:

  Tissue of each event as in
  [`sample.tissue`](https://drcytometer.github.io/AutoGating/reference/sample.tissue.md),
  or `NULL`.

- reference:

  Boundary entries calculated before, whose outlines are kept for
  tissues without a new one.

## Value

The boundary entries; those concerned have `outlines`, a list with
`tissue` and `boundary` (polygon on the channels of the gate) for each
tissue.

## Details

Outlines of a dim population in each tissue
