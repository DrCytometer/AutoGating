# Landmark Cells Gate Boundary

The convex hull of the density outlines
([`outline.densest.part`](https://drcytometer.github.io/AutoGating/reference/outline.densest.part.md))
of all landmark populations
([`landmark.cells`](https://drcytometer.github.io/AutoGating/reference/landmark.cells.md))
on forward against side scatter. T cells are the smallest cells wanted,
so landmark cells smaller than nearly all T cells are left out; the T
cells themselves lose the small dying ones that
[`landmark.debris.cut`](https://drcytometer.github.io/AutoGating/reference/landmark.debris.cut.md)
finds. Each landmark counts the same whatever its size, so a sample with
few monocytes keeps them. The gate is a
[`calc.cells`](https://drcytometer.github.io/AutoGating/reference/calc.cells.md)
rectangle without enough T cells or myeloid cells, and where more than
`ag.landmark$unmarked` of the viable cells lie outside it and high on
side scatter (granulocytes of whole blood).

With `gate.param$sample` "whole blood" the gate is drawn for
granulocytes too. Neutrophils can be smaller than T cells on forward
scatter, so CD16+ cells are kept whatever their size, and where many
viable cells high on side scatter carry no landmark marker, those of at
least the size of T cells are a landmark of their own instead of a
reason for the rectangle.

## Usage

``` r
calc.landmark.cells(data, gate.def, ctx, pops)
```

## Arguments

- data:

  Matrix of the parent population's events (transformed), columns named
  by channel.

- gate.def:

  Gate definition (effective definition for replicate gates, see
  [`effective.gate.def`](https://drcytometer.github.io/AutoGating/reference/effective.gate.def.md)).

- ctx:

  Calculation context
  ([`gate.context`](https://drcytometer.github.io/AutoGating/reference/gate.context.md)).

- pops:

  Populations
  ([`free.populations`](https://drcytometer.github.io/AutoGating/reference/free.populations.md)).

## Value

Named list of boundary entries
([`free.entries`](https://drcytometer.github.io/AutoGating/reference/free.entries.md)).

## Details

Cells gate from lineage landmarks
