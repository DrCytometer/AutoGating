# Not-Debris Gate Boundary

The events of a forward against side scatter plot above the curve
\\(FSC^w \times SSC^{2-w}\\) = constant placed by
[`not.debris.cut`](https://drcytometer.github.io/AutoGating/reference/not.debris.cut.md),
out to the axis limits (or just below a saturated pile). Cells are kept
wherever they sit on forward scatter, so a population that moves between
samples (neutrophils in fixed whole blood) is not cut by a
forward-scatter threshold. With no debris population the gate is the
whole plot.

With `debris.majority = TRUE` the corner population is the large
majority (e.g. PBMC below granulocytes on side scatter against CD15) and
the cells kept are the minority above it
([`not.debris.cut`](https://drcytometer.github.io/AutoGating/reference/not.debris.cut.md));
with no such minority the polygon is empty. A population with region
"outside" holds the events below the curve.

The cut is placed with equal weights (\\(w = 1\\)); its pivot is the
point on that curve at the median log forward-to-side ratio of the
events near it. `debris.fsc.weight` (\\(w\\), default 1, within
`ag.defaults$debris.fsc.weight.range`) turns the curve about the pivot,
changing its shape only: above 1 it leans towards a cut on forward
scatter, below 1 towards a cut on side scatter. `threshold.factor` then
moves the curve out from the corner (above

1.  or in towards it (below 1) by that factor on both axes. `debris.gap`
    and `debris.majority` are passed to
    [`not.debris.cut`](https://drcytometer.github.io/AutoGating/reference/not.debris.cut.md).

## Usage

``` r
calc.not.debris(data, gate.def, ctx, pops)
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

Everything but the debris corner of a scatter plot
