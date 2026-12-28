# Better Slope

A sloped threshold is traced along the negatives' own edge, which need
not lie where the drawn edge does. The proposal is calculated with and
without the slope of each axis; a straight threshold is kept where it
agrees with the drawn shapes at least `fj.review$straight.margin`
better, unless the drawn edge leans (`fj.sloped.edge.channels`). Slopes
traced for rare populations stay only where they agree better than
slopes traced along the main negatives. A boundary with
`slope.negatives = "split"` is kept.

## Usage

``` r
fj.better.slope(proposed, gate.def, data, result, by.name, ctx)
```

## Arguments

- proposed:

  Proposed definition.

- gate.def:

  Gate as drawn.

- data, result, by.name, ctx:

  As in `resolve.replicates`.

## Value

The definition, with the slopes that agree best.

## Details

Slopes that follow the drawn gate
