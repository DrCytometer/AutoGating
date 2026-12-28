# Fit Scores

Agreement of each candidate combination with the shapes as drawn

## Usage

``` r
fj.fit.scores(definition, parent, drawn, ctx, candidates, given = list())
```

## Arguments

- definition:

  Gate definition.

- parent:

  Parent events.

- drawn:

  Drawn masks.

- ctx:

  Calculation context.

- candidates:

  Named list axis -\> candidate labels (`NA`: the axis keeps its
  algorithm).

- given:

  Named list axis -\> cuts already known (`fj.cut.of`), named by
  candidate label.

## Value

Named numeric vector, names the per-axis labels joined with "\|".
