# Shape Scores

Agreement of each candidate combination, sloped or straight

## Usage

``` r
fj.shape.scores(definition, parent, drawn, ctx, candidates, given = list())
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

As `fj.fit.scores`: for each combination the score of the thresholds
with the definition's slopes, or without them where that is at least
`fj.review$straight.margin` better. An axis whose drawn edge leans
(`fj.sloped.edge.channels`) keeps its slope.
