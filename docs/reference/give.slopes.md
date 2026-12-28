# Default Slopes

Give a gate on two markers its default slopes

## Usage

``` r
give.slopes(gate.def, channel.map = list())
```

## Arguments

- gate.def:

  Gate definition.

- channel.map:

  As in
  [`find.split.rule`](https://drcytometer.github.io/AutoGating/reference/find.split.rule.md).

## Value

The definition with the shape "sloped" on each threshold axis that is
seen against another marker, where no shape is set, and
`slope.negatives` "auto" where it is not set. Scatter channels, and a
threshold calculated on one side of the other (`within.x`, `within.y`),
stay straight, and so do the pairs in `ag.straight.markers`.
