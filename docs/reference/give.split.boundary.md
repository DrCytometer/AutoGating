# Split Boundary Definition

Give a gate a split boundary

## Usage

``` r
give.split.boundary(gate.def, rule)
```

## Arguments

- gate.def:

  Gate definition.

- rule:

  Result of
  [`find.split.rule`](https://drcytometer.github.io/AutoGating/reference/find.split.rule.md).

## Value

The definition with a split boundary on the rule's axis and a straight
threshold on the other, where no shape is set, and the rule's algorithms
(`algorithm`, and `other` for the other axis) where none is set.
