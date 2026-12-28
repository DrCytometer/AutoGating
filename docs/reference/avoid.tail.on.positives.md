# Avoid Tail on Positives

`tail` mirrors the negative population. On a parent that is expected to
be mostly positive for the marker there may be too few negative cells to
find it, and the positive one is mirrored instead: the threshold ends
above all cells. Those axes get the algorithm of
[`recommend.algorithm`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md);
the others are left as they are.

## Usage

``` r
avoid.tail.on.positives(gate.def, gate.defs, channel.map, types, table)
```

## Arguments

- gate.def:

  Gate definition, with its populations named.

- gate.defs:

  List of the model's gate definitions.

- channel.map:

  Named list or vector, channel to antigen.

- types:

  Named character vector, population key to cell type, of the
  populations of the model and of `gate.def`
  ([`population.cell.types`](https://drcytometer.github.io/AutoGating/reference/population.cell.types.md)).

- table:

  Expression table.

## Value

As
[`recommend.algorithm`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md),
with reasons for the changed axes only.

## Details

Replace tail thresholds on markers that most cells carry
