# Split Type

Cell type that decides on a split boundary

## Usage

``` r
fj.split.type(gate.def, parent.type, types)
```

## Arguments

- gate.def:

  Gate definition.

- parent.type:

  Result of `fj.nearest.type`.

- types:

  Named character vector, population key to cell type.

## Value

"NK" when the parent is not recognised and the gate divides it into
CD56bright and CD56dim NK cells, else the nearest recognised type.
